#include <algorithm>
#include <string>

#include "dynamics.hpp"
#include "format.hpp"
#include "math.hpp"
#include "natucpp/natucpp.hpp"
#include "readout.hpp"

namespace natu {

using namespace detail;

namespace {

constexpr double MAX_DT = 3600.0;
constexpr double MAX_ARM = 1.00001;
constexpr double FORCE_LAG = 0.015;
constexpr std::size_t NO_FRAME = static_cast<std::size_t>(-1);

void check_range(const char* what, double x, double low, double high) {
    if (!(x >= low && x <= high))
        throw Error(std::string(what) + " must be within " + shortest(low) + " to " +
                    shortest(high) + ": " + shortest(x));
}

void check_tuning(double softness, double damping) {
    check_range("softness", softness, 1.0, 2.0);
    check_range("damping", damping, 0.25, 1.0);
}

void check_dt(double dt) {
    if (!(dt > 0.0 && dt <= MAX_DT))
        throw Error("dt must be positive and at most 3600 s: " + shortest(dt));
}

FlatDrive flatten(const Drive& d) {
    const Vec3 &f = d.specific_force, &w = d.angular_velocity, &a = d.angular_acceleration;
    return {f[0], f[1], f[2], w[0], w[1], w[2], a[0], a[1], a[2]};
}

void check_input(const FlatDrive& d, double arm, std::size_t frame = NO_FRAME) {
    const auto where = [&] {
        return frame == NO_FRAME ? std::string() : " at frame " + std::to_string(frame);
    };
    if (!std::isfinite(arm) || !std::all_of(d.begin(), d.end(), [](double x) { return std::isfinite(x); }))
        throw Error("drive and arm must be finite" + where());
    if (std::abs(arm) > MAX_ARM)
        throw Error("arm must be within -1 to 1" + where() + ": " + shortest(arm));
}

// Specific force at the resting centre of the tissue; zero when standing still.
Vec3 force_at_rest(const Vec3& center, const FlatDrive& d) {
    const Vec3 w{d[3], d[4], d[5]};
    const Vec3 euler = cross({d[6], d[7], d[8]}, center);
    const Vec3 centrifugal = cross(w, cross(w, center));
    Vec3 out;
    for (std::size_t i = 0; i < 3; ++i)
        out[i] = d[i] - euler[i] - centrifugal[i] + (i == 1 ? GRAVITY : 0.0);
    return out;
}

}  // namespace

struct SwayModel::Impl {
    // Everything that reset() returns to standing still.
    struct Motion {
        Dynamics dynamics;
        History history;
        std::optional<Readout400> extra;
        Vec3 force{};
        bool started = false;
        FlatDrive last_drive{};
        double last_arm = 0.0;

        Motion(const Coefficients& c, const Options& o)
            : dynamics(c.dynamics, o.softness, o.damping) {
            if (c.readout400) extra.emplace(*c.readout400);
        }
    };

    Volume volume;
    Condition condition;
    Options options;
    const Coefficients& c;
    double sign;
    Points rest;
    Motion motion;

    Impl(Volume v, Condition k, const Options& o)
        : volume(v), condition(k), options(o), c(coefficients(v, k)),
          sign(o.side == Side::Left ? 1.0 : -1.0), rest{c.readout.rest}, motion(c, o) {
        for (Vec3& p : rest.values) p[0] *= sign;
    }

    // The input must have been checked.
    Points advance(double dt, FlatDrive d, double p) {
        Motion& m = motion;
        if (options.side == Side::Right) {
            for (double* x : {&d[0], &d[4], &d[5], &d[7], &d[8]}) *x = -*x;
            p = -p;
        }
        if (m.started) {
            m.dynamics.step(dt, m.last_drive, d, m.last_arm, p);
            if (volume != Volume::Ml743_54) {
                const Vec3& center = c.dynamics.center;
                m.force = lag(m.force, force_at_rest(center, m.last_drive),
                              force_at_rest(center, d), dt, FORCE_LAG);
            }
        }
        m.started = true;
        m.last_drive = d;
        m.last_arm = p;

        const State &z = m.dynamics.z(), &v = m.dynamics.v();
        Outputs out = read_state(c.readout, z, v, m.force, p);
        if (m.extra) out = m.extra->step(dt, d, p, z, v, out);
        const auto history = m.history.step(dt, d, p);
        const Outputs sums =
            weighted_sums<OUTPUTS>(c.history.weights.data(), history.data(), history.size());
        const double cap = c.history.cap_mm;
        for (std::size_t o = 0; o < OUTPUTS; ++o) {
            // Written out because NaN must be treated as Python's max(-cap, min(cap, x)) does.
            const double low = sums[o] < cap ? sums[o] : cap;
            out[o] += 0.001 * (low > -cap ? low : -cap);
        }

        Points moved;
        for (std::size_t i = 0; i < POINT_COUNT; ++i)
            moved.values[i] = {sign * out[3 * i], out[3 * i + 1], out[3 * i + 2]};
        return moved;
    }
};

SwayModel::SwayModel(Volume volume, Condition condition, bool adult, const Options& options) {
    if (!adult)
        throw NotAdultError("this model is for adult bodies only; pass adult = true to confirm");
    if (static_cast<std::size_t>(volume) >= VOLUMES_ML.size()) throw Error("unknown volume");
    if (static_cast<std::size_t>(condition) >= CONDITIONS.size()) throw Error("unknown condition");
    check_tuning(options.softness, options.damping);
    impl_ = std::make_unique<Impl>(volume, condition, options);
}

SwayModel::SwayModel(const SwayModel& other) : impl_(std::make_unique<Impl>(*other.impl_)) {}
SwayModel::SwayModel(SwayModel&& other) noexcept = default;
SwayModel& SwayModel::operator=(const SwayModel& other) {
    if (this != &other) impl_ = std::make_unique<Impl>(*other.impl_);
    return *this;
}
SwayModel& SwayModel::operator=(SwayModel&& other) noexcept = default;
SwayModel::~SwayModel() = default;

Points SwayModel::step(double dt, const Drive& drive, double arm) {
    const FlatDrive d = flatten(drive);
    check_dt(dt);
    check_input(d, arm);
    return impl_->advance(dt, d, arm);
}

void SwayModel::run(double dt, const Drive* drives, const double* arms, Points* out,
                    std::size_t frames) {
    const auto arm = [&](std::size_t i) { return arms ? arms[i] : 0.0; };
    check_dt(dt);
    for (std::size_t i = 0; i < frames; ++i) check_input(flatten(drives[i]), arm(i), i);
    for (std::size_t i = 0; i < frames; ++i) out[i] = impl_->advance(dt, flatten(drives[i]), arm(i));
}

std::vector<Points> SwayModel::run(double dt, const std::vector<Drive>& drives,
                                   const std::vector<double>& arms) {
    if (!arms.empty() && arms.size() != drives.size())
        throw Error("length mismatch: " + std::to_string(drives.size()) + " drives and " +
                    std::to_string(arms.size()) + " arms");
    std::vector<Points> out(drives.size());
    run(dt, drives.data(), arms.empty() ? nullptr : arms.data(), out.data(), out.size());
    return out;
}

void SwayModel::tune(std::optional<double> softness, std::optional<double> damping) {
    Options& o = impl_->options;
    const double s = softness.value_or(o.softness), d = damping.value_or(o.damping);
    check_tuning(s, d);
    o.softness = s;
    o.damping = d;
    impl_->motion.dynamics.tune(s, d);
}

void SwayModel::reset() { impl_->motion = Impl::Motion(impl_->c, impl_->options); }

const Points& SwayModel::rest() const { return impl_->rest; }

Points SwayModel::positions(const Points& displacement) const {
    Points out = impl_->rest;
    for (std::size_t i = 0; i < POINT_COUNT; ++i)
        for (std::size_t a = 0; a < 3; ++a) out.values[i][a] += displacement.values[i][a];
    return out;
}

Volume SwayModel::volume() const { return impl_->volume; }
Condition SwayModel::condition() const { return impl_->condition; }
Side SwayModel::side() const { return impl_->options.side; }
double SwayModel::softness() const { return impl_->options.softness; }
double SwayModel::damping() const { return impl_->options.damping; }

}  // namespace natu
