// Library tests, ported from NatuPy and NatuRust. No framework: exits 1 if any check fails.
// Usage: test_library tests/data/golden.json
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <functional>
#include <iterator>
#include <limits>
#include <map>
#include <new>
#include <string>
#include <thread>
#include <vector>

#include "natucpp/natucpp.hpp"

static std::atomic<long> allocations{0};
void* operator new(std::size_t n) {
    ++allocations;
    if (void* p = std::malloc(n ? n : 1)) return p;
    throw std::bad_alloc();
}
void operator delete(void* p) noexcept { std::free(p); }
void operator delete(void* p, std::size_t) noexcept { std::free(p); }

using namespace natu;

namespace {

int failures = 0;
#define CHECK(ok) \
    ((ok) ? void() : (++failures, void(std::printf("  FAILED line %d: %s\n", __LINE__, #ok))))

template <class E = Error, class F>
bool throws(F f) {
    try {
        f();
    } catch (const E&) {
        return true;
    }
    return false;
}

constexpr double PI = 3.141592653589793;
constexpr double DT = 1.0 / 120.0;
constexpr double NOT_A_NUMBER = std::numeric_limits<double>::quiet_NaN();
constexpr double INF = std::numeric_limits<double>::infinity();
constexpr Mat3 IDENTITY{{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}};

struct Input {
    Drive drive;
    double arm;
};

Input synthetic(double t) {  // tests/motion.py of NatuPy
    const auto s = [&](double hz, double phase = 0.0) { return std::sin(2 * PI * hz * t + phase); };
    const double r = std::min(1.0, t / 0.3), ramp = r * r;
    return {{{ramp * (3 * s(1.4)), ramp * (9 * s(2.8, 0.4)) - GRAVITY, ramp * (4 * s(2.8, 1.1))},
             {ramp * (0.8 * s(2.8)), ramp * (2.2 * s(1.4, 0.7)), ramp * (0.7 * s(1.4, 2.0))},
             {ramp * (14 * s(2.8, 1.6)), ramp * (19 * s(1.4, 2.2)), ramp * (6 * s(1.4, 3.5))}},
            ramp * 0.9 * s(1.4, 0.2)};
}

Input violent(int i) {
    const double s = i / 6 % 2 ? 1 : -1;
    return {{{60 * s, -9.8 + 80 * s, 60 * s}, {12 * s, 12, -12 * s}, {300 * s, 300, 300 * s}}, s};
}

Options tuned(double softness, double damping, Side side = Side::Left) {
    Options o;
    o.side = side;
    o.softness = softness;
    o.damping = damping;
    return o;
}

SwayModel make(Volume v, Condition c, const Options& o = {}) { return {v, c, true, o}; }

void for_cases(const std::function<void(Volume, Condition)>& f) {
    for (std::size_t v = 0; v < VOLUMES_ML.size(); ++v)
        for (Condition c : CONDITIONS) f(static_cast<Volume>(v), c);
}

std::vector<Points> steps(SwayModel& m, int first, int last) {
    std::vector<Points> out;
    for (int i = first; i < last; ++i) {
        const Input in = synthetic(i * DT);
        out.push_back(m.step(DT, in.drive, in.arm));
    }
    return out;
}

double max_abs(const Points& p) {
    double m = 0;
    for (const Vec3& v : p.values)
        for (double x : v) m = std::isfinite(x) ? std::max(m, std::abs(x)) : INF;
    return m;
}

Points mirrored(Points p) {
    for (Vec3& v : p.values) v[0] = -v[0];
    return p;
}

std::map<std::string, std::vector<std::vector<double>>> read_golden(const char* path) {
    std::ifstream f(path);
    const std::string s((std::istreambuf_iterator<char>(f)), {});
    std::map<std::string, std::vector<std::vector<double>>> out;
    std::vector<std::vector<double>>* rows = nullptr;
    int depth = 0;
    for (std::size_t i = 0; i < s.size();) {
        if (s[i] == '"') {
            const std::size_t end = s.find('"', i + 1);
            rows = &out[s.substr(i + 1, end - i - 1)];
            i = end + 1;
        } else if (s[i] == '-' || (s[i] >= '0' && s[i] <= '9')) {
            char* end = nullptr;
            rows->back().push_back(std::strtod(&s[i], &end));
            i = static_cast<std::size_t>(end - s.data());
        } else {
            if (s[i] == '[' && ++depth == 2) rows->emplace_back();
            if (s[i] == ']') --depth;
            ++i;
        }
    }
    return out;
}

void matches_the_original_research_code(const char* path) {
    const auto golden = read_golden(path);
    CHECK(golden.size() == 36);
    double worst = 0;
    for_cases([&](Volume v, Condition c) {
        char key[40];
        std::snprintf(key, sizeof key, "%g_%s", ml(v), name(c));
        const auto found = golden.find(key);
        CHECK(found != golden.end());
        if (found == golden.end()) return;
        CHECK(found->second.size() == 8);
        SwayModel m = make(v, c);
        const auto moved = steps(m, 0, 160);
        for (std::size_t r = 0; r < found->second.size(); ++r) {
            const auto& want = found->second[r];
            CHECK(want.size() == 57);
            for (std::size_t k = 0; k < want.size(); ++k) {
                const double diff = std::abs(1000 * moved[20 * r + 19].values[k / 3][k % 3] - want[k]);
                worst = std::max(worst, std::isfinite(diff) ? diff : INF);
            }
        }
    });
    std::printf("  largest difference: %.3g mm\n", worst);
    CHECK(worst < 1e-6);
}

void standing_still_does_not_move() {
    for_cases([](Volume v, Condition c) {
        SwayModel m = make(v, c);
        Points p;
        for (int i = 0; i < 30; ++i) p = m.step(1.0 / 60, Drive{});
        CHECK(max_abs(p) < 1e-9);
    });
}

void right_is_the_mirror_image() {
    for_cases([](Volume v, Condition c) {
        SwayModel l = make(v, c), r = make(v, c, tuned(1, 1, Side::Right));
        CHECK(r.rest() == mirrored(l.rest()));
        for (int i = 0; i < 60; ++i) {
            Input in = synthetic(i * DT);
            const Points a = l.step(DT, in.drive, in.arm);
            Drive& d = in.drive;
            for (double* x : {&d.specific_force[0], &d.angular_velocity[1], &d.angular_velocity[2],
                              &d.angular_acceleration[1], &d.angular_acceleration[2]})
                *x = -*x;
            CHECK(r.step(DT, d, -in.arm) == mirrored(a));
        }
    });
}

void violent_input_stays_bounded() {
    for_cases([](Volume v, Condition c) {
        SwayModel m = make(v, c, tuned(2, 0.25));
        double worst = 0;
        for (int i = 0; i < 120; ++i) {
            const Input in = violent(i);
            worst = std::max(worst, max_abs(m.step(1.0 / 60, in.drive, in.arm)));
        }
        CHECK(worst < 0.3);
    });
}

void reset_copy_and_run() {
    for_cases([](Volume v, Condition c) {
        SwayModel m = make(v, c, tuned(1.2, 0.8, Side::Right));
        const auto first = steps(m, 0, 60);
        m.reset();
        CHECK(steps(m, 0, 60) == first);

        std::vector<Drive> drives;
        std::vector<double> arms;
        for (int i = 60; i < 100; ++i) {
            drives.push_back(synthetic(i * DT).drive);
            arms.push_back(synthetic(i * DT).arm);
        }
        SwayModel copy = m, assigned = make(Volume::Ml100, Condition::None);
        assigned = m;
        const auto want = steps(m, 60, 100);
        CHECK(copy.run(DT, drives, arms) == want);
        CHECK(assigned.run(DT, drives, arms) == want);
        SwayModel moved = std::move(copy);
        CHECK(steps(moved, 100, 110) == steps(m, 100, 110));
    });
    SwayModel m = make(Volume::Ml400, Condition::Bra), fresh = m;
    for (int i = 0; i < 5; ++i) {
        const double x = i % 2 ? -1e200 : 1e200;
        m.step(DT, {{x, x, x}, {x, x, x}, {x, x, x}}, 1);
    }
    m.reset();
    CHECK(steps(m, 0, 20) == steps(fresh, 0, 20));
}

void only_adults() {
    CHECK(throws<NotAdultError>([] { SwayModel(Volume::Ml400, Condition::None, false); }));
}

void names_and_volumes() {
    CHECK(volume_from_ml(984.55) == Volume::Ml984_55 && ml(Volume::Ml534_21) == 534.21);
    CHECK(throws([] { volume_from_ml(450); }) && throws([] { volume_from_ml(NOT_A_NUMBER); }));
    for (Condition c : CONDITIONS) CHECK(condition_from_name(name(c)) == c);
    CHECK(condition_from_name("スポブラ") == Condition::Sports);
    CHECK(throws([] { condition_from_name("corset"); }));
    CHECK(std::strcmp(name(Point::N3), "N3") == 0 && std::strcmp(name(Point::B3), "B3") == 0);
}

void bad_steps_change_nothing() {
    SwayModel m = make(Volume::Ml400, Condition::Bra);
    steps(m, 0, 30);
    SwayModel same = m;
    const Drive good = synthetic(0.3).drive;
    for (double dt : {0.0, -DT, NOT_A_NUMBER, INF, 3600.000001}) CHECK(throws([&] { m.step(dt, good); }));
    for (double bad : {NOT_A_NUMBER, INF, -INF}) {
        for (std::size_t a = 0; a < 3; ++a) {
            for (Vec3 Drive::*part : {&Drive::specific_force, &Drive::angular_velocity, &Drive::angular_acceleration}) {
                Drive d = good;
                (d.*part)[a] = bad;
                CHECK(throws([&] { m.step(DT, d); }));
            }
        }
        CHECK(throws([&] { m.step(DT, good, bad); }));
    }
    CHECK(throws([&] { m.step(DT, good, 1.5); }));

    std::vector<Drive> drives(5, good);
    drives[3].angular_velocity[1] = NOT_A_NUMBER;
    std::vector<Points> out(5);
    out[0].values[0][0] = 42;
    const auto untouched = out;
    CHECK(throws([&] { m.run(DT, drives.data(), nullptr, out.data(), 5); }));
    CHECK(out == untouched);
    CHECK(throws([&] { m.run(DT, std::vector<Drive>(5), std::vector<double>(4)); }));
    CHECK(throws([&] { m.run(0.0, std::vector<Drive>{}); }));
    CHECK(m.run(DT, std::vector<Drive>{}).empty());

    CHECK(throws([&] { m.tune(1.5, 1.1); }) && throws([&] { m.tune(NOT_A_NUMBER, std::nullopt); }));
    CHECK(m.softness() == 1 && m.damping() == 1);
    CHECK(steps(m, 30, 50) == steps(same, 30, 50));
    CHECK(!throws([&] { m.step(DT, good, 1.00001); }));
    for (const Options& o : {tuned(0.9, 1), tuned(2.1, 1), tuned(1, 0.2), tuned(1, 1.1), tuned(NOT_A_NUMBER, 1)})
        CHECK(throws([&] { make(Volume::Ml400, Condition::None, o); }));
}

double tip_range(double softness, double damping) {
    SwayModel m = make(Volume::Ml400, Condition::Bra, tuned(softness, damping));
    const auto moved = steps(m, 0, 480);
    double low = INF, high = -INF;
    for (std::size_t i = 240; i < moved.size(); ++i) {
        low = std::min(low, moved[i][Point::N3][1]);
        high = std::max(high, moved[i][Point::N3][1]);
    }
    return high - low;
}

void tuning() {
    const double standard = tip_range(1, 1);
    CHECK(standard < tip_range(1.3, 1) && tip_range(1.3, 1) < tip_range(2, 1));
    CHECK(standard < tip_range(1, 0.5) && tip_range(1, 0.5) < tip_range(1, 0.25));

    SwayModel a = make(Volume::Ml400, Condition::None);
    steps(a, 0, 60);
    SwayModel b = a;
    b.tune(2.0, std::nullopt);
    b.tune(std::nullopt, 0.25);
    const Input in = synthetic(60 * DT);
    Points x = a.step(1e-4, in.drive, in.arm);
    const Points y = b.step(1e-4, in.drive, in.arm);
    for (std::size_t i = 0; i < POINT_COUNT; ++i)
        for (std::size_t k = 0; k < 3; ++k) x.values[i][k] -= y.values[i][k];
    CHECK(max_abs(x) < 1e-4);
    b.reset();
    SwayModel c = make(Volume::Ml400, Condition::None, tuned(2, 0.25));
    CHECK(steps(b, 0, 20) == steps(c, 0, 20));
}

Mat3 yaw(double a) {
    return {{{std::cos(a), 0, std::sin(a)}, {0, 1, 0}, {-std::sin(a), 0, std::cos(a)}}};
}

double difference(const Drive& a, const Drive& b) {
    double m = 0;
    for (std::size_t i = 0; i < 3; ++i)
        for (double x : {a.specific_force[i] - b.specific_force[i],
                         a.angular_velocity[i] - b.angular_velocity[i],
                         a.angular_acceleration[i] - b.angular_acceleration[i]})
            m = std::max(m, std::isfinite(x) ? std::abs(x) : INF);
    return m;
}

void poses() {
    CHECK(arm_swing(31, -31) == 1 && arm_swing(-90, 90) == -1 && arm_swing(5, 5) == 0 && arm_swing(15.5, 0) == 0.25);
    CHECK(arm_swing(NOT_A_NUMBER, 0) == 1);

    for (bool loop : {false, true})
        for (const Drive& d : drive_from_poses(std::vector<Vec3>(3, {0, 1.2, 0}), std::vector<Mat3>(3, IDENTITY), 24, loop))
            CHECK(difference(d, Drive{}) < 1e-12);

    const int n = 60;
    const double w = 2 * PI;
    std::vector<Vec3> p;
    std::vector<Mat3> r;
    for (int i = 0; i < n; ++i) {
        p.push_back({0, 0.05 * std::cos(w * i / n), 0});
        r.push_back(yaw(0.3 * std::sin(w * i / n)));
    }
    const auto drives = drive_from_poses(p, r, n, true);
    CHECK(drives.size() == static_cast<std::size_t>(n));
    for (int i = 0; i < n; ++i) {
        const double t = w * i / n;
        const Drive exact{{0, 0.05 * w * w * std::cos(t) - GRAVITY, 0}, {0, 0.3 * w * std::cos(t), 0}, {0, -0.3 * w * w * std::sin(t), 0}};
        CHECK(difference(drives[static_cast<std::size_t>(i)], exact) < 0.05);
    }

    r.clear();
    for (int i = 0; i < 8; ++i) r.push_back(yaw(0.6 * i / 30));
    for (const Drive& d : drive_from_poses(std::vector<Vec3>(8, {0.1, 1, -0.2}), r, 30))
        CHECK(difference(d, {{0, -GRAVITY, 0}, {0, 0.6, 0}, {}}) < 1e-9);

    const std::vector<Vec3> still(4);
    const std::vector<Mat3> level(4, IDENTITY);
    CHECK(throws([&] { drive_from_poses({}, {}, 60, true); }));
    CHECK(throws([&] { drive_from_poses(still, std::vector<Mat3>(5, IDENTITY), 60); }));
    for (double fps : {0.0, -60.0, NOT_A_NUMBER, INF, 1e200, 1e-200}) CHECK(throws([&] { drive_from_poses(still, level, fps); }));
    auto bad_p = still;
    bad_p[2][1] = NOT_A_NUMBER;
    CHECK(throws([&] { drive_from_poses(bad_p, level, 60); }));
    auto bad_r = level;
    bad_r[2] = {{{-1, 0, 0}, {0, 1, 0}, {0, 0, -1}}};  // a half turn has no unique axis
    CHECK(throws([&] { drive_from_poses(still, bad_r, 60); }));
}

void vertex_map() {
    const Vec3 tip{0.095, 1.13, 0.12};
    Points rest;  // every point 1 m from the next, except B3, 2 cm from B2
    for (std::size_t k = 0; k < POINT_COUNT; ++k) rest.values[k] = {static_cast<double>(k), 0.5, -0.25};
    rest[Point::B3] = {17.02, 0.5, -0.25};
    const auto vertex = [&](Point p, double dx, double size) {
        Vec3 v;
        for (std::size_t a = 0; a < 3; ++a) v[a] = tip[a] + size * (rest[p][a] + (a == 0 ? dx : 0) - rest[Point::N3][a]);
        return v;
    };
    const auto near = [](double a, double b) { return std::abs(a - b) < 1e-12; };
    VertexMapOptions o;
    o.size = 0.94;
    const VertexMap map({vertex(Point::N1, 0, 0.94), vertex(Point::M2, 0.01, 0.94), vertex(Point::B2, 0.01, 0.94),
                         vertex(Point::N1, 0.06, 0.94), vertex(Point::U3, 0.0498, 0.94)}, tip, rest, o);
    CHECK(map.size() == 5 && !map.empty());
    CHECK(map.weights(0).size() == 1 && map.weights(0)[0].point == Point::N1 && near(map.weights(0)[0].weight, 1));
    CHECK(map.weights(1).size() == 1 && near(map.weights(1)[0].weight, 0.896));
    CHECK(map.weights(2).size() == 2 && near(map.weights(2)[0].weight, 0.448) && near(map.weights(2)[1].weight, 0.448));
    CHECK(map.weights(3).empty() && map.weights(4).empty());  // out of reach; weight below 1e-4
    CHECK(throws<std::out_of_range>([&] { map.weights(5); }));

    Points d;
    d[Point::B2] = {0.001, -0.002, 0.003};
    d[Point::B3] = {0.003, 0.004, -0.001};
    Vec3 local, world{};
    for (std::size_t a = 0; a < 3; ++a) local[a] = 0.94 * 0.448 * (d[Point::B2][a] + d[Point::B3][a]);
    const Mat3 r = yaw(0.3);
    for (std::size_t i = 0; i < 3; ++i)
        for (std::size_t a = 0; a < 3; ++a) world[i] += r[i][a] * local[a];
    const auto plain = map.apply(d), turned = map.apply(d, &r);
    for (std::size_t a = 0; a < 3; ++a) CHECK(near(plain[2][a], local[a]) && near(turned[2][a], world[a]));
    CHECK(plain[3] == Vec3{});

    std::vector<Vec3> short_out(4, {7, 7, 7});
    CHECK(throws([&] { map.apply(d, nullptr, short_out.data(), short_out.size()); }) && short_out[0][0] == 7);
    CHECK(VertexMap({}, tip, rest).empty() && VertexMap({}, tip, rest).apply(d).empty());
    for (double bad : {0.0, -1.0, NOT_A_NUMBER, INF})
        for (double VertexMapOptions::*part : {&VertexMapOptions::size, &VertexMapOptions::spread, &VertexMapOptions::reach}) {
            VertexMapOptions b;
            b.*part = bad;
            CHECK(throws([&] { VertexMap({tip}, tip, rest, b); }));
        }
    CHECK(throws([&] { VertexMap({{0, INF, 0}}, tip, rest); }));
    CHECK(throws([&] { VertexMap({tip}, {NOT_A_NUMBER, 0, 0}, rest); }));
}

void step_run_and_apply_do_not_allocate() {
    for (Condition c : CONDITIONS) {
        SwayModel m = make(Volume::Ml400, c);
        const VertexMap map(std::vector<Vec3>(50, m.rest()[Point::N3]), m.rest()[Point::N3], m.rest());
        std::vector<Drive> drives(20, synthetic(0.4).drive);
        std::vector<Points> out(20);
        std::vector<Vec3> offsets(50);
        const long before = allocations;
        for (int i = 0; i < 20; ++i) m.step(DT, synthetic(i * DT).drive, 0.1);
        m.run(DT, drives.data(), nullptr, out.data(), out.size());
        m.tune(1.5, 0.5);
        m.reset();
        map.apply(out[0], &IDENTITY, offsets.data(), offsets.size());
        const long used = allocations - before;
        CHECK(used == 0);
    }
}

// Must run first, while no coefficients have been decoded yet.
void threads_can_build_models_at_the_same_time() {
    std::vector<Points> out(8);
    std::vector<std::thread> pool;
    for (Points& p : out)
        pool.emplace_back([&p] {
            for_cases([&p](Volume v, Condition c) {
                SwayModel m = make(v, c);
                p = steps(m, 0, 10).back();
            });
        });
    for (std::thread& t : pool) t.join();
    for (const Points& p : out) CHECK(p == out[0] && max_abs(p) > 0);
}

}  // namespace

int main(int argc, char** argv) {
    if (argc != 2) {
        std::fprintf(stderr, "usage: test_library tests/data/golden.json\n");
        return 2;
    }
#define RUN(...) (std::printf("%s\n", #__VA_ARGS__), __VA_ARGS__)
    RUN(threads_can_build_models_at_the_same_time());
    RUN(matches_the_original_research_code(argv[1]));
    RUN(standing_still_does_not_move());
    RUN(right_is_the_mirror_image());
    RUN(violent_input_stays_bounded());
    RUN(reset_copy_and_run());
    RUN(only_adults());
    RUN(names_and_volumes());
    RUN(bad_steps_change_nothing());
    RUN(tuning());
    RUN(poses());
    RUN(vertex_map());
    RUN(step_run_and_apply_do_not_allocate());
    std::printf(failures ? "%d checks FAILED\n" : "all passed\n", failures);
    return failures != 0;
}
