#include "coefficients.hpp"

#include <cstring>
#include <memory>
#include <mutex>
#include <stdexcept>

namespace natu::detail {
namespace {

constexpr std::size_t CASES = VOLUMES_ML.size() * CONDITIONS.size();

// 743.54 mL was identified without velocity and force terms.
std::size_t readout_features(Volume v) { return v == Volume::Ml743_54 ? 21 : 31; }

bool has_readout400(Volume v, Condition c) {
    return v == Volume::Ml400 && c == Condition::Bra;
}

// Number of values that one case occupies.
std::size_t case_size(Volume v, Condition c) {
    const std::size_t dynamics = 3 + 15 + 15 + 30 + 5 + 25 + 25 + 12 * 7 + 3;
    const std::size_t readout = 1 + 3 * POINT_COUNT + POINT_COUNT + OUTPUTS * readout_features(v);
    const std::size_t history = 1 + OUTPUTS * HISTORY_FEATURES;
    const std::size_t extra =
        has_readout400(v, c) ? 3 + 2 + OUTPUTS * MEMORY_FEATURES + POINT_COUNT + 1 +
                                   OUTPUTS * STATE_FEATURES + 1
                             : 0;
    return dynamics + readout + history + extra;
}

class Reader {
public:
    explicit Reader(const std::uint64_t* at) : at_(at) {}

    const std::uint64_t* at() const { return at_; }

    void read(double& x) {
        static_assert(sizeof(double) == sizeof(std::uint64_t));
        std::memcpy(&x, at_++, sizeof x);
    }
    template <class T, std::size_t N>
    void read(std::array<T, N>& a) {
        for (T& x : a) read(x);
    }
    void read(std::vector<double>& v, std::size_t features) {
        v.resize(OUTPUTS * features);
        for (double& x : v) read(x);
    }

private:
    const std::uint64_t* at_;
};

std::unique_ptr<const Coefficients> decode(Volume volume, Condition condition) {
    std::size_t offset = 0, total = 0;
    for (std::size_t v = 0; v < VOLUMES_ML.size(); ++v) {
        for (Condition c : CONDITIONS) {
            if (static_cast<Volume>(v) == volume && c == condition) offset = total;
            total += case_size(static_cast<Volume>(v), c);
        }
    }
    if (total != coefficient_count) throw std::logic_error("coefficient data has a wrong size");

    auto out = std::make_unique<Coefficients>();
    Reader r(coefficient_bits + offset);
    auto& d = out->dynamics;
    r.read(d.center);
    r.read(d.force);
    r.read(d.spin);
    r.read(d.spin_squared);
    r.read(d.arm);
    r.read(d.stiffness);
    r.read(d.damping);
    for (auto& strap : d.straps) {
        r.read(strap.direction);
        r.read(strap.slack);
        r.read(strap.damping);
    }
    r.read(d.corner);
    r.read(d.stop_radius);
    r.read(d.stop_stiffness);

    auto& o = out->readout;
    r.read(o.bend_limit);
    r.read(o.rest);
    r.read(o.limit);
    o.features = readout_features(volume);
    r.read(o.weights, o.features);

    r.read(out->history.cap_mm);
    r.read(out->history.weights, HISTORY_FEATURES);

    if (has_readout400(volume, condition)) {
        auto& e = out->readout400.emplace();
        r.read(e.tau);
        r.read(e.level);
        r.read(e.arm_weight);
        r.read(e.memory_weights, MEMORY_FEATURES);
        r.read(e.vertical);
        r.read(e.vertical_level);
        r.read(e.state_weights, STATE_FEATURES);
        r.read(e.vertical_soften);
    }
    if (r.at() != coefficient_bits + offset + case_size(volume, condition))
        throw std::logic_error("coefficient case has a wrong size");
    return out;
}

}  // namespace

const Coefficients& coefficients(Volume volume, Condition condition) {
    static std::array<std::once_flag, CASES> once;
    static std::array<std::unique_ptr<const Coefficients>, CASES> decoded;
    const std::size_t i =
        static_cast<std::size_t>(volume) * CONDITIONS.size() + static_cast<std::size_t>(condition);
    std::call_once(once.at(i), [&] { decoded[i] = decode(volume, condition); });
    return *decoded[i];
}

}  // namespace natu::detail
