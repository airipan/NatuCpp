#include "readout.hpp"

#include <algorithm>

#include "math.hpp"

namespace natu::detail {
namespace {

constexpr std::size_t MAX_FEATURES = 31;

// t limited smoothly to about limit.
double bend(double t, double limit) {
    const double r = t / limit;
    return t / std::sqrt(1.0 + r * r);
}

// max(0, x), with NaN giving 0 as in Python.
double positive(double x) { return x > 0.0 ? x : 0.0; }

template <std::size_t N>
void add_weighted_mm(Outputs& out, const std::vector<double>& weights,
                     const std::array<double, N>& f) {
    const Outputs sums = weighted_sums<OUTPUTS>(weights.data(), f.data(), N);
    for (std::size_t o = 0; o < OUTPUTS; ++o) out[o] += 0.001 * sums[o];
}

}  // namespace

Outputs read_state(const ReadoutCoefficients& c, const State& z, const State& v, const Vec3& force,
                   double arm) {
    std::array<double, MAX_FEATURES> f{};
    std::size_t n = 0;
    State bent;
    for (std::size_t k = 0; k < DOF; ++k) {
        f[n++] = z[k];
        bent[k] = bend(z[k], c.bend_limit);
    }
    f[n++] = arm;
    for (std::size_t i = 0; i < DOF; ++i)
        for (std::size_t j = i; j < DOF; ++j) f[n++] = bent[i] * bent[j];
    if (c.features == MAX_FEATURES) {
        f[n++] = arm * std::abs(arm);
        f[n++] = arm * arm;
        for (double t : v) f[n++] = bend(t, 0.9);
        for (double t : force) f[n++] = bend(t, 23.0);
    }

    Outputs out = weighted_sums<OUTPUTS>(c.weights.data(), f.data(), n);
    for (std::size_t p = 0; p < POINT_COUNT; ++p) {
        double* d = &out[3 * p];
        const double size = std::sqrt(dot(d, d, 3)), cap = c.limit[p];
        if (size > cap) {  // smooth safety limit, never more than 1.5 * cap
            const double limited =
                cap + 0.5 * cap * (1.0 - std::exp(-(size - cap) / (0.5 * cap)));
            for (std::size_t i = 0; i < 3; ++i) d[i] = d[i] * limited / size;
        }
    }
    return out;
}

History::Features History::features(const FlatDrive& d, double p) {
    const double a = saturate(d[0] / 5.0), b = saturate((d[1] + GRAVITY) / 5.0),
                 c = saturate(d[2] / 5.0);
    const double u = saturate(d[3] / 2.5), v = saturate(d[4] / 2.5), w = saturate(d[5] / 2.5);
    const double x = saturate(d[6] / 25.0), y = saturate(d[7] / 25.0), z = saturate(d[8] / 25.0);
    // The order is fixed by the coefficients.
    return {a,         b,         c,         p,
            p * std::abs(p),      p * p,     b * std::abs(b),
            a * a,     c * c,     b * p,
            u,         v,         w,         x,         y,         z,
            v * v,     v * w,     u * v,     u * u,     w * w,     y * y,     y * v,
            v * p,     y * p,     u * p,     w * p,
            v * a,     v * b,     v * c,     y * a,     y * b,     y * c,
            std::abs(v) * v,      std::abs(y) * y,
            y * z,     v * z,     y * w,     x * v,
            v * v * v, v * v * y, y * y * v,
            b * b,     b * c,     a * c,     a * b,
            p * a,     p * c,     p * y * y};
}

std::array<double, HISTORY_FEATURES> History::step(double dt, const FlatDrive& d, double arm) {
    constexpr Vec3 LAGS{0.018, 0.075, 0.24};
    constexpr double CASCADE = 0.030;

    const Features f = features(d, arm);
    if (!started_) {
        single_.fill(f);
        triple_.fill(f);
        started_ = true;
    } else {
        for (std::size_t i = 0; i < 3; ++i) single_[i] = lag(single_[i], last_, f, dt, LAGS[i]);
        Features before = last_, now = f;
        for (Features& stage : triple_) {
            const Features next = lag(stage, before, now, dt, CASCADE);
            before = stage;
            now = stage = next;
        }
    }
    last_ = f;

    std::array<double, HISTORY_FEATURES> out;
    auto at = out.begin();
    for (const Features& s : single_) at = std::copy(s.begin(), s.end(), at);
    std::copy(triple_[2].begin(), triple_[2].end(), at);
    return out;
}

Outputs Readout400::step(double dt, const FlatDrive& d, double p, const State& z, const State& v,
                         const Outputs& xyz) {
    constexpr double ENERGY_LAG = 0.13;
    const auto& c = *c_;

    const Inputs x{p, d[0], d[1] + GRAVITY, d[2], d[6] * 0.1, d[7] * 0.1, d[8] * 0.1};
    const double energy = dot(&x[1], &x[1], x.size() - 1) + c.arm_weight * p * p;
    if (!started_) {
        energy_ = energy;
        lags_.fill(x);
        started_ = true;
    } else {
        using One = std::array<double, 1>;
        energy_ = lag(One{energy_}, One{last_energy_}, One{energy}, dt, ENERGY_LAG)[0];
        for (std::size_t i = 0; i < 3; ++i) lags_[i] = lag(lags_[i], last_, x, dt, c.tau[i]);
    }
    last_ = x;
    last_energy_ = energy;
    const double q = energy_;
    const Inputs &la = lags_[0], &lb = lags_[1], &lc = lags_[2];

    // 1. Arm swing and slow inputs, faded out for vigorous motion.
    const double gate = 1.0 / (1.0 + positive(q) / (c.level * c.level));
    const std::array<double, 4> arm{la[0], lb[0], lc[0], p - la[0]};
    std::array<double, MEMORY_FEATURES> memory;
    std::size_t n = 0;
    for (double t : arm) memory[n++] = t;
    for (const Inputs& s : lags_) memory[n++] = s[0] * std::abs(s[0]);
    for (const Inputs& s : lags_) memory[n++] = s[0] * s[0];
    for (double t : arm) memory[n++] = gate * t;
    for (const Inputs* s : {&la, &lb})
        for (std::size_t i = 1; i < s->size(); ++i) memory[n++] = gate * (*s)[i] * 0.1;
    Outputs out = xyz;
    add_weighted_mm(out, c.memory_weights, memory);

    // 2. For gentle motion the vertical response becomes a scaled copy of the base model.
    const double r = positive(q) / (c.vertical_level * c.vertical_level);
    const double weight = 1.0 / (1.0 + r * r);
    for (std::size_t i = 0; i < POINT_COUNT; ++i) {
        const std::size_t k = 3 * i + 1;
        out[k] += weight * ((1.0 + c.vertical[i]) * xyz[k] - out[k]);
    }

    // 3. State-dependent terms.
    std::array<double, STATE_FEATURES> state;
    n = 0;
    for (double t : z) state[n++] = saturate(t / 0.009);
    for (double t : v) state[n++] = saturate(t / 0.28);
    for (double t : {p, la[0], lb[0], lc[0], std::abs(p) * p, p * p}) state[n++] = t;
    for (const Inputs* s : {&la, &lb})
        for (std::size_t i = 1; i < s->size(); ++i) state[n++] = 0.1 * (*s)[i];
    add_weighted_mm(out, c.state_weights, state);

    const double s = q / 16.0;
    const double ratio = 1.0 - c.vertical_soften / (1.0 + s * s);
    for (std::size_t i = 0; i < POINT_COUNT; ++i) out[3 * i + 1] *= ratio;
    return out;
}

}  // namespace natu::detail
