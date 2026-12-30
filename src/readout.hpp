// The three parts that turn the state and the input into the 57 output values.
#pragma once

#include <optional>

#include "coefficients.hpp"

namespace natu::detail {

// Displacement read from the dynamics state, in metres.
Outputs read_state(const ReadoutCoefficients& c, const State& z, const State& v, const Vec3& force,
                   double arm);

// 49 input features passed through three single lags and one triple lag: 196 values.
// The first step starts as if its input had always been there.
class History {
public:
    std::array<double, HISTORY_FEATURES> step(double dt, const FlatDrive& d, double arm);

private:
    static constexpr std::size_t FEATURES = 49;
    using Features = std::array<double, FEATURES>;
    static Features features(const FlatDrive& d, double arm);

    bool started_ = false;
    Features last_{};
    std::array<Features, 3> single_{}, triple_{};
};

// Extra output terms that exist only for 400 mL with a bra (identified in an earlier stage).
class Readout400 {
public:
    explicit Readout400(const Readout400Coefficients& c) : c_(&c) {}
    Outputs step(double dt, const FlatDrive& d, double arm, const State& z, const State& v,
                 const Outputs& xyz);

private:
    using Inputs = std::array<double, 7>;

    const Readout400Coefficients* c_;
    bool started_ = false;
    Inputs last_{};
    double last_energy_ = 0.0, energy_ = 0.0;
    std::array<Inputs, 3> lags_{};
};

}  // namespace natu::detail
