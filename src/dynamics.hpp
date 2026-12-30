// Five coupled oscillators with twelve one-sided straps, stepped semi-implicitly.
#pragma once

#include "coefficients.hpp"

namespace natu::detail {

class Dynamics {
public:
    Dynamics(const DynamicsCoefficients& c, double softness, double damping);

    // Divide the stiffness of tissue and straps by softness, and scale all damping.
    void tune(double softness, double damping);
    // Advance by dt, with drive and arm linear from (drive0, arm0) to (drive1, arm1).
    void step(double dt, const FlatDrive& drive0, const FlatDrive& drive1, double arm0,
              double arm1);

    const State& z() const { return z_; }
    const State& v() const { return v_; }

private:
    struct Strap {
        State direction;
        double slack, damping, preload;
    };
    void substep(double h, const FlatDrive& drive, double arm);

    const DynamicsCoefficients* c_;
    StateMatrix stiffness_, damping_;
    std::array<Strap, 12> straps_;
    State z_{}, v_{};
};

}  // namespace natu::detail
