#include "dynamics.hpp"

#include "math.hpp"

namespace natu::detail {
namespace {

constexpr double MAX_STEP = 0.002;  // s, longest integration step

// Gaussian elimination without pivoting (m is positive definite).
State solve(StateMatrix m, State y) {
    for (std::size_t k = 0; k < DOF; ++k) {
        for (std::size_t j = k + 1; j < DOF; ++j) {
            const double q = m[j][k] / m[k][k];
            for (std::size_t i = k; i < DOF; ++i) m[j][i] -= q * m[k][i];
            y[j] -= q * y[k];
        }
    }
    State x{};
    for (std::size_t k = DOF; k-- > 0;) {
        double sum = 0.0;
        for (std::size_t j = k + 1; j < DOF; ++j) sum += m[k][j] * x[j];
        x[k] = (y[k] - sum) / m[k][k];
    }
    return x;
}

}  // namespace

Dynamics::Dynamics(const DynamicsCoefficients& c, double softness, double damping) : c_(&c) {
    tune(softness, damping);
}

void Dynamics::tune(double softness, double damping) {
    const double scale = 1.0 / std::sqrt(softness);
    for (std::size_t k = 0; k < DOF; ++k) {
        for (std::size_t j = 0; j < DOF; ++j) {
            stiffness_[k][j] = c_->stiffness[k][j] / softness;
            damping_[k][j] = c_->damping[k][j] * damping;
        }
    }
    for (std::size_t i = 0; i < straps_.size(); ++i) {
        const auto& s = c_->straps[i];
        for (std::size_t k = 0; k < DOF; ++k) straps_[i].direction[k] = s.direction[k] * scale;
        straps_[i].slack = s.slack;
        straps_[i].damping = s.damping * damping;
        straps_[i].preload = hinge(-s.slack, c_->corner);
    }
}

void Dynamics::step(double dt, const FlatDrive& drive0, const FlatDrive& drive1, double arm0,
                    double arm1) {
    // SwayModel limits dt to an hour, so the count fits easily.
    const double wanted = std::ceil(dt / MAX_STEP - 1e-9);
    const long n = wanted > 1.0 ? static_cast<long>(wanted) : 1;
    for (long i = 0; i < n; ++i) {
        const double q = (static_cast<double>(i) + 0.5) / static_cast<double>(n);
        FlatDrive drive;
        for (std::size_t k = 0; k < drive.size(); ++k)
            drive[k] = drive0[k] + (drive1[k] - drive0[k]) * q;
        substep(dt / static_cast<double>(n), drive, arm0 + (arm1 - arm0) * q);
    }
}

void Dynamics::substep(double h, const FlatDrive& drive, double arm) {
    const auto& c = *c_;
    const Vec3 f{drive[0], drive[1], drive[2]};
    const Vec3 w{drive[3], drive[4], drive[5]};
    const Vec3 a{drive[6], drive[7], drive[8]};

    // Specific force at the moving centre of the tissue; zero when standing still.
    Vec3 r, rv;
    for (std::size_t i = 0; i < 3; ++i) {
        double sz = 0.0, sv = 0.0;
        for (std::size_t k = 0; k < DOF; ++k) {
            sz += c.force[k][i] * z_[k];
            sv += c.force[k][i] * v_[k];
        }
        r[i] = c.center[i] + sz;
        rv[i] = sv;
    }
    const Vec3 euler = cross(a, r), centrifugal = cross(w, cross(w, r)), coriolis = cross(w, rv);
    Vec3 u;
    for (std::size_t i = 0; i < 3; ++i)
        u[i] = f[i] - euler[i] - centrifugal[i] - 2.0 * coriolis[i];
    u[1] += GRAVITY;

    const std::array<double, 6> ww{w[0] * w[0], w[1] * w[1], w[2] * w[2],
                                   w[0] * w[1], w[1] * w[2], w[0] * w[2]};
    State g;
    StateMatrix m;
    for (std::size_t k = 0; k < DOF; ++k) {
        double push = 0.0;
        for (std::size_t i = 0; i < 3; ++i) push += c.force[k][i] * u[i] + c.spin[k][i] * a[i];
        g[k] = c.arm[k] * arm + dot(c.spin_squared[k], ww) + push - dot(stiffness_[k], z_);
        for (std::size_t j = 0; j < DOF; ++j)
            m[k][j] = (k == j ? 1.0 : 0.0) + h * damping_[k][j];
    }
    for (const Strap& s : straps_) {
        const double stretch = dot(s.direction, z_) - s.slack;
        const double tension = hinge(stretch, c.corner) - s.preload;
        const double hd = h * s.damping * hinge_slope(stretch, c.corner);
        for (std::size_t k = 0; k < DOF; ++k) {
            g[k] -= s.direction[k] * tension;
            for (std::size_t j = 0; j < DOF; ++j) m[k][j] += hd * s.direction[k] * s.direction[j];
        }
    }
    const double size = std::sqrt(dot(z_, z_));
    if (size > c.stop_radius)
        for (std::size_t k = 0; k < DOF; ++k)
            g[k] -= c.stop_stiffness * (size - c.stop_radius) / size * z_[k];

    State y;
    for (std::size_t k = 0; k < DOF; ++k) y[k] = v_[k] + h * g[k];
    v_ = solve(m, y);
    for (std::size_t k = 0; k < DOF; ++k) z_[k] += h * v_[k];
}

}  // namespace natu::detail
