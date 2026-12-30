#include <algorithm>

#include "math.hpp"
#include "natucpp/natucpp.hpp"

namespace natu {
namespace {

constexpr double ARM_SWING_DEG = 62.0;  // difference between the upper arms that counts as 1
constexpr std::size_t LOOP_PAD = 12;    // frames added at both ends of a loop

bool finite(const Vec3& v) {
    return std::isfinite(v[0]) && std::isfinite(v[1]) && std::isfinite(v[2]);
}

// a^T b: the rotation from frame a to frame b, seen from the body.
Mat3 relative(const Mat3& a, const Mat3& b) {
    Mat3 out{};
    for (std::size_t i = 0; i < 3; ++i)
        for (std::size_t j = 0; j < 3; ++j)
            for (std::size_t k = 0; k < 3; ++k) out[i][j] += a[k][i] * b[k][j];
    return out;
}

Vec3 rotation_vector(const Mat3& r) {
    const Vec3 axis{r[2][1] - r[1][2], r[0][2] - r[2][0], r[1][0] - r[0][1]};
    const double sine = std::sqrt(detail::dot(axis, axis)) / 2.0;
    const double angle = std::atan2(sine, (r[0][0] + r[1][1] + r[2][2] - 1.0) / 2.0);
    double k = 0.5;
    if (!(angle < 1e-6)) {
        if (sine == 0.0)
            throw Error("invalid poses: the rotation axis between adjacent frames is undefined");
        k = angle / (2.0 * sine);
    }
    return {k * axis[0], k * axis[1], k * axis[2]};
}

// Second derivatives of the cubic spline through one axis; the end frames repeat their neighbours.
std::vector<double> spline_second_derivative(const std::vector<Vec3>& p, std::size_t axis,
                                             double h) {
    const std::size_t n = p.size();
    std::vector<double> c(n), d(n), s(n);
    for (std::size_t i = 1; i + 1 < n; ++i) {
        const double m = 4.0 - c[i - 1];
        c[i] = 1.0 / m;
        d[i] = (6.0 * (p[i + 1][axis] - 2.0 * p[i][axis] + p[i - 1][axis]) / (h * h) - d[i - 1]) / m;
    }
    for (std::size_t i = n - 2; i > 0; --i) s[i] = d[i] - c[i] * s[i + 1];
    s[0] = s[1];
    s[n - 1] = s[n - 2];
    return s;
}

std::vector<Drive> open_drives(const std::vector<Vec3>& positions,
                               const std::vector<Mat3>& rotations, double h) {
    const std::size_t n = positions.size();
    std::array<std::vector<double>, 3> acc;
    for (std::size_t a = 0; a < 3; ++a) acc[a] = spline_second_derivative(positions, a, h);
    std::vector<Vec3> turn(n - 1);  // angular velocity between frames i and i + 1
    for (std::size_t i = 0; i + 1 < n; ++i) {
        turn[i] = rotation_vector(relative(rotations[i], rotations[i + 1]));
        for (double& x : turn[i]) x /= h;
    }

    std::vector<Drive> out(n);
    for (std::size_t i = 0; i < n; ++i) {
        const Vec3 world{-acc[0][i], -acc[1][i] - GRAVITY, -acc[2][i]};
        const std::size_t j = std::clamp<std::size_t>(i, 1, n - 2);
        for (std::size_t a = 0; a < 3; ++a) {
            double force = 0.0;
            for (std::size_t k = 0; k < 3; ++k) force += rotations[i][k][a] * world[k];
            out[i].specific_force[a] = force;
            out[i].angular_velocity[a] = i == 0       ? turn[0][a]
                                         : i == n - 1 ? turn[n - 2][a]
                                                      : (turn[i - 1][a] + turn[i][a]) / 2.0;
            out[i].angular_acceleration[a] = (turn[j][a] - turn[j - 1][a]) / h;
        }
    }
    return out;
}

}  // namespace

double arm_swing(double left_deg, double right_deg) {
    const double x = (left_deg - right_deg) / ARM_SWING_DEG;
    const double upper = x < 1.0 ? x : 1.0;  // NaN gives 1, as in NatuPy
    return upper > -1.0 ? upper : -1.0;
}

std::vector<Drive> drive_from_poses(const std::vector<Vec3>& positions,
                                    const std::vector<Mat3>& rotations, double fps, bool loop) {
    const std::size_t n = positions.size();
    if (n < 3 || n != rotations.size())
        throw Error("invalid poses: need at least 3 frames and as many rotations as positions");
    const bool all_finite =
        std::all_of(positions.begin(), positions.end(), finite) &&
        std::all_of(rotations.begin(), rotations.end(),
                    [](const Mat3& r) { return std::all_of(r.begin(), r.end(), finite); });
    if (!all_finite) throw Error("invalid poses: positions and rotations must be finite");
    if (!(fps > 0.0 && std::isfinite(fps)))
        throw Error("invalid poses: fps must be positive and finite");
    const double h = 1.0 / fps;
    if (h * h == 0.0 || !std::isfinite(h * h))
        throw Error("invalid poses: (1 / fps)^2 must be nonzero and finite");
    if (!loop) return open_drives(positions, rotations, h);

    // Repeat the loop at both ends so that its ends see periodic neighbours.
    std::vector<Vec3> p;
    std::vector<Mat3> r;
    p.reserve(n + 2 * LOOP_PAD);
    r.reserve(n + 2 * LOOP_PAD);
    for (std::size_t k = 0; k < n + 2 * LOOP_PAD; ++k) {
        const std::size_t i = (k + n * LOOP_PAD - LOOP_PAD) % n;
        p.push_back(positions[i]);
        r.push_back(rotations[i]);
    }
    const std::vector<Drive> full = open_drives(p, r, h);
    const auto first = full.begin() + static_cast<std::ptrdiff_t>(LOOP_PAD);
    return {first, first + static_cast<std::ptrdiff_t>(n)};
}

}  // namespace natu
