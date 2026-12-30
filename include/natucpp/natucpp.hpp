// NatuCpp: the NatuPy / NatuRust model of natural breast motion, in C++17. For adult bodies only.
//
// Units are SI (m, s, rad). The frame is fixed to the thorax: x = body's left, y = up,
// z = forward. The equations are in docs/MODEL.md.
#pragma once

#include <array>
#include <cstddef>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string_view>
#include <vector>

namespace natu {

using Vec3 = std::array<double, 3>;
using Mat3 = std::array<Vec3, 3>;  // [row][column]

inline constexpr double GRAVITY = 9.80665;  // m/s^2

// Invalid input. A call that throws leaves the model, and any output array, unchanged.
class Error : public std::invalid_argument {
public:
    using std::invalid_argument::invalid_argument;
};

// The caller did not confirm that the body is an adult.
class NotAdultError : public Error {
public:
    using Error::Error;
};

// Volume of one breast. Only these have coefficients.
enum class Volume { Ml100, Ml200, Ml300, Ml400, Ml534_21, Ml635_07, Ml743_54, Ml859_93, Ml984_55 };
inline constexpr std::array<double, 9> VOLUMES_ML = {100.0,  200.0,  300.0,  400.0, 534.21,
                                                     635.07, 743.54, 859.93, 984.55};
constexpr double ml(Volume v) { return VOLUMES_ML[static_cast<std::size_t>(v)]; }
Volume volume_from_ml(double ml);  // throws unless ml is exactly one of VOLUMES_ML

enum class Condition { None, Bra, Sports, Bikini };
inline constexpr std::array<Condition, 4> CONDITIONS = {Condition::None, Condition::Bra,
                                                        Condition::Sports, Condition::Bikini};
const char* name(Condition c);
Condition condition_from_name(std::string_view name);  // English or NatuPy's Japanese aliases

enum class Side { Left, Right };

// The 19 surface points. N3 is the tip.
enum class Point { T1, T2, U1, U2, U3, U4, U5, M1, M2, M3, M4, M5, N1, N2, N3, N4, N5, B2, B3 };
inline constexpr std::size_t POINT_COUNT = 19;
const char* name(Point p);

// Motion of the thorax in its own frame. The default is standing still.
struct Drive {
    Vec3 specific_force{0.0, -GRAVITY, 0.0};  // gravity minus acceleration, m/s^2
    Vec3 angular_velocity{};                  // rad/s
    Vec3 angular_acceleration{};              // rad/s^2
};

// One (x, y, z) per Point, in metres.
struct Points {
    std::array<Vec3, POINT_COUNT> values{};

    Vec3& operator[](Point p) { return values[static_cast<std::size_t>(p)]; }
    const Vec3& operator[](Point p) const { return values[static_cast<std::size_t>(p)]; }
    friend bool operator==(const Points& a, const Points& b) { return a.values == b.values; }
    friend bool operator!=(const Points& a, const Points& b) { return !(a == b); }
};

struct Options {
    Side side = Side::Left;
    double softness = 1.0;  // 1 (standard) to 2: larger = stronger sway
    double damping = 1.0;   // 1 (standard) down to 0.25: smaller = longer sway
};

// Displacement of 19 surface points on one breast of an adult body.
//
// Use one instance per side and per motion. Copies are independent. Different instances may be
// used on different threads. A moved-from model may only be assigned to or destroyed.
class SwayModel {
public:
    // `adult` must be true: the model describes, and may only be attached to, adult bodies.
    SwayModel(Volume volume, Condition condition, bool adult, const Options& options = {});
    SwayModel(const SwayModel& other);
    SwayModel(SwayModel&& other) noexcept;
    SwayModel& operator=(const SwayModel& other);
    SwayModel& operator=(SwayModel&& other) noexcept;
    ~SwayModel();

    // Advance by dt seconds and return the displacement from standing. `arm` is the arm swing,
    // -1 to 1. The input is taken as linear between calls; the first call only sets the
    // starting input. Does not allocate.
    Points step(double dt, const Drive& drive, double arm = 0.0);

    // step() once per frame with the same dt. All input is checked before anything changes.
    // `arms` may be null (no arm swing).
    void run(double dt, const Drive* drives, const double* arms, Points* out, std::size_t frames);
    // An empty `arms` means no arm swing.
    std::vector<Points> run(double dt, const std::vector<Drive>& drives,
                            const std::vector<double>& arms = {});

    // Change softness and/or damping, also in the middle of a motion. nullopt keeps the value.
    void tune(std::optional<double> softness, std::optional<double> damping);

    // Return to standing still, keeping softness and damping. Call before an unrelated motion.
    void reset();

    const Points& rest() const;                          // the standing shape
    Points positions(const Points& displacement) const;  // rest() + displacement

    Volume volume() const;
    Condition condition() const;
    Side side() const;
    double softness() const;
    double damping() const;

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

// Arm input from the upper-arm angles seen from the thorax (degrees, hanging = 0, forward = +).
double arm_swing(double left_deg, double right_deg);

// One Drive per frame of an animated thorax.
//
// positions  world position of the thorax origin (m, y up), on the midline of the trunk, placed
//            so that the standing tip falls at SwayModel::rest()[Point::N3]
// rotations  matrices whose columns are the body's left, up and forward axes in the world
// loop       the frame after the last one is the first one again
//
// Accelerations are second derivatives, so smooth captured data before calling this.
std::vector<Drive> drive_from_poses(const std::vector<Vec3>& positions,
                                    const std::vector<Mat3>& rotations, double fps,
                                    bool loop = false);

struct VertexMapOptions {
    // Height of the character / 1.70 m. When it is not 1, also divide the thorax positions by it
    // before drive_from_poses().
    double size = 1.0;
    double spread = 0.022;  // m, width of the Gaussian that blends neighbouring points
    double reach = 0.05;    // m, distance from the nearest point at which a vertex stops moving
};

struct VertexWeight {
    Point point;
    double weight;
};

// Spreads the displacement of the 19 points smoothly over the vertices of a mesh.
// Build one per side, from that side's model.rest() and tip.
class VertexMap {
public:
    // vertices and tip are world positions in the rest pose, body facing +z, y up.
    VertexMap(const std::vector<Vec3>& vertices, const Vec3& tip, const Points& rest,
              const VertexMapOptions& options = {});

    std::size_t size() const { return starts_.size() - 1; }  // number of vertices
    bool empty() const { return size() == 0; }
    std::vector<VertexWeight> weights(std::size_t vertex) const;  // the nonzero ones

    // Write the displacement in metres to add to each skinned vertex; `count` must be size().
    // The result is in thorax axes, or in world axes when the thorax rotation is given.
    // Does not allocate.
    void apply(const Points& displacement, const Mat3* rotation, Vec3* out,
               std::size_t count) const;
    std::vector<Vec3> apply(const Points& displacement, const Mat3* rotation = nullptr) const;

private:
    double scale_;
    std::vector<std::size_t> starts_;  // vertex v owns weights_[starts_[v] .. starts_[v + 1])
    std::vector<VertexWeight> weights_;
};

}  // namespace natu
