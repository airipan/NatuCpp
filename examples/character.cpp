// From a character's chest bone to moved vertices: the whole path, with made-up data.
//
// Everything here is in metres, y up, and the character faces +z in the rest pose.
#include <cmath>
#include <cstdio>
#include <vector>

#include "natucpp/natucpp.hpp"

using namespace natu;

namespace {

constexpr double MODEL_HEIGHT = 1.70;  // m, height of the adult body the model was made from

Vec3 mul(const Mat3& r, const Vec3& v) {
    Vec3 out{};
    for (std::size_t i = 0; i < 3; ++i)
        for (std::size_t j = 0; j < 3; ++j) out[i] += r[i][j] * v[j];
    return out;
}

Mat3 mul(const Mat3& a, const Mat3& b) {
    Mat3 out{};
    for (std::size_t i = 0; i < 3; ++i)
        for (std::size_t j = 0; j < 3; ++j)
            for (std::size_t k = 0; k < 3; ++k) out[i][j] += a[i][k] * b[k][j];
    return out;
}

Mat3 transposed(const Mat3& a) {
    Mat3 out{};
    for (std::size_t i = 0; i < 3; ++i)
        for (std::size_t j = 0; j < 3; ++j) out[i][j] = a[j][i];
    return out;
}

struct Poses {
    std::vector<Vec3> positions;
    std::vector<Mat3> rotations;
};

// Chest bone (world position and rotation per frame) -> thorax origin and body axes.
//
// tip  world position of the left tip in the rest pose
// n3   model.rest()[Point::N3] multiplied by the size of the character (height / 1.70)
Poses thorax_from_bone(const Poses& bone, const Vec3& rest_position, const Mat3& rest_rotation,
                       const Vec3& tip, const Vec3& n3) {
    const Vec3 origin{rest_position[0], tip[1] - n3[1], tip[2] - n3[2]};  // on the midline
    Vec3 offset;
    for (std::size_t a = 0; a < 3; ++a) offset[a] = origin[a] - rest_position[a];
    Poses out;
    for (std::size_t i = 0; i < bone.positions.size(); ++i) {
        // Turn since the rest pose. At rest this is the identity.
        const Mat3 body = mul(bone.rotations[i], transposed(rest_rotation));
        const Vec3 shift = mul(body, offset);
        Vec3 p = bone.positions[i];
        for (std::size_t a = 0; a < 3; ++a) p[a] += shift[a];
        out.positions.push_back(p);
        out.rotations.push_back(body);
    }
    return out;
}

}  // namespace

int main() {
    constexpr std::size_t frames = 40;
    const double fps = 60, size = 1.60 / MODEL_HEIGHT;
    const Vec3 tip{0.095, 1.13, 0.12};
    const Vec3 rest_position{0.0, 1.10, -0.02};
    const Mat3 rest_rotation{{{1, 0, 0}, {0, 0, 1}, {0, -1, 0}}};  // this bone's z axis points down

    Options options;
    options.softness = 1.3;
    SwayModel left(Volume::Ml400, Condition::Bra, /*adult=*/true, options);
    Vec3 n3 = left.rest()[Point::N3];
    for (double& x : n3) x *= size;

    // A made-up in-place cycle: two bounces and one twist.
    Poses bone;
    for (std::size_t i = 0; i < frames; ++i) {
        const double a = 2 * 3.141592653589793 * static_cast<double>(i) / frames;
        const double yaw = 0.12 * std::sin(a), c = std::cos(yaw), s = std::sin(yaw);
        bone.positions.push_back({0.0, 1.10 + 0.035 * std::cos(2 * a), -0.02});
        bone.rotations.push_back(mul(Mat3{{{c, 0, s}, {0, 1, 0}, {-s, 0, c}}}, rest_rotation));
    }

    Poses thorax = thorax_from_bone(bone, rest_position, rest_rotation, tip, n3);
    // The model works at its own size: divide positions by size here. VertexMap multiplies the
    // result by size.
    for (Vec3& p : thorax.positions)
        for (double& x : p) x /= size;
    const std::vector<Drive> drives = drive_from_poses(thorax.positions, thorax.rotations, fps, true);

    const char* names[] = {"tip", "above", "collarbone"};
    VertexMapOptions map_options;
    map_options.size = size;
    const VertexMap map({tip, {0.095, 1.19, 0.09}, {0.06, 1.32, 0.03}}, tip, left.rest(), map_options);

    for (std::size_t i = 0; i < 4 * frames; ++i) {  // three laps to settle, then keep the fourth
        const Points moved = left.step(1 / fps, drives[i % frames]);
        if (i < 3 * frames || i % 5 != 0) continue;
        // Add these to the skinned vertex positions.
        const std::vector<Vec3> world = map.apply(moved, &thorax.rotations[i % frames]);
        std::printf("frame %2d", static_cast<int>(i % frames));
        for (std::size_t v = 0; v < world.size(); ++v)
            std::printf("%s%s %+6.1f mm up", v ? "   " : "  ", names[v], 1000 * world[v][1]);
        std::printf("\n");
    }
}
