// The made-up motion shared by bounce.cpp and crowd.cpp: an in-place cycle at 60 fps, up and
// down with a little twist, and swinging arms.
#pragma once

#include <cmath>
#include <vector>

#include "natucpp/natucpp.hpp"

struct BounceLoop {
    static constexpr double FPS = 60.0, HZ = 2.5;
    static constexpr std::size_t FRAMES = 24;

    std::vector<natu::Drive> drives;
    std::vector<double> arms;

    BounceLoop() {
        std::vector<natu::Vec3> positions;
        std::vector<natu::Mat3> rotations;
        for (std::size_t i = 0; i < FRAMES; ++i) {
            const double a = 2 * 3.141592653589793 * HZ * static_cast<double>(i) / FPS;
            const double yaw = 0.10 * std::sin(a), c = std::cos(yaw), s = std::sin(yaw);
            positions.push_back({0.0, 1.19 + 0.04 * std::cos(a), 0.0});
            rotations.push_back({{{c, 0, s}, {0, 1, 0}, {-s, 0, c}}});
            arms.push_back(natu::arm_swing(20 * std::sin(a), -20 * std::sin(a)));
        }
        drives = natu::drive_from_poses(positions, rotations, FPS, true);
    }
};
