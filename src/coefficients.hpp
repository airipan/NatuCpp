#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <vector>

#include "natucpp/natucpp.hpp"

namespace natu::detail {

inline constexpr std::size_t DOF = 5;
inline constexpr std::size_t OUTPUTS = 3 * POINT_COUNT;
inline constexpr std::size_t HISTORY_FEATURES = 196;
inline constexpr std::size_t MEMORY_FEATURES = 26;
inline constexpr std::size_t STATE_FEATURES = 28;

using State = std::array<double, DOF>;
using StateMatrix = std::array<State, DOF>;
using Outputs = std::array<double, OUTPUTS>;
using FlatDrive = std::array<double, 9>;

// All weight matrices are stored as [feature * OUTPUTS + output].
struct DynamicsCoefficients {
    struct Strap {
        State direction;
        double slack, damping;
    };
    Vec3 center;
    std::array<Vec3, DOF> force, spin;
    std::array<std::array<double, 6>, DOF> spin_squared;
    State arm;
    StateMatrix stiffness, damping;
    std::array<Strap, 12> straps;
    double corner, stop_radius, stop_stiffness;
};

struct ReadoutCoefficients {
    double bend_limit;
    std::array<Vec3, POINT_COUNT> rest;
    std::array<double, POINT_COUNT> limit;
    std::size_t features;
    std::vector<double> weights;
};

struct HistoryCoefficients {
    double cap_mm;
    std::vector<double> weights;
};

// Only for 400 mL with a bra.
struct Readout400Coefficients {
    Vec3 tau;
    double level, arm_weight;
    std::vector<double> memory_weights;
    std::array<double, POINT_COUNT> vertical;
    double vertical_level;
    std::vector<double> state_weights;
    double vertical_soften;
};

struct Coefficients {
    DynamicsCoefficients dynamics;
    ReadoutCoefficients readout;
    HistoryCoefficients history;
    std::optional<Readout400Coefficients> readout400;
};

// Decoded on first use, then shared for the life of the program. Thread-safe.
const Coefficients& coefficients(Volume volume, Condition condition);

extern const std::size_t coefficient_count;
extern const std::uint64_t coefficient_bits[];  // the doubles of all 36 cases, as bit patterns

}  // namespace natu::detail
