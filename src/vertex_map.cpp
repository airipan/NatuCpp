#include <algorithm>
#include <limits>
#include <string>

#include "math.hpp"
#include "natucpp/natucpp.hpp"

namespace natu {
namespace {

constexpr double MIN_WEIGHT = 1e-4;  // weights at or below this are dropped

bool finite(const Vec3& v) {
    return std::isfinite(v[0]) && std::isfinite(v[1]) && std::isfinite(v[2]);
}

void require(bool ok, const char* what) {
    if (!ok) throw Error(std::string("invalid vertex map: ") + what);
}

}  // namespace

VertexMap::VertexMap(const std::vector<Vec3>& vertices, const Vec3& tip, const Points& rest,
                     const VertexMapOptions& o)
    : scale_(o.size) {
    const auto positive = [](double x) { return std::isfinite(x) && x > 0.0; };
    require(positive(o.size), "size must be positive and finite");
    require(positive(o.spread), "spread must be positive and finite");
    require(positive(o.reach), "reach must be positive and finite");
    require(std::all_of(vertices.begin(), vertices.end(), finite), "vertices must be finite");
    require(finite(tip), "tip must be finite");
    require(std::all_of(rest.values.begin(), rest.values.end(), finite), "rest must be finite");

    const Vec3& n3 = rest[Point::N3];
    starts_.reserve(vertices.size() + 1);
    starts_.push_back(0);
    for (const Vec3& vertex : vertices) {
        std::array<double, POINT_COUNT> gauss;
        double nearest = std::numeric_limits<double>::infinity(), total = 0.0;
        for (std::size_t i = 0; i < POINT_COUNT; ++i) {
            double sum = 0.0;
            for (std::size_t a = 0; a < 3; ++a) {
                const double local = (vertex[a] - tip[a]) / o.size + n3[a];
                const double x = local - rest.values[i][a];
                sum += x * x;
            }
            const double distance = std::sqrt(sum), x = distance / o.spread;
            nearest = std::min(nearest, distance);
            gauss[i] = std::exp(-0.5 * (x * x));
            total += gauss[i];
        }
        if (total == 0.0) total = 1.0;
        const double q = std::max(0.0, 1.0 - nearest / o.reach);
        const double fade = q * q * (3.0 - 2.0 * q);
        for (std::size_t i = 0; i < POINT_COUNT; ++i) {
            const double w = fade * gauss[i] / total;
            if (w > MIN_WEIGHT) weights_.push_back({static_cast<Point>(i), w});
        }
        starts_.push_back(weights_.size());
    }
    weights_.shrink_to_fit();
}

std::vector<VertexWeight> VertexMap::weights(std::size_t vertex) const {
    if (vertex >= size()) throw std::out_of_range("VertexMap::weights: no such vertex");
    const auto at = [&](std::size_t i) {
        return weights_.begin() + static_cast<std::ptrdiff_t>(starts_[i]);
    };
    return {at(vertex), at(vertex + 1)};
}

void VertexMap::apply(const Points& displacement, const Mat3* rotation, Vec3* out,
                      std::size_t count) const {
    if (count != size())
        throw Error("length mismatch: expected " + std::to_string(size()) + ", got " +
                    std::to_string(count));
    for (std::size_t v = 0; v < count; ++v) {
        Vec3 local{};
        for (std::size_t i = starts_[v]; i < starts_[v + 1]; ++i) {
            const Vec3& d = displacement[weights_[i].point];
            for (std::size_t a = 0; a < 3; ++a) local[a] += weights_[i].weight * d[a];
        }
        for (double& x : local) x *= scale_;
        if (rotation)
            for (std::size_t i = 0; i < 3; ++i) out[v][i] = detail::dot((*rotation)[i], local);
        else
            out[v] = local;
    }
}

std::vector<Vec3> VertexMap::apply(const Points& displacement, const Mat3* rotation) const {
    std::vector<Vec3> out(size());
    apply(displacement, rotation, out.data(), out.size());
    return out;
}

}  // namespace natu
