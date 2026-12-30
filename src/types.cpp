#include <string>

#include "format.hpp"
#include "natucpp/natucpp.hpp"

namespace natu {

Volume volume_from_ml(double ml) {
    std::string list;
    for (std::size_t i = 0; i < VOLUMES_ML.size(); ++i) {
        if (VOLUMES_ML[i] == ml) return static_cast<Volume>(i);
        list += (i ? ", " : "") + detail::shortest(VOLUMES_ML[i]);
    }
    throw Error("volume must be one of " + list + " mL (one breast): " + detail::shortest(ml));
}

const char* name(Condition c) {
    switch (c) {
        case Condition::None: return "none";
        case Condition::Bra: return "bra";
        case Condition::Sports: return "sports";
        case Condition::Bikini: return "bikini";
    }
    throw Error("unknown condition");
}

Condition condition_from_name(std::string_view text) {
    for (Condition c : CONDITIONS)
        if (text == name(c)) return c;
    if (text == "なし") return Condition::None;
    if (text == "ブラ") return Condition::Bra;
    if (text == "スポブラ") return Condition::Sports;
    if (text == "ビキニ") return Condition::Bikini;
    throw Error("condition must be one of none, bra, sports, bikini: " + std::string(text));
}

const char* name(Point p) {
    static constexpr std::array<const char*, POINT_COUNT> NAMES = {
        "T1", "T2", "U1", "U2", "U3", "U4", "U5", "M1", "M2", "M3",
        "M4", "M5", "N1", "N2", "N3", "N4", "N5", "B2", "B3"};
    const auto i = static_cast<std::size_t>(p);
    if (i >= NAMES.size()) throw Error("unknown point");
    return NAMES[i];
}

}  // namespace natu
