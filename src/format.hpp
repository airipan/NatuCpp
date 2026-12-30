#pragma once

#include <cstdio>
#include <cstdlib>
#include <string>

namespace natu::detail {

// Short text that reads back as x.
inline std::string shortest(double x) {
    char text[40];
    for (int digits = 6; digits <= 17; ++digits) {
        std::snprintf(text, sizeof text, "%.*g", digits, x);
        if (std::strtod(text, nullptr) == x) break;
    }
    return text;
}

}  // namespace natu::detail
