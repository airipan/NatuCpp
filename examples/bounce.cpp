// Smallest complete use: an animated thorax at 60 fps in, displacement of the tip out.
#include <cstdio>

#include "bounce_loop.hpp"

int main() {
    using namespace natu;
    const BounceLoop loop;
    const std::size_t n = BounceLoop::FRAMES;

    SwayModel left(Volume::Ml400, Condition::Sports, /*adult=*/true);
    Options mirrored;
    mirrored.side = Side::Right;
    SwayModel right(Volume::Ml400, Condition::Sports, /*adult=*/true, mirrored);

    for (std::size_t i = 0; i < 4 * n; ++i) {  // three laps to settle, then print the fourth
        const Points a = left.step(1 / BounceLoop::FPS, loop.drives[i % n], loop.arms[i % n]);
        const Points b = right.step(1 / BounceLoop::FPS, loop.drives[i % n], loop.arms[i % n]);
        if (i >= 3 * n)
            std::printf("%.3f s  left %+7.2f mm  right %+7.2f mm\n",
                        static_cast<double>(i) / BounceLoop::FPS, 1000 * a[Point::N3][1],
                        1000 * b[Point::N3][1]);
    }
}
