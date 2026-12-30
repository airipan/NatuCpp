// How many people (a left and a right model each) fit in one 60 fps frame on this machine.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <thread>
#include <vector>

#include "bounce_loop.hpp"

using namespace natu;

namespace {

constexpr double FRAME_BUDGET_MS = 16.7;
constexpr const char* USAGE =
    "usage: crowd --adult [--people N | --find-max] [--threads N] [--frames N]\n";

struct Person {
    SwayModel left, right;
    Points moved_left{}, moved_right{};
};

class Crowd {
public:
    explicit Crowd(std::size_t people) {
        Options mirrored;
        mirrored.side = Side::Right;
        people_.reserve(people);
        for (std::size_t i = 0; i < people; ++i) {  // cycle through the 36 cases
            const auto volume = static_cast<Volume>(i / CONDITIONS.size() % VOLUMES_ML.size());
            const Condition condition = CONDITIONS[i % CONDITIONS.size()];
            people_.push_back({SwayModel(volume, condition, true),
                               SwayModel(volume, condition, true, mirrored)});
        }
    }

    void step(std::size_t threads) {
        const std::size_t n = people_.size(), workers = std::min(threads, n);
        std::vector<std::thread> pool;
        for (std::size_t k = 1; k < workers; ++k)
            pool.emplace_back([=] { step_people(n * k / workers, n * (k + 1) / workers); });
        step_people(0, n / workers);
        for (std::thread& t : pool) t.join();
        ++frame_;
    }

private:
    void step_people(std::size_t first, std::size_t last) {
        for (std::size_t i = first; i < last; ++i) {
            const std::size_t k = (i + frame_) % BounceLoop::FRAMES;
            Person& p = people_[i];
            p.moved_left = p.left.step(1 / BounceLoop::FPS, loop_.drives[k], loop_.arms[k]);
            p.moved_right = p.right.step(1 / BounceLoop::FPS, loop_.drives[k], loop_.arms[k]);
        }
    }

    BounceLoop loop_;
    std::vector<Person> people_;
    std::size_t frame_ = 0;
};

struct Stats {
    double median_ms, p95_ms;
};

Stats measure(std::size_t people, std::size_t threads, std::size_t frames) {
    Crowd crowd(people);
    crowd.step(threads);  // the first frame does not advance the dynamics, so it is not timed
    std::vector<double> ms;
    for (std::size_t i = 1; i < frames; ++i) {
        const auto start = std::chrono::steady_clock::now();
        crowd.step(threads);
        const std::chrono::duration<double, std::milli> spent = std::chrono::steady_clock::now() - start;
        ms.push_back(spent.count());
    }
    std::sort(ms.begin(), ms.end());
    const std::size_t n = ms.size();
    return {(ms[(n - 1) / 2] + ms[n / 2]) / 2,
            ms[static_cast<std::size_t>(std::ceil(0.95 * static_cast<double>(n))) - 1]};
}

// The largest crowd whose median frame fits, by doubling and then bisecting to within 5%.
std::size_t find_max(std::size_t threads, std::size_t frames) {
    const auto fits = [&](std::size_t people) {
        const double ms = measure(people, threads, frames).median_ms;
        std::printf("%8zu people: median %.3f ms\n", people, ms);
        return ms <= FRAME_BUDGET_MS;
    };
    if (!fits(1)) return 0;
    std::size_t low = 1, high = 2;
    while (fits(high)) {
        low = high;
        high *= 2;
    }
    while (high - low > 1 && 20 * (high - low) > low) {
        const std::size_t middle = low + (high - low) / 2;
        (fits(middle) ? low : high) = middle;
    }
    return low;
}

[[noreturn]] void usage(const std::string& reason) {
    std::fprintf(stderr, "crowd: %s\n%s", reason.c_str(), USAGE);
    std::exit(2);
}

}  // namespace

int main(int argc, char** argv) {
    bool adult = false, search = false;
    std::size_t people = 0, threads = 1, frames = 120;
    for (int i = 1; i < argc; ++i) {
        const std::string arg = argv[i];
        const auto value = [&](std::size_t least) {
            const std::string text = ++i < argc ? argv[i] : "";
            if (text.empty() || text.size() > 9 ||
                text.find_first_not_of("0123456789") != std::string::npos ||
                std::stoul(text) < least)
                usage(arg + " must be an integer of at least " + std::to_string(least));
            return static_cast<std::size_t>(std::stoul(text));
        };
        if (arg == "--adult") adult = true;
        else if (arg == "--find-max") search = true;
        else if (arg == "--people") people = value(1);
        else if (arg == "--threads") threads = value(1);
        else if (arg == "--frames") frames = value(2);
        else usage("unknown argument " + arg);
    }
    if (!adult) usage("--adult is required");
    if (search && people) usage("--find-max cannot be used with --people");

    if (search) {
        const std::size_t most = find_max(threads, frames);
        std::printf("about %zu people fit in %g ms per frame on %zu threads (an estimate: timings "
                    "vary from run to run)\n", most, FRAME_BUDGET_MS, threads);
    } else {
        if (!people) people = 1000;
        const Stats s = measure(people, threads, frames);
        std::printf("%zu people, %zu threads, %zu timed frames\n", people, threads, frames - 1);
        std::printf("median %.3f ms, p95 %.3f ms, %.3f us per person\n", s.median_ms, s.p95_ms,
                    s.median_ms * 1e3 / static_cast<double>(people));
    }
}
