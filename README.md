# NatuCpp

A C++17 port of [NatuPy](https://github.com/mino-minomushi/NatuPy) (Python) and
[NatuRust](https://github.com/takurot/NatuRust) (its Rust port): a light model of natural breast motion for 3D
avatars, fitted to finite element analysis. Give it the motion of the thorax; it returns the displacement of 19 points
on the breast surface. The two originals compute the same model, so this is one library.

**For adult bodies only.** The constructor needs `adult = true` and the command line needs `--adult`.
As in the originals, the model was compared with FEM, not with measurements on people. The
[limits listed by NatuPy](https://github.com/mino-minomushi/NatuPy#limits) apply here too.

No dependencies beyond the standard library.

## Build

```bash
cmake -S . -B build
cmake --build build
ctest --test-dir build --output-on-failure
```

With Visual Studio or Xcode generators, add `--config Release` to the second command and `-C Release` to the third.

Without CMake:

```bash
c++ -std=c++17 -O3 -ffp-contract=off -Iinclude src/*.cpp cli/main.cpp -o natucpp
```

To use it in your own project, `add_subdirectory(NatuCpp)` and link `natucpp::natucpp`, or add `src/*.cpp` and
`include/` to your build. Errors are C++ exceptions, so they must be enabled. Do not use `-ffast-math`.

## Use

```cpp
#include "natucpp/natucpp.hpp"
using namespace natu;

std::vector<Drive> drives = drive_from_poses(positions, rotations, 60, /*loop=*/true);

Options options;                 // side, softness, damping
options.side = Side::Left;
SwayModel model(Volume::Ml400, Condition::Sports, /*adult=*/true, options);
for (const Drive& d : drives) {
    Points moved = model.step(1.0 / 60, d, /*arm=*/0.0);  // metres, thorax frame
    Vec3 tip = moved[Point::N3];                          // (left, up, forward)
}
```

- `VertexMap` spreads the 19 points over the vertices of a mesh.
- `step`, the pointer form of `run`, and the pointer form of `VertexMap::apply` do not allocate.
- Use one model per side and per motion, or call `reset()`. Different models can run on different threads.
- [`examples/character.cpp`](examples/character.cpp) goes from a chest bone to moved vertices.
- The whole API is in [`natucpp.hpp`](include/natucpp/natucpp.hpp), the equations in [`docs/MODEL.md`](docs/MODEL.md).
- Axes for Blender, Unity, Unreal and glTF: [NatuPy's USAGE.md](https://github.com/mino-minomushi/NatuPy/blob/main/docs/USAGE.md).

Command line, with the same CSV format as the originals:

```bash
build/natucpp tests/data/run_unseen.csv --volume 400 --condition bra --adult -o out.csv
```

## Speed

About 290 times faster than NatuPy, and the same speed as NatuRust. All three print identical results.

| | NatuPy | NatuRust | NatuCpp |
|---|---|---|---|
| One step, 400 mL `none`, 60 Hz | 608 µs | not measured | 2.08 µs |
| Crowd of 1,000 people, 1 thread | not measured | 4.30 ms per frame | 4.24 ms per frame |
| Crowd of 5,000 people, 4 threads | not measured | 6.24 ms | 6.08 ms |
| Crowd of 8,000 people, 8 threads | not measured | 5.71 ms | 5.70 ms |
| People in one 60 fps frame (16.7 ms), 1 thread | not measured | 3,328 to 3,840 | 3,840 to 3,968 |
| People in one 60 fps frame (16.7 ms), 8 threads | not measured | 23,552 to 24,576 | 22,528 to 23,552 |

- One person is two models, left and right. This is the time for the 19 points only, without mesh vertices or rendering.
- Measured on 30 December 2026 on an Apple M5 Max with macOS 27.3, Apple clang 21, rustc 1.101.0 and Python 3.9.6, with
  other programs running. The small differences between NatuRust and NatuCpp are within the noise.
- Crowd rows: each program's own `crowd` example, run in turns. Time per frame is the median of 5 runs of 239 frames;
  the largest crowds are the range of 3 searches.
- Identical results: the CSV output of the three command lines, in 144 runs over all 36 cases and two motions.

To measure on your machine:

```bash
build/crowd --adult --people 1000 --threads 1
build/crowd --adult --find-max --threads 8
```

## Differences from the originals

Results are the same. Invalid input is handled as in NatuRust, which is stricter than NatuPy: `dt` over 3600 s,
non-finite poses and an undefined rotation axis are errors. The command line rejects abbreviated options and a `t`
that does not increase.

Not ported: NatuRust's Python bindings, its HTML demos (crowd and mesh viewer), and the scripts that compare the model
with FEM.

`tools/compare_natupy.py` compares the command line with an installed or cloned NatuPy.

## License

[MIT](LICENSE), copyright (c) 2026 るー (@ru__ru__ru__ru), as in the originals. The coefficients come from NatuPy by way of
NatuRust's `coefficients.bin`. `tests/data/run_unseen.csv` is based on another MIT project: see
[THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).
