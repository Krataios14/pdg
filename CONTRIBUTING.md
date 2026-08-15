# Contributing to pdg

Thanks for taking an interest in `pdg`. Contributions are welcome across the
solver, guidance algorithms, simulation, examples, tests, and documentation.
Changes do not have to be large: a well-isolated numerical edge case or a clearer
explanation of an assumption can be especially valuable here.

## Before starting

For a bug fix, please include a small reproducible case or enough numerical
output to identify the failure. For a new public API, solver feature, dependency,
or change to the mathematical formulation, open an issue first so the approach
can be discussed before substantial work begins. Issues marked `good first issue`
or `help wanted` are intended for outside contributors.

This project deliberately has no third-party runtime dependencies. Please do not
introduce one without prior discussion.

## Building and testing

The supported baseline is C++17 with CMake 3.16 or newer.

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release --parallel
ctest --test-dir build -C Release --output-on-failure
```

The CI matrix builds and tests on Linux, macOS, and Windows. Before opening a
pull request, also run the examples affected by your change. From a single-config
build, for example:

```bash
./build/ex_3dof_mars
./build/ex_6dof_landing
./build/ex_monte_carlo 25
```

Multi-config generators such as Visual Studio place these executables under
`build/Release`.

### Sanitizer builds (Linux)

The CI runs a dedicated Ubuntu job that builds with AddressSanitizer and
UndefinedBehaviorSanitizer. To reproduce locally:

```bash
cmake -S . -B build-san -DCMAKE_BUILD_TYPE=Debug \
  -DCMAKE_CXX_FLAGS="-fsanitize=address,undefined -fno-omit-frame-pointer -fno-sanitize-recover=undefined" \
  -DCMAKE_EXE_LINKER_FLAGS="-fsanitize=address,undefined"
cmake --build build-san --parallel
ctest --test-dir build-san --output-on-failure
```

These flags are local to `build-san`; use a separate build directory for normal
or installable artifacts.

## Code and numerical expectations

- Match the style and naming of the surrounding code. Public declarations live
  under `include/pdg`; implementations live under `src`.
- Keep the solver hot path bounded and allocation-free. Work that can be done in
  setup should not be moved into repeated `solve()` calls.
- Preserve deterministic behavior for fixed inputs and seeds, including across
  Monte Carlo thread counts.
- Make units and coordinate conventions explicit. Avoid unexplained scaling
  constants or tolerances.
- Check return statuses rather than relying on exceptions in guidance or solver
  paths.
- Keep changes focused. Mechanical cleanup is best separated from changes to an
  algorithm so numerical review remains possible.

Changes to an optimization method need more than a convergence assertion.
Please describe the formulation or reference being implemented and add checks
for the relevant invariants: primal and dual residuals, cone feasibility,
lossless-convexification tightness, dynamic consistency, infeasibility status,
or another quantity appropriate to the change. Tests should use tolerances that
reflect the conditioning of the problem rather than the output of one machine.

## Adding tests

Tests use the small framework in `tests/test_framework.hpp` and are registered in
`CMakeLists.txt`. Put a regression test at the lowest layer that exposes the
problem. A solver defect should normally have a solver-level case rather than
only an end-to-end landing test.

If a change affects runtime or workspace size, include before-and-after numbers
for a representative problem and state the compiler and build type used.

## Documentation and examples

Examples should be deterministic, finish in a reasonable time, and explain the
engineering meaning of their parameters. Claims about an algorithm or physical
model should cite the primary paper or standard where possible. Please update
the README when a public type, build requirement, or supported capability
changes.

## Pull requests

A useful pull request includes:

- a concise explanation of the problem and the chosen approach;
- tests that fail without the change and pass with it;
- the commands used for verification;
- any compatibility, allocation, or performance implications; and
- references for new mathematical or physical models.

By contributing, you agree that your contribution may be distributed under the
MIT license used by this repository.
