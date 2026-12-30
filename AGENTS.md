# sandreco — Agent Guidelines

## Project Overview
`sandreco` is a reconstruction framework for DUNE/ND/SAND, based on the [ufw](https://baltig.infn.it/dune/ufw) framework. It produces analysis-oriented CAF-like `.root` files. The project is C++17, built and deployed inside containerized environments from `baltig.infn.it:4567/dune/sand-ci/sandreco-ci`.
The reconstruction flow includes steps such as digitization, clustering, track finding, etc... Each step is represented by a module.

## Code Layout
```
include/          — Public headers + managed data (ufw managed types)
  common/         — Shared data structures (track, digi, hit, sand, array, scalar, etc.)
  grain/          — GRAIN subdetector types (grain, image, photons, voxels, point_cloud, digi)
  ecal/           — ECAL subdetector types (slice, photo_electron, digit)
  tracker/        — Tracker types (digi, cluster_container)
  caf/            — CAF wrapper
src/
  processes/      — Algorithm modules (ufw::process subclasses)
  filters/        — Filter modules
  streamers/      — I/O streamers (rarely written from scratch)
  data/           — Complex data (ufw complex data: geometry, truth info, etc.)
tests/
  standalone/     — Boost-based unit tests
  framework/      — Framework-level integration tests (.json configs)
  data/           — Small test data files
tools/cmake/      — Custom CMake modules
docs/             — Doxygen docs for humans
```

## Module Development
Each algorithm, data type, or streamer is its own module (shared library). Use the provided CMake helpers:
- `sandreco_add_process(name)` — for process/algorithm modules
- `sandreco_add_complex_data(name)` — for complex data modules (exports headers)
- One CMake per module, one library per CMake
- more info at `docs/writing_new_modules.md`

### Naming conventions
- Namespace: `sand::` for general things, otherwise `sand::<subdetector>::` (e.g. `sand::grain::`, `sand::tracker::`)
- Module/library name: fully qualified class name with `::` replaced by `_` (e.g. `sand_grain_detector_response_fast`)
- Folder structure mirrors the namespace hierarchy under `src/processes/<subdetector>/`, `src/filters/<subdetector>/`, etc.
- Store public ids: a shared-object store declared with `SAND_SHARED_COLLECTION(NS, T, NAME)` registers the public id `NAME`+`_store` (e.g. `grain_hits_store`); the `_store` suffix is reserved for these stores — never use it for any other variable or branch name.

## Code Style
- **Indent**: 2 spaces, no tabs
- **Line width**: 120 characters
- **Braces**: K&R-style (Allman-like for inheritance lists)
- **Short functions/lambdas**: allowed on a single line; if/for/while blocks: never
- **Include sorting**: case-sensitive, ordered by category (`<` system → `<third-party` → `"internal"`)
- `clang-format` config is in `.clang-format`. Apply with `clang-format -i <file>` or via the CMake `ClangFormat` module.
- prefer `m_member` in new code, match existing otherwise
- prefer using exisitng functions and libraries over new code

### Logging and exceptions
All printing and error reporting goes through the ufw macros (`ufw/utils.hpp`) — nothing else may print or report errors: no `std::cout`/`std::cerr`/`std::clog`, no `printf` family, no `fmt::print`/`std::print`, no Geant4 `G4cout`/`G4cerr`, no direct `spdlog` calls, no ROOT `Printf`, no raw `throw`, no `abort`/`exit`. Classify every message:
- **`UFW_DEBUG`** — trivial or diagnostic information (progress chatter, internal names, values useful only when tracing).
- **`UFW_INFO`** — useful information about what the job is doing (configuration, main steps).
- **`UFW_WARN`** — unexpected situations that are ignored and the run continues.
- **`UFW_ERROR(...)`** — unrecoverable: logs and throws `ufw::exception`. When callers or tests rely on the type (documented `@throws`), use `UFW_EXCEPT(type, args...)`, which logs and throws that type: `UFW_EXCEPT(std::invalid_argument, "sand::tracker::kalman: the PDG code of the fit hypothesis must not be zero");`
- **`UFW_FATAL`** — unrecoverable, terminates the job. **`UFW_ASSERT(cond, "message {}", arg)`** checks invariants that cannot fail on any input; check inputs with `UFW_EXCEPT` instead.
- fmt format strings everywhere: `UFW_INFO("Magnetic field: {}.", f.description());`
- **Rethrow** inside a `catch` with `throw;`. `static_assert` is fine for compile-time facts; `UFW_EXCEPT` cannot be used in a `constexpr` function.
- **Expected failures are returned, not thrown**: a per-track fit failure is a status and a reason in the result (e.g. the DAF's `daf_outcome`).
- The rule applies to the whole repository.

### Monte Carlo truth
`sand_tracker_mc_truth` is for validation only: no reconstruction component may use it, directly or through another library. Only its allow-list (`ALLOWED` in `tests/code_rules/check_mc_truth_boundary.py`: `ideal_candidates`, the validation of issue 181, tests) may link it or include its headers; the ctest `mc_truth_boundary` enforces it.

## Dependencies
Critical external libraries: `ROOT`, `ufw`, `spdlog`, `pybind11`, `duneanaobj`, `Boost` (tests). Complex data libraries like `sand_geoinfo` are internal dependencies listed in each module's `target_link_libraries`.

## CI/CD
- **GitLab CI** (`.gitlab-ci.yml`): builds with Debug + docs, installs, runs ctest
- **GitHub Actions** (`.github/workflows/build.yml`): same build/test flow
- Both use the `baltig.infn.it:4567/dune/sand-ci/sandreco-ci` container image

## Building and Testing Inside Container

All building and testing must be performed inside the `sandreco-ci` podman container, which is running (if sandreco-ci is not running, try starting it; also try `sand-dev` or `sand-dev-cpu` which are richer containers).
 - The container provides the full development environment with all dependencies (ROOT, ufw, spdlog, etc.) pre-installed.
 - Dependencies are not installed outside the container and building will not be possible outside of it.
 - The container mounts the project folder `<local path>/sandreco` under a different name: `/home/sand/sandreco/`.
 - The container also mounts the `ufw` library project folder `<local path>/ufw` under a different name: `/home/sand/ufw/`.

### Configure, build and install command
Configuring is important whenever you make changes in include/ or make commits, as it picks up files and commit hash
 - Configure `podman exec -w /home/sand/sandreco/build/ sandreco-ci bash -c "cmake -S .. -B . -DCMAKE_BUILD_TYPE=Debug -DBUILD_DOCUMENTATION=OFF -DCMAKE_INSTALL_PREFIX=/usr/local/"`
 - Build and install `podman exec -w /home/sand/sandreco/build/ sandreco-ci bash -c "cmake --build . -j8 && cmake --install .`
 Build takes a couple of minutes

### Run all tests command
 `podman exec -w /home/sand/sandreco/build/ sandreco-ci bash -c "ctest --parallel 4 --output-on-failure`
 Tests may take up to 20 minutes, recommend background execution

### Run one test command
 `podman exec -w /home/sand/sandreco/build/ sandreco-ci bash -c "ctest -R <test name>`
 test name will be one of the tests from `tests/standalone` or `tests/framework`.
 Tests with the same hundreds digit may have data dependencies and need to be run in order.

### Available tests
- **Standalone tests**: `tests/standalone/` — Boost.UnitTestFramework, header-only test executables. Include `tools/cmake/standalone_test.cmake` and use `add_test_with_libs()`.
- **Framework tests**: `tests/framework/` — sample `.json` configs that exercise the full pipeline. Keep test data under ~100KB.
- New tests should be added here too

## Caution
This project is under development by several people and agents at once:
- When your changes impact APIs, file formats, etc... **review active work on other recent branches to predict upcoming conflicts.**.
- Consider active at a minimum all work branching from or after the latest tag.
- Impact on produced file formats **must involve human review**.
