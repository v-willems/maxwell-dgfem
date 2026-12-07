# Maxwell-DGFEM

https://github.com/user-attachments/assets/c66a243e-4c41-4c31-832f-f07577778cf8

## Introduction

A discontinuous Galerkin finite element solver for Maxwell’s equations in the time domain - it **simulates electromagnetic waves**! The solver operates on tetrahedral meshes and uses local Nédélec basis functions with centered numerical fluxes across shared faces. A prescribed incident field excites the TE10-mode wave in the waveguide, while Silver-Müller absorbing boundary conditions were implemented to reduce reflections at the domain boundaries.

## Build and run

### Requirements

- A C++20 compiler.
- [CMake](https://cmake.org/) 4.2 or newer.
- [Eigen](https://gitlab.com/libeigen/eigen) 5.0 or newer.
- [Gmsh](https://gmsh.info/), including its C++ headers, library, and CMake package.
- OpenMP support; Apple Clang requires [libomp](https://formulae.brew.sh/formula/libomp).
- Git and internet access for the first CMake configuration.
- A desktop environment with OpenGL support for the viewer.

CMake downloads [Polyscope](https://github.com/nmwsharp/polyscope) v2.6.1 and [tqdm-cpp](https://github.com/mraggi/tqdm-cpp) automatically. They do not need to be installed separately.

### macOS with Homebrew

The current build configuration targets macOS with Apple Clang and Homebrew under `/opt/homebrew`, as used on Apple Silicon. Other platforms may require adjustments to the compiler and dependency paths in `CMakeLists.txt`.

Install the Xcode Command Line Tools if needed:

```sh
xcode-select --install
```

Install the dependencies:

```sh
brew install cmake eigen gmsh libomp
```

The Homebrew packages are documented here: [CMake](https://formulae.brew.sh/formula/cmake), [Eigen](https://formulae.brew.sh/formula/eigen), [Gmsh](https://formulae.brew.sh/formula/gmsh), and [libomp](https://formulae.brew.sh/formula/libomp).

### Compile

From the repository root:

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel 2
```

Use `Release` for simulation: it enables optimization, including `-O3` and `-march=native` for the solver and application. Increase the build parallelism if desired; this controls compilation jobs, independently of the solver's OpenMP threads.

### Launch a simulation

Start with the included coarse waveguide mesh:

```sh
./build/fast -m geometry/debug_cube_very_coarse.msh -f 15
```

| Option | Meaning |
| --- | --- |
| `-m <file.msh>` | Input mesh path; required. |
| `-f <frequency>` | Excitation frequency in GHz; defaults to `15`. |
| `-h` | Print usage information. |

Run these commands from the repository root so the example mesh path resolves. Matrix assembly and solver preparation finish before the viewer opens.

In the **Simulation** panel:

- Enable **Simulate** to run; disable it to pause.
- Press **Reset** to clear the fields and restart the solver's time counter. Pause first if you want to remain at the initial state.
- Select **E field** or **H field**.
- Move **Component** between `0`, `1`, and `2` for the x, y, and z components.
- Inspect the FPS and steps computed in the last simulation frame.

The viewer targets 30 FPS and advances the solver in batches between display updates. Display frequency is independent of the numerical time step.

To select an OpenMP thread count, set it when launching the application, for example:

```sh
OMP_NUM_THREADS=4 ./build/fast -m geometry/debug_cube.msh -f 15
```

### Input meshes

Use first-order tetrahedral Gmsh meshes. Boundary surfaces must have the physical group names expected by the loader:

| Physical surface group | Role |
| --- | --- |
| `ABCI` | Input port with incident excitation and an absorbing boundary condition. |
| `ABCO` | Absorbing output port. |
| `Dirichlet` | Waveguide walls. |

The current excitation assumes a rectangular waveguide aligned with the x-axis. The source frequency must exceed the selected mode's cutoff; the solver rejects frequencies below or at cutoff. The `.geo` files in `geometry/` provide example geometries and boundary assignments.

## Working

- Importing tetrahedral meshes and boundary groups through Gmsh.
- Assembling local element matrices and face-coupling operators with Eigen.
- Advancing the electric and magnetic fields with OpenMP-parallel element loops.
- Reusing two coefficient buffers per field instead of retaining every epoch.
- Exposing the current coefficients through a read-only `StateView`.
- Reconstructing physical E/H fields at tetrahedron centers through `CompleteFieldEvalutor`.
- Displaying field components as cell scalar quantities in Polyscope.
- Interactive run/pause, reset, E/H selection, component selection, and FPS display.

The current executable runs with vacuum material properties and a 1 W TE10 excitation. Field reconstruction and visualization are separate from the numerical solver; the controller accepts the abstract `FieldEvaluator` interface.

## TODO

- [ ] Publish the cleaned up derivation and easy to follow explanation.
- [ ] Implement recording mode with configurable sampling and bounded-memory disk output.
- [ ] Add a test/diagnostic recorder for energy traces, boundary power, and selected snapshots.
- [ ] Adapt the existing tests to the new state/evaluator interfaces and restore them to CMake.
- [ ] Add slice and arbitrary-point field evaluators, including sample-to-geometry mappings.
- [ ] Restore slice export through the new evaluator/recorder design
- [ ] Reuse evaluator output buffers and cache transformed basis values for fixed sample locations.
- [ ] Synchronize the controller's step counters with solver epochs, including the first step.
- [ ] Clean up command-line parsing and expose run/recording configuration; `-n` and `-o` are currently inactive.
- [ ] Remove hard-coded dependency paths and pin the tqdm-cpp revision for reproducible builds.

Tests are currently excluded from CMake while the solver interface migration is in progress.

## AI disclaimer

The mathematical formulation and core solver implementation are my own. AI assistance was used to check parts of the derivation and support testing, debugging, visualization integration, and build configuration.

In particular, generative AI was used to:
- generate tests and to generate debugging geometries
- help with debugging
- assist with the Polyscope transition
- write the `CMakeLists.txt` and resolve dependency issues
- correct the derivation (checked the algebra, sign errors)
- write the installation instructions in the `README.md`
