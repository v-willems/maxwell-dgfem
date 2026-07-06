#include "visualizer.h"
#include <array>
#include <iostream>

#include <gmsh.h> // Gmsh C++ API

#include "matrix_manager.h"
#include "mesh.h"
#include "solver.h"

int main() {
  gmsh::initialize();
  Mesh m{};
  m.build("../../geometry/debug_cube_fine.msh");
  std::array<size_t, 4> abc_i_axis_counts{};
  std::array<size_t, 4> abc_o_axis_counts{};
  std::cout << "ABCI boundary planes x/y/z/other: " << abc_i_axis_counts[0]
            << "/" << abc_i_axis_counts[1] << "/" << abc_i_axis_counts[2] << "/"
            << abc_i_axis_counts[3] << "\n";
  std::cout << "ABCO boundary planes x/y/z/other: " << abc_o_axis_counts[0]
            << "/" << abc_o_axis_counts[1] << "/" << abc_o_axis_counts[2] << "/"
            << abc_o_axis_counts[3] << "\n";
  MatrixManager mm{m.get_n_elements(), constants::EPS_0, constants::MU_0, m};
  mm.build_matrices();
  constexpr int iterations = 1000;
  constexpr double frequency_ghz = 15.0;
  Solver s{constants::MU_0, constants::EPS_0, m, mm,
           iterations,      frequency_ghz,    1};
  const double simulated_time = iterations * s.get_time_step();
  std::cout << "Simulated time: " << simulated_time
            << " s, free-space travel distance: "
            << constants::C * simulated_time
            << " m, source periods: " << simulated_time * frequency_ghz * 1.0e9
            << "\n";
  s.prepare();
  s.solve();
  s.postprocess();
  Visualizer v{s, m, "debug_cube_fine"};
  v.write_z_slice_gmsh("../out/debug_cube_fine_z_mid_slice.msh",
                       0.5 * (m.zmin + m.zmax), 10);
  // v.setup(); // Full 3D Gmsh views are much larger; enable only when needed.
  gmsh::finalize();
}
