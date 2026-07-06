#include "visualizer.h"
#include <array>
#include <cstdlib>
#include <iostream>
#include <unistd.h>

#include <gmsh.h> // Gmsh C++ API

#include "matrix_manager.h"
#include "mesh.h"
#include "solver.h"

void print_usage(const char *program) {
  std::cerr << "Usage: " << program << " -m mesh.msh [options]\n"
            << "\t -m <file>\t Mesh file\n"
            << "\t -o <file.msh>\t Output file\n"
            << "\t -n <int>\t Number of iterations\n"
            << "\t -f <double>\t Source frequency\n"
            << "\t -h <> \t Show help\n";
}

int main(int argc, char *argv[]) {
  std::string mesh_file;
  std::string output_file;
  int iterations = 100;
  double frequency_ghz = 15.0;

  int opt;

  while ((opt = getopt(argc, argv, "m:o:n:f:h")) != -1) {
    switch (opt) {
    case 'm':
      mesh_file = optarg;
      break;
    case 'o':
      output_file = optarg;
      break;
    case 'n':
      iterations = std::atoi(optarg);
      break;
    case 'f':
      frequency_ghz = std::atof(optarg);
      break;
    case 'h':
      print_usage(argv[0]);
      std::exit(0);
    case '?':
      print_usage(argv[0]);
      std::exit(1);
    }
  }

  gmsh::initialize();
  Mesh m{};
  m.build(mesh_file);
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
  Visualizer v{s, m, "Maxwells equations"};
  v.write_z_slice_gmsh(output_file, 0.5 * (m.zmin + m.zmax), 10);
  // v.setup(); // Full 3D Gmsh views are much larger; enable only when needed.
  gmsh::finalize();
}
