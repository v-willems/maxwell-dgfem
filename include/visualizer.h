#pragma once
#include "mesh.h"
#include "solver.h"

class Visualizer {
private:
  Solver &solver;
  const Mesh &mesh;
  const std::string model_name;

public:
  Visualizer(Solver &solver, const Mesh &mesh, const std::string model_name);
  void setup();
  void write_z_slice_csv(const std::string &path, double z,
                         int epoch_stride = 1);
  void write_z_slice_gmsh(const std::string &path, double z,
                          int epoch_stride = 1);
};
