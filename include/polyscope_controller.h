#pragma once
#include <chrono>
#include <polyscope/polyscope.h>
#include <polyscope/volume_mesh.h>

#include "field_evaluator.h"
#include "mesh.h"
#include "solver.h"

using Clock = std::chrono::steady_clock;

class PolyscopeController {
  Mesh &mesh;
  Solver &solver;
  FieldEvaluator &evaluator;

  bool simulate = false;
  unsigned long long completed_steps = 0;
  unsigned long long last_frame_steps = 0;

  int displayed_field = 0;      // 0 for E-field, 1 for H-field
  int component_to_display = 2; // Start with z component
  std::vector<double> displayed_field_values;

  void initialize_viewer();
  void draw_controls();
  void advance_simulation();
  void update_viewer();

public:
  PolyscopeController(Mesh &mesh, Solver &solver, FieldEvaluator &evaluator);

  void launch();
};
