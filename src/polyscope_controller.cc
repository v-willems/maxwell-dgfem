#include "polyscope_controller.h"
#include "imgui.h"
#include "polyscope/options.h"
#include "polyscope/polyscope.h"
#include "polyscope/volume_mesh.h"
#include <chrono>
#include <gmsh.h>

PolyscopeController::PolyscopeController(Mesh &mesh, Solver &solver,
                                         FieldEvaluator &evaluator)
    : mesh(mesh), solver(solver), evaluator(evaluator) {}

void PolyscopeController::launch() {
  polyscope::init();

  polyscope::options::openImGuiWindowForUserCallback = false;
  polyscope::options::buildDefaultGuiPanels = false;
  polyscope::options::maxFPS = 30;

  polyscope::state::userCallback = [this]() {
    draw_controls();
    advance_simulation();
  };

  initialize_viewer();
  update_viewer();
  polyscope::show();

  // Release after app is closed
  polyscope::state::userCallback = nullptr;
}

void PolyscopeController::initialize_viewer() {
  std::vector<std::array<double, 3>> vertices;
  std::vector<std::array<size_t, 4>> tetIndices;
  std::unordered_map<size_t, size_t> vertexIndexByTag;

  vertices.reserve(4 * mesh.get_n_elements());
  tetIndices.reserve(mesh.get_n_elements());

  for (size_t t = 0; t < mesh.get_n_elements(); ++t) {
    const auto &tet = mesh.get_tetrahedron(t);
    const auto &coords = tet.get_node_coords(); // 3x4: nodes are columns
    const auto &tags = tet.get_node_tags();

    std::array<size_t, 4> indices{};

    for (size_t localNode = 0; localNode < 4; ++localNode) {
      auto [it, inserted] =
          vertexIndexByTag.try_emplace(tags[localNode], vertices.size());

      if (inserted) {
        vertices.push_back({
            coords(0, localNode),
            coords(1, localNode),
            coords(2, localNode),
        });
      }

      indices[localNode] = it->second;
    }

    tetIndices.push_back(indices);
  }

  polyscope::registerTetMesh("mesh", vertices, tetIndices);

  update_viewer();
}

void PolyscopeController::draw_controls() {
  if (ImGui::Begin("Simulation")) {
    ImGui::Checkbox("Simulate", &simulate);
    ImGui::Text("Completed steps %llu", completed_steps);
    if (ImGui::Button("Reset")) {
      completed_steps = 0;
      solver.reset();
      update_viewer();
    }
    bool changed = ImGui::RadioButton("E field", &displayed_field, 0);
    ImGui::SameLine();
    changed |= ImGui::RadioButton("H field", &displayed_field, 1);
    changed |= ImGui::SliderInt("Component", &component_to_display, 0, 2);

    constexpr const char *axes[] = {"x", "y", "z"};
    ImGui::Text("Selected axis: %s", axes[component_to_display]);

    if (changed) {
      update_viewer();
    }

    ImGui::Text("Steps computed in last frame: %llu", last_frame_steps);
    ImGui::Text("FPS: %.1f", ImGui::GetIO().Framerate);
  }
  ImGui::End();
}

void PolyscopeController::advance_simulation() {
  if (!simulate)
    return;

  const auto frame_start = Clock::now();

  if (completed_steps == 0) {
    solver.first_step();
  }

  unsigned long long frame_steps = 0;

  const auto deadline = frame_start + std::chrono::milliseconds(25);
  while (Clock::now() < deadline) {
    solver.step();
    frame_steps++;
  }

  completed_steps += frame_steps;
  last_frame_steps = frame_steps;

  update_viewer();
}

void PolyscopeController::update_viewer() {
  const auto fields = evaluator.evaluate(solver.state());
  const auto field = displayed_field == 0 ? fields.E : fields.H;
  auto *displayed_mesh = polyscope::getVolumeMesh("mesh");

  std::string quantity = displayed_field == 0 ? "E" : "H";

  displayed_field_values.resize(field.size());
  for (int i = 0; i < displayed_field_values.size(); i++) {
    displayed_field_values[i] = field[i](component_to_display);
  }

  displayed_mesh->addCellScalarQuantity(quantity, displayed_field_values)
      ->setEnabled(true);
}
