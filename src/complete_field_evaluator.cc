#include "complete_field_evalutor.h"
#include "matrix_manager.h"
#include "shape_functions.h"
#include "state_view.h"

EvaluatedFields CompleteFieldEvalutor::evaluate(StateView view) {

  Eigen::Vector3d center{1.0 / 4.0, 1.0 / 4.0, 1.0 / 4.0};

  std::array<Eigen::Vector3d, 6> shape_function_eval{};
  for (size_t i = 0; i < 6; i++) {
    shape_function_eval.at(i) = ShapeFunctions[i](center);
  }

  std::vector<Eigen::Vector3d> E_approx{};
  E_approx.resize(this->mesh_manager.get_n_elements());
  std::vector<Eigen::Vector3d> H_approx{};
  H_approx.resize(this->mesh_manager.get_n_elements());

  for (size_t t_index = 0; t_index < this->mesh_manager.get_n_elements();
       t_index++) {
    Eigen::Matrix<double, 6, 3> phys_eval;

    const auto &jac_T_decomp = this->matrix_manager.jacobian_T_decomp[t_index];
    for (size_t i = 0; i < 6; ++i) {
      // solve gives 3×1; assign to 1×3 row -> transpose
      phys_eval.row(i) =
          jac_T_decomp.solve(shape_function_eval.at(i)).transpose();
    }

    const auto &e6 = view.E_interpolation[t_index];
    const auto &h6 = view.H_interpolation[t_index];
    E_approx[t_index] = phys_eval.transpose() * e6; // 3×1
    H_approx[t_index] = phys_eval.transpose() * h6; // 3×1
  }

  return {E_approx, H_approx};
}
