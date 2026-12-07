#include "gtest/gtest.h"

#include "matrix_manager.h"
#include "mesh.h"
#include "shape_functions.h"
#include "solver.h"

#include <Eigen/Dense>
#include <Eigen/SVD>
#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <gmsh.h>
#include <iostream>
#include <memory>
#include <numbers>
#include <stdexcept>

namespace {

constexpr double kTol = 1e-12;

double triangle_area(const Eigen::Matrix<double, 3, 3> &coords) {
  return 0.5 * (coords.col(1) - coords.col(0))
                   .cross(coords.col(2) - coords.col(0))
                   .norm();
}

// The caller controls the run length; Solver no longer stores all epochs.
void run_steps(Solver &solver, int iterations) {
  if (iterations <= 0) {
    return;
  }
  solver.first_step();
  for (int step = 1; step < iterations; ++step) {
    solver.step();
  }
}

double solve_max_field(const std::filesystem::path &mesh_path, int iterations) {
  Mesh mesh;
  mesh.build(mesh_path.string());

  MatrixManager manager(mesh.get_n_elements(), constants::EPS_0,
                        constants::MU_0, mesh);
  manager.build_matrices();

  Solver solver(constants::MU_0, constants::EPS_0, mesh, manager, 10.0, 1.0);
  solver.prepare();
  run_steps(solver, iterations);
  solver.postprocess();

  double max_field = 0.0;
  for (size_t t_index = 0; t_index < mesh.get_n_elements(); ++t_index) {
    for (size_t component = 0; component < 3; ++component) {
      max_field = std::max(
          max_field,
          std::abs(solver.get_E_approx_value(t_index, iterations - 1,
                                             component)));
      max_field = std::max(
          max_field,
          std::abs(solver.get_H_approx_value(t_index, iterations - 1,
                                             component)));
    }
  }
  return max_field;
}

double discrete_energy(const MatrixManager &manager,
                       const std::vector<Eigen::Vector<double, 6>> &E,
                       const std::vector<Eigen::Vector<double, 6>> &H) {
  double energy = 0.0;
  for (size_t t_index = 0; t_index < E.size(); ++t_index) {
    energy += E[t_index].dot(manager.T_eps.at(t_index) * E[t_index]);
    energy += H[t_index].dot(manager.T_mu.at(t_index) * H[t_index]);
  }
  return energy;
}

double solver_discrete_energy_at_epoch(const MatrixManager &manager,
                                       const Solver &solver, size_t n_elements,
                                       size_t epoch) {
  double energy = 0.0;
  for (size_t t_index = 0; t_index < n_elements; ++t_index) {
    const auto &E = solver.get_E_coefficients(t_index, epoch);
    const auto &H = solver.get_H_coefficients(t_index, epoch);
    energy += E.dot(manager.T_eps.at(t_index) * E);
    energy += H.dot(manager.T_mu.at(t_index) * H);
  }
  return energy;
}

std::array<double, 10> solver_energy_by_x_bin(const MatrixManager &manager,
                                              const Solver &solver,
                                              const Mesh &mesh,
                                              size_t epoch) {
  std::array<double, 10> energy_by_x_bin{};
  for (size_t t_index = 0; t_index < mesh.get_n_elements(); ++t_index) {
    const auto &coords = mesh.get_tetrahedron(t_index).get_node_coords();
    const double x_center =
        0.25 * (coords(0, 0) + coords(0, 1) + coords(0, 2) + coords(0, 3));
    int bin = static_cast<int>(
        10.0 * (x_center - mesh.xmin) / (mesh.xmax - mesh.xmin));
    bin = std::clamp(bin, 0, 9);

    const auto &E = solver.get_E_coefficients(t_index, epoch);
    const auto &H = solver.get_H_coefficients(t_index, epoch);
    energy_by_x_bin.at(static_cast<size_t>(bin)) +=
        E.dot(manager.T_eps.at(t_index) * E) +
        H.dot(manager.T_mu.at(t_index) * H);
  }
  return energy_by_x_bin;
}

double coefficient_energy_centroid_x(
    const MatrixManager &manager, const Mesh &mesh,
    const std::vector<Eigen::Vector<double, 6>> &E,
    const std::vector<Eigen::Vector<double, 6>> &H) {
  double weighted_x = 0.0;
  double total_energy = 0.0;
  for (size_t t_index = 0; t_index < mesh.get_n_elements(); ++t_index) {
    const auto &coords = mesh.get_tetrahedron(t_index).get_node_coords();
    const double x_center =
        0.25 * (coords(0, 0) + coords(0, 1) + coords(0, 2) + coords(0, 3));
    const double energy = E[t_index].dot(manager.T_eps.at(t_index) * E[t_index]) +
                          H[t_index].dot(manager.T_mu.at(t_index) * H[t_index]);
    weighted_x += x_center * energy;
    total_energy += energy;
  }
  return weighted_x / total_energy;
}

void project_te10_packet(const MatrixManager &manager, const Mesh &mesh,
                         std::vector<Eigen::Vector<double, 6>> &E,
                         std::vector<Eigen::Vector<double, 6>> &H,
                         double frequency_ghz, double center_x,
                         double sigma_x, double h_scale = 1.0) {
  const double omega = 2.0 * std::numbers::pi * frequency_ghz * 1.0e9;
  const double a = mesh.ymax - mesh.ymin;
  const double b = mesh.zmax - mesh.zmin;
  const double k = omega * std::sqrt(constants::MU_0 * constants::EPS_0);
  const double kc = std::numbers::pi / a;
  const double beta = std::sqrt(k * k - kc * kc);
  const double e0 = 1.0;

  E.assign(mesh.get_n_elements(), Eigen::Vector<double, 6>::Zero());
  H.assign(mesh.get_n_elements(), Eigen::Vector<double, 6>::Zero());

  for (size_t t_index = 0; t_index < mesh.get_n_elements(); ++t_index) {
    Eigen::Vector<double, 6> rhs_E = Eigen::Vector<double, 6>::Zero();
    Eigen::Vector<double, 6> rhs_H = Eigen::Vector<double, 6>::Zero();
    const auto &coords = mesh.get_tetrahedron(t_index).get_node_coords();

    for (int q = 0; q < manager.volumetric_integration_points.cols(); ++q) {
      const Eigen::Vector3d xi = manager.volumetric_integration_points.col(q);
      const Eigen::Vector3d x = coords.col(0) + manager.jacobian.at(t_index) * xi;
      const double envelope =
          std::exp(-0.5 * std::pow((x(0) - center_x) / sigma_x, 2.0));
      const double phase = -beta * x(0);
      const double transverse = std::sin(std::numbers::pi * x(1) / a);

      Eigen::Vector3d e_field = Eigen::Vector3d::Zero();
      e_field(2) = e0 * transverse * std::cos(phase) * envelope;

      Eigen::Vector3d h_field = Eigen::Vector3d::Zero();
      h_field(0) =
          -(std::numbers::pi / (omega * constants::MU_0 * a)) * e0 *
          std::cos(std::numbers::pi * x(1) / a) * std::sin(phase) * envelope *
          h_scale;
      h_field(1) = -(beta / (omega * constants::MU_0)) * e0 * transverse *
                   std::cos(phase) * envelope * h_scale;

      const double scaled_weight =
          manager.volumetric_integration_weights.at(static_cast<size_t>(q)) *
          manager.jacobian_det.at(t_index);
      for (size_t i = 0; i < 6; ++i) {
        const Eigen::Vector3d n_phys =
            manager.jacobian_T_decomp.at(t_index).solve(ShapeFunctions[i](xi));
        rhs_E(i) += constants::EPS_0 * n_phys.dot(e_field) * scaled_weight;
        rhs_H(i) += constants::MU_0 * n_phys.dot(h_field) * scaled_weight;
      }
    }

    E[t_index] = manager.T_eps_decomp.at(t_index).solve(rhs_E);
    H[t_index] = manager.T_mu_decomp.at(t_index).solve(rhs_H);
  }
}

void advance_source_free(const MatrixManager &manager, const Mesh &mesh,
                         std::vector<Eigen::Vector<double, 6>> &E,
                         std::vector<Eigen::Vector<double, 6>> &H,
                         double frequency_ghz, int steps,
                         double face_matrix_scale = 1.0,
                         double volume_matrix_scale = 1.0,
                         bool transpose_volume_matrix = false,
                         bool flip_external_flux_sign = true) {
  const double dt =
      (mesh.get_smallest_edge_len() / 50.0) / constants::C;
  const double omega = 2.0 * std::numbers::pi * frequency_ghz * 1.0e9;
  const double a = mesh.ymax - mesh.ymin;
  const double k = omega * std::sqrt(constants::MU_0 * constants::EPS_0);
  const double kc = std::numbers::pi / a;
  const double beta = std::sqrt(k * k - kc * kc);
  const double z_waveguide = omega * constants::MU_0 / beta;

  std::vector<Eigen::Vector<double, 6>> H_new = H;
  std::vector<Eigen::Vector<double, 6>> E_new = E;

  for (int step = 0; step < steps; ++step) {
    for (size_t t_index = 0; t_index < mesh.get_n_elements(); ++t_index) {
      Eigen::Vector<double, 6> flux_H = Eigen::Vector<double, 6>::Zero();
      const auto faces = mesh.get_tetrahedron(t_index).get_faces();
      const auto neighbors = mesh.get_tetrahedron(t_index).get_neighbors();

      for (size_t f = 0; f < faces.size(); ++f) {
        const auto A_ext = face_matrix_scale * manager.A_ext.at(t_index).at(f);
        const auto A_int = face_matrix_scale * manager.A_int.at(t_index).at(f);
        const auto &F = manager.F.at(t_index).at(f);

        if (neighbors[f] == -1) {
          const int group = mesh.face_physical_group.at(faces[f]);
          if (group == mesh.ABCI || group == mesh.ABCO) {
            flux_H += -0.5 * (A_int * E[t_index]) -
                      0.5 * z_waveguide * (F * H[t_index]);
          } else if (group == mesh.Dirichlet) {
            flux_H += -(A_int * E[t_index]);
          }
        } else {
          if (flip_external_flux_sign) {
            flux_H += 0.5 * (A_ext * E[static_cast<size_t>(neighbors[f])]) -
                      0.5 * (A_int * E[t_index]);
          } else {
            flux_H -=
                0.5 * ((A_ext * E[static_cast<size_t>(neighbors[f])]) +
                       (A_int * E[t_index]));
          }
        }
      }

      const auto volume =
          transpose_volume_matrix ? manager.S.at(t_index).transpose()
                                  : manager.S.at(t_index);
      const auto rhs = volume_matrix_scale * volume * E[t_index] + flux_H;
      H_new[t_index] =
          H[t_index] - dt * manager.T_mu_decomp.at(t_index).solve(rhs);
    }

    for (size_t t_index = 0; t_index < mesh.get_n_elements(); ++t_index) {
      Eigen::Vector<double, 6> flux_E = Eigen::Vector<double, 6>::Zero();
      const auto faces = mesh.get_tetrahedron(t_index).get_faces();
      const auto neighbors = mesh.get_tetrahedron(t_index).get_neighbors();

      for (size_t f = 0; f < faces.size(); ++f) {
        const auto A_ext = face_matrix_scale * manager.A_ext.at(t_index).at(f);
        const auto A_int = face_matrix_scale * manager.A_int.at(t_index).at(f);
        const auto &F = manager.F.at(t_index).at(f);

        if (neighbors[f] == -1) {
          const int group = mesh.face_physical_group.at(faces[f]);
          if (group == mesh.ABCI || group == mesh.ABCO) {
            flux_E += -0.5 * (A_int * H_new[t_index]) +
                      0.5 * (1.0 / z_waveguide) * (F * E[t_index]);
          }
        } else {
          if (flip_external_flux_sign) {
            flux_E +=
                0.5 * (A_ext * H_new[static_cast<size_t>(neighbors[f])]) -
                0.5 * (A_int * H_new[t_index]);
          } else {
            flux_E -=
                0.5 * ((A_ext * H_new[static_cast<size_t>(neighbors[f])]) +
                       (A_int * H_new[t_index]));
          }
        }
      }

      const auto volume =
          transpose_volume_matrix ? manager.S.at(t_index).transpose()
                                  : manager.S.at(t_index);
      const auto rhs = volume_matrix_scale * volume * H_new[t_index] + flux_E;
      E_new[t_index] =
          E[t_index] + dt * manager.T_eps_decomp.at(t_index).solve(rhs);
    }

    E.swap(E_new);
    H.swap(H_new);
  }
}

enum class FluxMode { VolumeOnly, InteriorOnly, BoundaryOnly, Full };

double one_step_energy_growth(const Mesh &mesh, const MatrixManager &manager,
                              const std::vector<Eigen::Vector<double, 6>> &E0,
                              const std::vector<Eigen::Vector<double, 6>> &H0,
                              double dt, FluxMode mode) {
  std::vector<Eigen::Vector<double, 6>> E1(mesh.get_n_elements());
  std::vector<Eigen::Vector<double, 6>> H1(mesh.get_n_elements());

  for (size_t t_index = 0; t_index < mesh.get_n_elements(); ++t_index) {
    E1[t_index] = E0[t_index];
    H1[t_index] = H0[t_index];
  }

  const bool use_volume =
      mode == FluxMode::VolumeOnly || mode == FluxMode::Full;
  const bool use_interior =
      mode == FluxMode::InteriorOnly || mode == FluxMode::Full;
  const bool use_boundary =
      mode == FluxMode::BoundaryOnly || mode == FluxMode::Full;

  for (size_t t_index = 0; t_index < mesh.get_n_elements(); ++t_index) {
    Eigen::Vector<double, 6> flux_H = Eigen::Vector<double, 6>::Zero();
    const auto faces = mesh.get_tetrahedron(t_index).get_faces();
    const auto neighbors = mesh.get_tetrahedron(t_index).get_neighbors();

    for (size_t f = 0; f < faces.size(); ++f) {
      const auto &A_ext = manager.A_ext.at(t_index).at(f);
      const auto &A_int = manager.A_int.at(t_index).at(f);

      if (neighbors[f] == -1) {
        if (use_boundary) {
          flux_H += -(A_int * E0[t_index]);
        }
      } else if (use_interior) {
        flux_H += 0.5 * (A_ext * E0[static_cast<size_t>(neighbors[f])]) -
                  0.5 * (A_int * E0[t_index]);
      }
    }

    Eigen::Vector<double, 6> rhs = flux_H;
    if (use_volume) {
      rhs += manager.S.at(t_index) * E0[t_index];
    }
    H1[t_index] = H0[t_index] - dt * manager.T_mu_decomp.at(t_index).solve(rhs);
  }

  for (size_t t_index = 0; t_index < mesh.get_n_elements(); ++t_index) {
    Eigen::Vector<double, 6> flux_E = Eigen::Vector<double, 6>::Zero();
    const auto faces = mesh.get_tetrahedron(t_index).get_faces();
    const auto neighbors = mesh.get_tetrahedron(t_index).get_neighbors();

    for (size_t f = 0; f < faces.size(); ++f) {
      const auto &A_ext = manager.A_ext.at(t_index).at(f);
      const auto &A_int = manager.A_int.at(t_index).at(f);

      if (neighbors[f] == -1) {
        if (use_boundary) {
          flux_E += Eigen::Vector<double, 6>::Zero();
        }
      } else if (use_interior) {
        flux_E += 0.5 * (A_ext * H1[static_cast<size_t>(neighbors[f])]) -
                  0.5 * (A_int * H1[t_index]);
      }
    }

    Eigen::Vector<double, 6> rhs = flux_E;
    if (use_volume) {
      rhs += manager.S.at(t_index) * H1[t_index];
    }
    E1[t_index] = E0[t_index] + dt * manager.T_eps_decomp.at(t_index).solve(rhs);
  }

  const double energy0 = discrete_energy(manager, E0, H0);
  const double energy1 = discrete_energy(manager, E1, H1);
  return (energy1 - energy0) / energy0;
}

double bilinear_volume_residual(
    const Mesh &mesh, const MatrixManager &manager,
    const std::vector<Eigen::Vector<double, 6>> &E,
    const std::vector<Eigen::Vector<double, 6>> &H) {
  double residual = 0.0;
  for (size_t t_index = 0; t_index < mesh.get_n_elements(); ++t_index) {
    residual += E[t_index].dot(manager.S.at(t_index) * H[t_index]);
    residual -= H[t_index].dot(manager.S.at(t_index) * E[t_index]);
  }
  return residual;
}

double bilinear_volume_trace_residual(
    const Mesh &mesh, const MatrixManager &manager,
    const std::vector<Eigen::Vector<double, 6>> &E,
    const std::vector<Eigen::Vector<double, 6>> &H, bool boundary_faces) {
  double residual = 0.0;
  for (size_t t_index = 0; t_index < mesh.get_n_elements(); ++t_index) {
    const auto neighbors = mesh.get_tetrahedron(t_index).get_neighbors();
    for (size_t f = 0; f < neighbors.size(); ++f) {
      const bool is_boundary = neighbors[f] == -1;
      if (is_boundary != boundary_faces) {
        continue;
      }
      residual +=
          E[t_index].dot(manager.A_int.at(t_index).at(f) * H[t_index]);
    }
  }
  return residual;
}

double bilinear_interior_face_residual(
    const Mesh &mesh, const MatrixManager &manager,
    const std::vector<Eigen::Vector<double, 6>> &E,
    const std::vector<Eigen::Vector<double, 6>> &H) {
  double residual = 0.0;
  for (size_t t_index = 0; t_index < mesh.get_n_elements(); ++t_index) {
    const auto faces = mesh.get_tetrahedron(t_index).get_faces();
    const auto neighbors = mesh.get_tetrahedron(t_index).get_neighbors();
    for (size_t f = 0; f < faces.size(); ++f) {
      if (neighbors[f] == -1) {
        continue;
      }
      const size_t n_index = static_cast<size_t>(neighbors[f]);
      const auto &A_ext = manager.A_ext.at(t_index).at(f);
      const auto &A_int = manager.A_int.at(t_index).at(f);

      const Eigen::Vector<double, 6> flux_H =
          0.5 * (A_ext * E[n_index]) - 0.5 * (A_int * E[t_index]);
      const Eigen::Vector<double, 6> flux_E =
          0.5 * (A_ext * H[n_index]) - 0.5 * (A_int * H[t_index]);

      residual += E[t_index].dot(flux_E);
      residual -= H[t_index].dot(flux_H);
    }
  }
  return residual;
}

double bilinear_interior_face_residual_with_coefficients(
    const Mesh &mesh, const MatrixManager &manager,
    const std::vector<Eigen::Vector<double, 6>> &E,
    const std::vector<Eigen::Vector<double, 6>> &H, double e_cross,
    double e_self, double h_cross, double h_self) {
  double residual = 0.0;
  for (size_t t_index = 0; t_index < mesh.get_n_elements(); ++t_index) {
    const auto faces = mesh.get_tetrahedron(t_index).get_faces();
    const auto neighbors = mesh.get_tetrahedron(t_index).get_neighbors();
    for (size_t f = 0; f < faces.size(); ++f) {
      if (neighbors[f] == -1) {
        continue;
      }
      const size_t n_index = static_cast<size_t>(neighbors[f]);
      const auto &A_ext = manager.A_ext.at(t_index).at(f);
      const auto &A_int = manager.A_int.at(t_index).at(f);

      const Eigen::Vector<double, 6> flux_E =
          e_cross * (A_ext * H[n_index]) + e_self * (A_int * H[t_index]);
      const Eigen::Vector<double, 6> flux_H =
          h_cross * (A_ext * E[n_index]) + h_self * (A_int * E[t_index]);

      residual += E[t_index].dot(flux_E);
      residual -= H[t_index].dot(flux_H);
    }
  }
  return residual;
}

double bilinear_boundary_residual(
    const Mesh &mesh, const MatrixManager &manager,
    const std::vector<Eigen::Vector<double, 6>> &E,
    const std::vector<Eigen::Vector<double, 6>> &H) {
  double residual = 0.0;
  for (size_t t_index = 0; t_index < mesh.get_n_elements(); ++t_index) {
    const auto faces = mesh.get_tetrahedron(t_index).get_faces();
    const auto neighbors = mesh.get_tetrahedron(t_index).get_neighbors();
    for (size_t f = 0; f < faces.size(); ++f) {
      if (neighbors[f] != -1) {
        continue;
      }
      const auto &A_int = manager.A_int.at(t_index).at(f);
      const Eigen::Vector<double, 6> flux_H = -(A_int * E[t_index]);
      const Eigen::Vector<double, 6> flux_E = Eigen::Vector<double, 6>::Zero();

      residual += E[t_index].dot(flux_E);
      residual -= H[t_index].dot(flux_H);
    }
  }
  return residual;
}

double local_integration_by_parts_residual(
    const Mesh &mesh, const MatrixManager &manager,
    const std::vector<Eigen::Vector<double, 6>> &E,
    const std::vector<Eigen::Vector<double, 6>> &H) {
  double residual = 0.0;
  for (size_t t_index = 0; t_index < mesh.get_n_elements(); ++t_index) {
    double trace = 0.0;
    for (size_t f = 0; f < 4; ++f) {
      trace +=
          E[t_index].dot(manager.A_int.at(t_index).at(f) * H[t_index]);
    }

    residual += E[t_index].dot(manager.S.at(t_index) * H[t_index]);
    residual -= H[t_index].dot(manager.S.at(t_index) * E[t_index]);
    residual -= trace;
  }
  return residual;
}

size_t find_face_by_tag(const Mesh &mesh, size_t element, size_t face_tag) {
  const auto neighbor_faces = mesh.get_tetrahedron(element).get_faces();
  for (size_t f = 0; f < neighbor_faces.size(); ++f) {
    if (neighbor_faces[f] == face_tag) {
      return f;
    }
  }
  throw std::runtime_error("Neighbor does not contain shared face tag");
}

double max_shared_face_external_matrix_relation_error(
    const Mesh &mesh, const MatrixManager &manager, bool transpose_is_negative) {
  double max_error = 0.0;
  double max_scale = 0.0;
  for (size_t t_index = 0; t_index < mesh.get_n_elements(); ++t_index) {
    const auto faces = mesh.get_tetrahedron(t_index).get_faces();
    const auto neighbors = mesh.get_tetrahedron(t_index).get_neighbors();
    for (size_t f = 0; f < faces.size(); ++f) {
      if (neighbors[f] == -1 ||
          t_index > static_cast<size_t>(neighbors[f])) {
        continue;
      }
      const size_t n_index = static_cast<size_t>(neighbors[f]);
      const size_t nf = find_face_by_tag(mesh, n_index, faces[f]);
      const auto &left = manager.A_ext.at(t_index).at(f);
      const auto right = manager.A_ext.at(n_index).at(nf).transpose();
      Eigen::Matrix<double, 6, 6> diff =
          transpose_is_negative ? (left + right).eval()
                                : (left - right).eval();
      max_error = std::max(max_error, diff.norm());
      max_scale = std::max(max_scale, std::max(left.norm(), right.norm()));
    }
  }
  return max_scale > 0.0 ? max_error / max_scale : 0.0;
}

struct BoundaryDampingSplit {
  double e_term{0.0};
  double h_term{0.0};
};

BoundaryDampingSplit homogeneous_abco_damping_split(
    const Mesh &mesh, const MatrixManager &manager, double z,
    const std::vector<Eigen::Vector<double, 6>> &E,
    const std::vector<Eigen::Vector<double, 6>> &H, bool current_solver_sign) {
  BoundaryDampingSplit split{};
  for (size_t t_index = 0; t_index < mesh.get_n_elements(); ++t_index) {
    const auto faces = mesh.get_tetrahedron(t_index).get_faces();
    const auto neighbors = mesh.get_tetrahedron(t_index).get_neighbors();

    for (size_t f = 0; f < faces.size(); ++f) {
      if (neighbors[f] != -1 ||
          mesh.face_physical_group.at(faces[f]) != mesh.ABCO) {
        continue;
      }

      const auto &F = manager.F.at(t_index).at(f);
      const double e_sign = current_solver_sign ? -1.0 : 1.0;
      split.e_term += 0.5 * e_sign * (1.0 / z) * E[t_index].dot(F * E[t_index]);
      split.h_term += 0.5 * z * H[t_index].dot(F * H[t_index]);
    }
  }
  return split;
}

} // namespace

class SolverFixture : public ::testing::Test {
protected:
  std::unique_ptr<Mesh> mesh;
  std::unique_ptr<MatrixManager> manager;
  std::unique_ptr<Solver> solver;

  void SetUp() override {
    gmsh::initialize();
    gmsh::option::setNumber("General.Terminal", 0);

    mesh = std::make_unique<Mesh>();
    const std::filesystem::path p =
        std::filesystem::path("..") / "tests" / "data" / "test_box.msh";
    mesh->build(p.string());

    manager =
        std::make_unique<MatrixManager>(mesh->get_n_elements(), 1.0, 1.0, *mesh);
    manager->build_matrices();

    solver = std::make_unique<Solver>(1.0, 1.0, *mesh, *manager, 10.0, 1.0);
    solver->prepare();
  }

  void TearDown() override {
    solver.reset();
    manager.reset();
    mesh.reset();
    gmsh::finalize();
  }
};

TEST_F(SolverFixture, PreparedSurfaceQuadratureWeightsUseTriangleArea) {
  for (size_t t_index = 0; t_index < mesh->get_n_elements(); ++t_index) {
    const auto faces = mesh->get_tetrahedron(t_index).get_faces();

    for (size_t face_index = 0; face_index < faces.size(); ++face_index) {
      const auto &coords = mesh->face_coordinates.at(faces[face_index]);
      const double expected_weight = triangle_area(coords) / 3.0;

      for (size_t q = 0; q < 3; ++q) {
        EXPECT_NEAR(solver->get_scaled_weight(t_index, face_index, q),
                    expected_weight, kTol)
            << "Unexpected surface quadrature weight for tet " << t_index
            << ", face " << face_index << ", quadrature point " << q;
      }
    }
  }
}

TEST(SolverUnits, VacuumMaterialUsesLightSpeedTimeStep) {
  gmsh::initialize();
  gmsh::option::setNumber("General.Terminal", 0);

  Mesh mesh;
  const std::filesystem::path p =
      std::filesystem::path("..") / "tests" / "data" / "test_box.msh";
  mesh.build(p.string());

  MatrixManager manager(mesh.get_n_elements(), constants::EPS_0,
                        constants::MU_0, mesh);
  manager.build_matrices();

  Solver solver(constants::MU_0, constants::EPS_0, mesh, manager, 10.0, 1.0);

  const double expected_dt =
      mesh.get_smallest_edge_len() / (50.0 * constants::C);
  EXPECT_NEAR(solver.get_time_step(), expected_dt, expected_dt * 1e-12);

  gmsh::finalize();
}

TEST(SolverUnits, UnitMaterialCreatesUnresolvedGigahertzTimeScale) {
  gmsh::initialize();
  gmsh::option::setNumber("General.Terminal", 0);

  Mesh mesh;
  const std::filesystem::path p =
      std::filesystem::path("..") / "tests" / "data" / "test_box.msh";
  mesh.build(p.string());

  MatrixManager manager(mesh.get_n_elements(), 1.0, 1.0, mesh);
  manager.build_matrices();

  Solver solver(1.0, 1.0, mesh, manager, 10.0, 1.0);

  const double source_period = 1.0 / (10.0 * 1.0e9);
  EXPECT_GT(solver.get_time_step(), 1.0e6 * source_period);

  gmsh::finalize();
}

TEST(SolverValidation, BelowCutoffExcitationThrows) {
  gmsh::initialize();
  gmsh::option::setNumber("General.Terminal", 0);

  Mesh mesh;
  const std::filesystem::path p =
      std::filesystem::path("..") / "tests" / "data" / "38_3D_correct.msh";
  mesh.build(p.string());

  MatrixManager manager(mesh.get_n_elements(), constants::EPS_0,
                        constants::MU_0, mesh);
  manager.build_matrices();

  EXPECT_THROW(
      Solver(constants::MU_0, constants::EPS_0, mesh, manager, 1.0, 1.0),
      std::invalid_argument);

  gmsh::finalize();
}

TEST(SolverDiagnostics, SourceFreeClosedCavityOneStepEnergyGrowth) {
  gmsh::initialize();
  gmsh::option::setNumber("General.Terminal", 0);

  Mesh mesh;
  const std::filesystem::path p =
      std::filesystem::path("..") / "geometry" / "debug_cube_fine.msh";
  mesh.build(p.string());

  MatrixManager manager(mesh.get_n_elements(), constants::EPS_0,
                        constants::MU_0, mesh);
  manager.build_matrices();

  // This test advances its own source-free operator, independently of Solver.
  // Use the same vacuum step as advance_source_free().
  const double dt = mesh.get_smallest_edge_len() / (50.0 * constants::C);

  std::vector<Eigen::Vector<double, 6>> E0(mesh.get_n_elements());
  std::vector<Eigen::Vector<double, 6>> H0(mesh.get_n_elements());

  for (size_t t_index = 0; t_index < mesh.get_n_elements(); ++t_index) {
    E0[t_index] = Eigen::Vector<double, 6>::Zero();
    H0[t_index] = Eigen::Vector<double, 6>::Zero();

    for (int i = 0; i < 6; ++i) {
      E0[t_index](i) = 1.0e-3 * std::sin(0.37 * (t_index + 1) * (i + 1));
      H0[t_index](i) = 1.0e-3 * std::cos(0.23 * (t_index + 1) * (i + 1));
    }
  }

  const double energy0 = discrete_energy(manager, E0, H0);
  ASSERT_GT(energy0, 0.0);

  const double volume_growth =
      one_step_energy_growth(mesh, manager, E0, H0, dt, FluxMode::VolumeOnly);
  const double interior_growth =
      one_step_energy_growth(mesh, manager, E0, H0, dt, FluxMode::InteriorOnly);
  const double boundary_growth =
      one_step_energy_growth(mesh, manager, E0, H0, dt, FluxMode::BoundaryOnly);
  const double growth =
      one_step_energy_growth(mesh, manager, E0, H0, dt, FluxMode::Full);

  EXPECT_TRUE(std::isfinite(growth));
  EXPECT_LE(growth, 5.0e-3)
      << "Source-free closed-cavity one-step energy growth: " << growth
      << "\nvolume-only growth: " << volume_growth
      << "\ninterior-face-only growth: " << interior_growth
      << "\nboundary-only growth: " << boundary_growth;

  gmsh::finalize();
}

TEST(SolverDiagnostics, SpatialOperatorSkewAdjointResidual) {
  gmsh::initialize();
  gmsh::option::setNumber("General.Terminal", 0);

  Mesh mesh;
  const std::filesystem::path p =
      std::filesystem::path("..") / "geometry" / "debug_cube_fine.msh";
  mesh.build(p.string());

  MatrixManager manager(mesh.get_n_elements(), constants::EPS_0,
                        constants::MU_0, mesh);
  manager.build_matrices();

  std::vector<Eigen::Vector<double, 6>> E(mesh.get_n_elements());
  std::vector<Eigen::Vector<double, 6>> H(mesh.get_n_elements());

  for (size_t t_index = 0; t_index < mesh.get_n_elements(); ++t_index) {
    E[t_index] = Eigen::Vector<double, 6>::Zero();
    H[t_index] = Eigen::Vector<double, 6>::Zero();
    for (int i = 0; i < 6; ++i) {
      E[t_index](i) = std::sin(0.19 * (t_index + 1) * (i + 1));
      H[t_index](i) = std::cos(0.31 * (t_index + 1) * (i + 1));
    }
  }

  const double volume = bilinear_volume_residual(mesh, manager, E, H);
  const double volume_interior =
      bilinear_volume_trace_residual(mesh, manager, E, H, false);
  const double volume_boundary =
      bilinear_volume_trace_residual(mesh, manager, E, H, true);
  const double interior = bilinear_interior_face_residual(mesh, manager, E, H);
  const double boundary = bilinear_boundary_residual(mesh, manager, E, H);
  const double total = volume + interior + boundary;

  double scale = 0.0;
  for (size_t t_index = 0; t_index < mesh.get_n_elements(); ++t_index) {
    scale += E[t_index].norm() * H[t_index].norm();
  }
  ASSERT_GT(scale, 0.0);

  const double volume_norm = volume / scale;
  const double interior_norm = interior / scale;
  const double boundary_norm = boundary / scale;
  const double total_norm = total / scale;

  EXPECT_NEAR(total_norm, 0.0, 1.0e-10)
      << "Spatial operator skew-adjoint residual"
      << "\nvolume/scale: " << volume_norm
      << "\nvolume interior trace/scale: " << volume_interior / scale
      << "\nvolume boundary trace/scale: " << volume_boundary / scale
      << "\ninterior/scale: " << interior_norm
      << "\ninterior original +/+ /scale: "
      << bilinear_interior_face_residual_with_coefficients(
             mesh, manager, E, H, -0.5, -0.5, 0.5, 0.5) /
             scale
      << "\ninterior old +/- /scale: "
      << bilinear_interior_face_residual_with_coefficients(
             mesh, manager, E, H, -0.5, -0.5, 0.5, -0.5) /
             scale
      << "\ninterior current -/- /scale: "
      << bilinear_interior_face_residual_with_coefficients(
             mesh, manager, E, H, -0.5, -0.5, -0.5, -0.5) /
             scale
      << "\ninterior alt -/+ /scale: "
      << bilinear_interior_face_residual_with_coefficients(
             mesh, manager, E, H, -0.5, 0.5, 0.5, -0.5) /
             scale
      << "\nboundary/scale: " << boundary_norm
      << "\ntotal/scale: " << total_norm;

  gmsh::finalize();
}

TEST(SolverDiagnostics, LocalIntegrationByPartsResidual) {
  gmsh::initialize();
  gmsh::option::setNumber("General.Terminal", 0);

  Mesh mesh;
  const std::filesystem::path p =
      std::filesystem::path("..") / "geometry" / "debug_cube_fine.msh";
  mesh.build(p.string());

  MatrixManager manager(mesh.get_n_elements(), constants::EPS_0,
                        constants::MU_0, mesh);
  manager.build_matrices();

  std::vector<Eigen::Vector<double, 6>> E(mesh.get_n_elements());
  std::vector<Eigen::Vector<double, 6>> H(mesh.get_n_elements());

  for (size_t t_index = 0; t_index < mesh.get_n_elements(); ++t_index) {
    E[t_index] = Eigen::Vector<double, 6>::Zero();
    H[t_index] = Eigen::Vector<double, 6>::Zero();
    for (int i = 0; i < 6; ++i) {
      E[t_index](i) = std::sin(0.19 * (t_index + 1) * (i + 1));
      H[t_index](i) = std::cos(0.31 * (t_index + 1) * (i + 1));
    }
  }

  double scale = 0.0;
  for (size_t t_index = 0; t_index < mesh.get_n_elements(); ++t_index) {
    scale += E[t_index].norm() * H[t_index].norm();
  }
  ASSERT_GT(scale, 0.0);

  const double residual =
      local_integration_by_parts_residual(mesh, manager, E, H) / scale;
  EXPECT_NEAR(residual, 0.0, 1.0e-10)
      << "Local integration-by-parts residual/scale: " << residual;

  gmsh::finalize();
}

TEST(SolverDiagnostics, SharedFaceExternalMatrixOrientation) {
  gmsh::initialize();
  gmsh::option::setNumber("General.Terminal", 0);

  Mesh mesh;
  const std::filesystem::path p =
      std::filesystem::path("..") / "geometry" / "debug_cube_fine.msh";
  mesh.build(p.string());

  MatrixManager manager(mesh.get_n_elements(), constants::EPS_0,
                        constants::MU_0, mesh);
  manager.build_matrices();

  const double positive_transpose_error =
      max_shared_face_external_matrix_relation_error(mesh, manager, false);
  const double negative_transpose_error =
      max_shared_face_external_matrix_relation_error(mesh, manager, true);

  EXPECT_NEAR(positive_transpose_error, 0.0, 1.0e-12)
      << "A_ext(left) - transpose(A_ext(right)) relative max error: "
      << positive_transpose_error
      << "\nA_ext(left) + transpose(A_ext(right)) relative max error: "
      << negative_transpose_error;

  gmsh::finalize();
}

TEST(SolverDiagnostics, OutputBoundaryHomogeneousTermsAreDissipative) {
  gmsh::initialize();
  gmsh::option::setNumber("General.Terminal", 0);

  Mesh mesh;
  const std::filesystem::path p =
      std::filesystem::path("..") / "geometry" / "debug_cube_fine.msh";
  mesh.build(p.string());

  MatrixManager manager(mesh.get_n_elements(), constants::EPS_0,
                        constants::MU_0, mesh);
  manager.build_matrices();

  const double omega = 2.0 * std::numbers::pi * 50.0e9;
  const double a = mesh.ymax - mesh.ymin;
  const double b = mesh.zmax - mesh.zmin;
  const double k = omega * std::sqrt(constants::MU_0 * constants::EPS_0);
  const double kc = std::sqrt((std::numbers::pi / a) * (std::numbers::pi / a));
  const double beta = std::sqrt(k * k - kc * kc);
  const double z_waveguide = omega * constants::MU_0 / beta;

  std::vector<Eigen::Vector<double, 6>> E(mesh.get_n_elements());
  std::vector<Eigen::Vector<double, 6>> H(mesh.get_n_elements());
  for (size_t t_index = 0; t_index < mesh.get_n_elements(); ++t_index) {
    E[t_index] = Eigen::Vector<double, 6>::Zero();
    H[t_index] = Eigen::Vector<double, 6>::Zero();
    for (int i = 0; i < 6; ++i) {
      E[t_index](i) = std::sin(0.17 * (t_index + 1) * (i + 1));
      H[t_index](i) = std::cos(0.29 * (t_index + 1) * (i + 1));
    }
  }

  const BoundaryDampingSplit old =
      homogeneous_abco_damping_split(mesh, manager, z_waveguide, E, H, true);
  const BoundaryDampingSplit current =
      homogeneous_abco_damping_split(mesh, manager, z_waveguide, E, H, false);

  EXPECT_GT(old.e_term, 0.0);
  EXPECT_LE(current.e_term, 0.0)
      << "ABCO E term should dissipate energy. old E term: " << old.e_term
      << ", current E term: " << current.e_term;
  EXPECT_LE(current.h_term, 0.0);

  gmsh::finalize();
}

TEST(SolverDiagnostics, DrivenWaveguideEnergyTrace) {
  gmsh::initialize();
  gmsh::option::setNumber("General.Terminal", 0);

  Mesh mesh;
  const std::filesystem::path p =
      std::filesystem::path("..") / "geometry" / "debug_cube_fine.msh";
  mesh.build(p.string());

  MatrixManager manager(mesh.get_n_elements(), constants::EPS_0,
                        constants::MU_0, mesh);
  manager.build_matrices();

  constexpr int kIterations = 1500;
  Solver solver(constants::MU_0, constants::EPS_0, mesh, manager, 50.0, 1.0);
  solver.prepare();
  run_steps(solver, kIterations);
  solver.print_energy_diagnostics(50);

  double max_energy = 0.0;
  double last_energy = 0.0;
  std::cout << "\nDriven waveguide discrete energy trace:\n";
  for (int epoch = 0; epoch < kIterations; epoch += 50) {
    const double energy =
        solver_discrete_energy_at_epoch(manager, solver, mesh.get_n_elements(),
                                        static_cast<size_t>(epoch));
    max_energy = std::max(max_energy, energy);
    last_energy = energy;
    std::cout << "  epoch " << epoch << ": " << energy << "\n";
  }

  constexpr int kLastEpoch = kIterations - 1;
  const auto energy_by_x_bin =
      solver_energy_by_x_bin(manager, solver, mesh, kLastEpoch);

  std::cout << "Final epoch energy by x-bin:\n";
  for (size_t bin = 0; bin < energy_by_x_bin.size(); ++bin) {
    std::cout << "  bin " << bin << ": " << energy_by_x_bin[bin] << "\n";
  }

  EXPECT_TRUE(std::isfinite(last_energy));
  EXPECT_TRUE(std::isfinite(max_energy));
  EXPECT_GT(max_energy, 0.0);

  gmsh::finalize();
}

TEST(SolverDiagnostics, InputPortImpedanceAbsorbsDrivenEnergy) {
  gmsh::initialize();
  gmsh::option::setNumber("General.Terminal", 0);

  Mesh mesh;
  const std::filesystem::path p =
      std::filesystem::path("..") / "geometry" / "debug_cube_fine.msh";
  mesh.build(p.string());

  MatrixManager manager(mesh.get_n_elements(), constants::EPS_0,
                        constants::MU_0, mesh);
  manager.build_matrices();

  constexpr int kIterations = 1500;
  constexpr size_t kLastEpoch = kIterations - 1;

  Solver matched_solver(constants::MU_0, constants::EPS_0, mesh, manager,
                        50.0, 1.0);
  matched_solver.prepare();
  run_steps(matched_solver, kIterations);

  Solver no_input_absorption_solver(constants::MU_0, constants::EPS_0, mesh,
                                    manager, 50.0, 1.0);
  no_input_absorption_solver.set_port_impedance_scales(0.0, 1.0);
  no_input_absorption_solver.prepare();
  run_steps(no_input_absorption_solver, kIterations);

  const auto matched_diagnostic = matched_solver.energy_diagnostic(kLastEpoch);
  const auto no_input_absorption_diagnostic =
      no_input_absorption_solver.energy_diagnostic(kLastEpoch);
  const auto matched_bins =
      solver_energy_by_x_bin(manager, matched_solver, mesh, kLastEpoch);
  const auto no_input_absorption_bins = solver_energy_by_x_bin(
      manager, no_input_absorption_solver, mesh, kLastEpoch);

  const auto sum_bins_from = [](const std::array<double, 10> &bins,
                               size_t first_bin) {
    double sum = 0.0;
    for (size_t i = first_bin; i < bins.size(); ++i) {
      sum += bins[i];
    }
    return sum;
  };

  const double matched_total = sum_bins_from(matched_bins, 0);
  const double no_input_absorption_total =
      sum_bins_from(no_input_absorption_bins, 0);
  const double matched_propagated = sum_bins_from(matched_bins, 2);
  const double no_input_absorption_propagated =
      sum_bins_from(no_input_absorption_bins, 2);

  std::cout << "\nInput-port impedance absorption diagnostic:\n"
            << "  matched total energy: " << matched_total << "\n"
            << "  no-ABCI-absorption total energy: "
            << no_input_absorption_total << "\n"
            << "  matched energy in x-bins >= 2: " << matched_propagated
            << "\n"
            << "  no-ABCI-absorption energy in x-bins >= 2: "
            << no_input_absorption_propagated << "\n"
            << "  matched ABCI impedance rate: "
            << matched_diagnostic.abci_impedance_rate << "\n"
            << "  no-ABCI-absorption ABCI impedance rate: "
            << no_input_absorption_diagnostic.abci_impedance_rate << "\n";
  std::cout << "  matched bins:";
  for (double energy : matched_bins) {
    std::cout << " " << energy;
  }
  std::cout << "\n  no-ABCI-absorption bins:";
  for (double energy : no_input_absorption_bins) {
    std::cout << " " << energy;
  }
  std::cout << "\n";

  EXPECT_LT(matched_diagnostic.abci_impedance_rate, 0.0);
  EXPECT_NEAR(no_input_absorption_diagnostic.abci_impedance_rate, 0.0, 1.0e-12);
  EXPECT_GT(no_input_absorption_total, matched_total);
  EXPECT_GT(no_input_absorption_propagated, matched_propagated);

  gmsh::finalize();
}

TEST(SolverDiagnostics, DrivenWaveguideMainRunEnergyDistribution) {
  gmsh::initialize();
  gmsh::option::setNumber("General.Terminal", 0);

  Mesh mesh;
  const std::filesystem::path p =
      std::filesystem::path("..") / "geometry" / "debug_cube_fine.msh";
  mesh.build(p.string());

  MatrixManager manager(mesh.get_n_elements(), constants::EPS_0,
                        constants::MU_0, mesh);
  manager.build_matrices();

  constexpr int kIterations = 5000;
  constexpr size_t kLastEpoch = kIterations - 1;
  Solver solver(constants::MU_0, constants::EPS_0, mesh, manager, 30.0, 1.0);
  solver.prepare();
  run_steps(solver, kIterations);

  const auto diagnostic = solver.energy_diagnostic(kLastEpoch);
  const auto bins = solver_energy_by_x_bin(manager, solver, mesh, kLastEpoch);
  double total = 0.0;
  for (double energy : bins) {
    total += energy;
  }

  std::cout << "\nMain-run energy distribution diagnostic:\n"
            << "  total energy: " << total << "\n"
            << "  dE/dt: " << diagnostic.energy_rate << "\n"
            << "  source work rate: " << diagnostic.source_work_rate << "\n"
            << "  ABCI impedance rate: " << diagnostic.abci_impedance_rate
            << "\n"
            << "  ABCO impedance rate: " << diagnostic.abco_impedance_rate
            << "\n";
  std::cout << "  bins:";
  for (double energy : bins) {
    std::cout << " " << energy;
  }
  std::cout << "\n";

  EXPECT_TRUE(std::isfinite(total));
  EXPECT_GT(total, 0.0);

  gmsh::finalize();
}

TEST(SolverDiagnostics, SourceFreeTe10PacketMovesThroughInterior) {
  gmsh::initialize();
  gmsh::option::setNumber("General.Terminal", 0);

  Mesh mesh;
  const std::filesystem::path p =
      std::filesystem::path("..") / "geometry" / "debug_cube_fine.msh";
  mesh.build(p.string());

  MatrixManager manager(mesh.get_n_elements(), constants::EPS_0,
                        constants::MU_0, mesh);
  manager.build_matrices();

  std::vector<Eigen::Vector<double, 6>> E;
  std::vector<Eigen::Vector<double, 6>> H;
  project_te10_packet(manager, mesh, E, H, 30.0, 0.0125, 0.004);

  const double initial_centroid =
      coefficient_energy_centroid_x(manager, mesh, E, H);
  const double initial_energy = discrete_energy(manager, E, H);
  advance_source_free(manager, mesh, E, H, 30.0, 1500);
  const double final_centroid = coefficient_energy_centroid_x(manager, mesh, E, H);
  const double final_energy = discrete_energy(manager, E, H);

  std::cout << "\nSource-free TE10 packet transport diagnostic:\n"
            << "  initial energy centroid x: " << initial_centroid << "\n"
            << "  final energy centroid x: " << final_centroid << "\n"
            << "  centroid shift: " << final_centroid - initial_centroid
            << "\n"
            << "  initial energy: " << initial_energy << "\n"
            << "  final energy: " << final_energy << "\n";

  std::vector<Eigen::Vector<double, 6>> flipped_E;
  std::vector<Eigen::Vector<double, 6>> flipped_H;
  project_te10_packet(manager, mesh, flipped_E, flipped_H, 30.0, 0.0125, 0.004,
                      -1.0);
  const double flipped_initial_centroid =
      coefficient_energy_centroid_x(manager, mesh, flipped_E, flipped_H);
  advance_source_free(manager, mesh, flipped_E, flipped_H, 30.0, 1500);
  const double flipped_final_centroid =
      coefficient_energy_centroid_x(manager, mesh, flipped_E, flipped_H);
  std::cout << "  flipped-H initial energy centroid x: "
            << flipped_initial_centroid << "\n"
            << "  flipped-H final energy centroid x: " << flipped_final_centroid
            << "\n"
            << "  flipped-H centroid shift: "
            << flipped_final_centroid - flipped_initial_centroid << "\n";

  std::vector<Eigen::Vector<double, 6>> flipped_face_E;
  std::vector<Eigen::Vector<double, 6>> flipped_face_H;
  project_te10_packet(manager, mesh, flipped_face_E, flipped_face_H, 30.0,
                      0.0125, 0.004);
  const double flipped_face_initial_centroid =
      coefficient_energy_centroid_x(manager, mesh, flipped_face_E, flipped_face_H);
  advance_source_free(manager, mesh, flipped_face_E, flipped_face_H, 30.0, 1500,
                      -1.0);
  const double flipped_face_final_centroid =
      coefficient_energy_centroid_x(manager, mesh, flipped_face_E, flipped_face_H);
  std::cout << "  flipped-face-A initial energy centroid x: "
            << flipped_face_initial_centroid << "\n"
            << "  flipped-face-A final energy centroid x: "
            << flipped_face_final_centroid << "\n"
            << "  flipped-face-A centroid shift: "
            << flipped_face_final_centroid - flipped_face_initial_centroid
            << "\n";

  std::vector<Eigen::Vector<double, 6>> high_frequency_E;
  std::vector<Eigen::Vector<double, 6>> high_frequency_H;
  project_te10_packet(manager, mesh, high_frequency_E, high_frequency_H, 100.0,
                      0.0125, 0.004);
  const double high_frequency_initial_centroid = coefficient_energy_centroid_x(
      manager, mesh, high_frequency_E, high_frequency_H);
  advance_source_free(manager, mesh, high_frequency_E, high_frequency_H, 100.0,
                      1500);
  const double high_frequency_final_centroid = coefficient_energy_centroid_x(
      manager, mesh, high_frequency_E, high_frequency_H);
  std::cout << "  100GHz initial energy centroid x: "
            << high_frequency_initial_centroid << "\n"
            << "  100GHz final energy centroid x: "
            << high_frequency_final_centroid << "\n"
            << "  100GHz centroid shift: "
            << high_frequency_final_centroid - high_frequency_initial_centroid
            << "\n";

  std::vector<Eigen::Vector<double, 6>> flipped_volume_E;
  std::vector<Eigen::Vector<double, 6>> flipped_volume_H;
  project_te10_packet(manager, mesh, flipped_volume_E, flipped_volume_H, 30.0,
                      0.0125, 0.004);
  const double flipped_volume_initial_centroid = coefficient_energy_centroid_x(
      manager, mesh, flipped_volume_E, flipped_volume_H);
  advance_source_free(manager, mesh, flipped_volume_E, flipped_volume_H, 30.0,
                      1500, 1.0, -1.0);
  const double flipped_volume_final_centroid = coefficient_energy_centroid_x(
      manager, mesh, flipped_volume_E, flipped_volume_H);
  std::cout << "  flipped-volume-S initial energy centroid x: "
            << flipped_volume_initial_centroid << "\n"
            << "  flipped-volume-S final energy centroid x: "
            << flipped_volume_final_centroid << "\n"
            << "  flipped-volume-S centroid shift: "
            << flipped_volume_final_centroid - flipped_volume_initial_centroid
            << "\n";

  std::vector<Eigen::Vector<double, 6>> transposed_volume_E;
  std::vector<Eigen::Vector<double, 6>> transposed_volume_H;
  project_te10_packet(manager, mesh, transposed_volume_E, transposed_volume_H,
                      30.0, 0.0125, 0.004);
  const double transposed_volume_initial_centroid =
      coefficient_energy_centroid_x(manager, mesh, transposed_volume_E,
                                    transposed_volume_H);
  advance_source_free(manager, mesh, transposed_volume_E, transposed_volume_H,
                      30.0, 1500, 1.0, 1.0, true);
  const double transposed_volume_final_centroid =
      coefficient_energy_centroid_x(manager, mesh, transposed_volume_E,
                                    transposed_volume_H);
  std::cout << "  transposed-volume-S initial energy centroid x: "
            << transposed_volume_initial_centroid << "\n"
            << "  transposed-volume-S final energy centroid x: "
            << transposed_volume_final_centroid << "\n"
            << "  transposed-volume-S centroid shift: "
            << transposed_volume_final_centroid -
                   transposed_volume_initial_centroid
            << "\n";

  std::vector<Eigen::Vector<double, 6>> corrected_flux_E;
  std::vector<Eigen::Vector<double, 6>> corrected_flux_H;
  project_te10_packet(manager, mesh, corrected_flux_E, corrected_flux_H, 30.0,
                      0.0125, 0.004);
  const double corrected_flux_initial_centroid =
      coefficient_energy_centroid_x(manager, mesh, corrected_flux_E,
                                    corrected_flux_H);
  advance_source_free(manager, mesh, corrected_flux_E, corrected_flux_H, 30.0,
                      1500, 1.0, 1.0, false, true);
  const double corrected_flux_final_centroid = coefficient_energy_centroid_x(
      manager, mesh, corrected_flux_E, corrected_flux_H);
  std::cout << "  corrected-external-flux initial energy centroid x: "
            << corrected_flux_initial_centroid << "\n"
            << "  corrected-external-flux final energy centroid x: "
            << corrected_flux_final_centroid << "\n"
            << "  corrected-external-flux centroid shift: "
            << corrected_flux_final_centroid - corrected_flux_initial_centroid
            << "\n";

  EXPECT_TRUE(std::isfinite(final_centroid));
  EXPECT_TRUE(std::isfinite(final_energy));
  EXPECT_GT(final_energy, 0.0);
  EXPECT_GT(final_centroid, initial_centroid);

  gmsh::finalize();
}

TEST(SolverStability, DrivenWaveguideDoesNotExplodeOnShortRun) {
  gmsh::initialize();
  gmsh::option::setNumber("General.Terminal", 0);

  Mesh mesh;
  const std::filesystem::path p =
      std::filesystem::path("..") / "tests" / "data" / "test_box.msh";
  mesh.build(p.string());

  MatrixManager manager(mesh.get_n_elements(), constants::EPS_0,
                        constants::MU_0, mesh);
  manager.build_matrices();

  constexpr int kIterations = 5;
  Solver solver(constants::MU_0, constants::EPS_0, mesh, manager, 10.0, 1.0);
  solver.prepare();
  run_steps(solver, kIterations);
  solver.postprocess();

  double max_norm = 0.0;
  double max_field = 0.0;
  for (size_t t_index = 0; t_index < mesh.get_n_elements(); ++t_index) {
    max_norm =
        std::max(max_norm, solver.get_E_coefficient_norm(t_index,
                                                         kIterations - 1));
    max_norm =
        std::max(max_norm, solver.get_H_coefficient_norm(t_index,
                                                         kIterations - 1));
    for (size_t component = 0; component < 3; ++component) {
      max_field =
          std::max(max_field,
                   std::abs(solver.get_E_approx_value(t_index, kIterations - 1,
                                                      component)));
      max_field =
          std::max(max_field,
                   std::abs(solver.get_H_approx_value(t_index, kIterations - 1,
                                                      component)));
    }
  }

  EXPECT_TRUE(std::isfinite(max_norm));
  EXPECT_LT(max_norm, 1.0e6);
  EXPECT_TRUE(std::isfinite(max_field));
  EXPECT_LT(max_field, 1.0e4);

  gmsh::finalize();
}

TEST(SolverStability, CorrectMeshDoesNotExplodeWithinFiveSteps) {
  gmsh::initialize();
  gmsh::option::setNumber("General.Terminal", 0);

  const std::filesystem::path p =
      std::filesystem::path("..") / "tests" / "data" / "38_3D_correct.msh";
  const double max_field = solve_max_field(p, 5);

  EXPECT_TRUE(std::isfinite(max_field));
  EXPECT_LT(max_field, 1.0e6);

  gmsh::finalize();
}

TEST(SolverStability, FirstStepPostprocessedFieldStaysFinite) {
  gmsh::initialize();
  gmsh::option::setNumber("General.Terminal", 0);

  Mesh mesh;
  const std::filesystem::path p =
      std::filesystem::path("..") / "tests" / "data" / "test_box.msh";
  mesh.build(p.string());

  MatrixManager manager(mesh.get_n_elements(), constants::EPS_0,
                        constants::MU_0, mesh);
  manager.build_matrices();

  Solver solver(constants::MU_0, constants::EPS_0, mesh, manager, 10.0, 1.0);
  solver.prepare();
  run_steps(solver, 1);
  solver.postprocess();

  double max_ez = 0.0;
  double max_e_coeff = 0.0;
  double max_h_coeff = 0.0;
  for (size_t t_index = 0; t_index < mesh.get_n_elements(); ++t_index) {
    max_ez = std::max(max_ez, std::abs(solver.get_E_approx_value(t_index, 0, 2)));
    max_e_coeff = std::max(max_e_coeff, solver.get_E_coefficient_norm(t_index, 0));
    max_h_coeff = std::max(max_h_coeff, solver.get_H_coefficient_norm(t_index, 0));
  }

  EXPECT_TRUE(std::isfinite(max_ez));
  EXPECT_LT(max_ez, 1.0e6) << "max E coeff norm: " << max_e_coeff
                           << ", max H coeff norm: " << max_h_coeff;

  gmsh::finalize();
}

TEST(SolverFieldEvaluation, PhysicalPointUsesJacobianNotTranspose) {
  gmsh::initialize();
  gmsh::option::setNumber("General.Terminal", 0);

  Mesh mesh;
  const std::filesystem::path p =
      std::filesystem::path("..") / "tests" / "data" / "test_box.msh";
  mesh.build(p.string());

  MatrixManager manager(mesh.get_n_elements(), constants::EPS_0,
                        constants::MU_0, mesh);
  manager.build_matrices();

  Solver solver(constants::MU_0, constants::EPS_0, mesh, manager, 10.0, 1.0);
  solver.prepare();
  run_steps(solver, 1);

  const Eigen::Vector3d xi{0.2, 0.3, 0.1};
  bool checked_non_symmetric_jacobian = false;
  for (size_t t_index = 0; t_index < mesh.get_n_elements(); ++t_index) {
    if ((manager.jacobian.at(t_index) - manager.jacobian.at(t_index).transpose())
            .norm() < 1.0e-12) {
      continue;
    }

    checked_non_symmetric_jacobian = true;
    const auto &coords = mesh.get_tetrahedron(t_index).get_node_coords();
    const Eigen::Vector3d x = coords.col(0) + manager.jacobian.at(t_index) * xi;

    const Eigen::Vector3d E_reference =
        solver.get_E_value_at_reference(t_index, 0, xi);
    const Eigen::Vector3d E_physical =
        solver.get_E_value_at_physical(t_index, 0, x);
    const Eigen::Vector3d H_reference =
        solver.get_H_value_at_reference(t_index, 0, xi);
    const Eigen::Vector3d H_physical =
        solver.get_H_value_at_physical(t_index, 0, x);

    EXPECT_NEAR((E_reference - E_physical).norm(), 0.0, 1.0e-10);
    EXPECT_NEAR((H_reference - H_physical).norm(), 0.0, 1.0e-10);
  }

  EXPECT_TRUE(checked_non_symmetric_jacobian);

  gmsh::finalize();
}
