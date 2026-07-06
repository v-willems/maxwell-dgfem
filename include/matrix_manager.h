#pragma once
#include <Eigen/Dense>
#include <array>
#include <mesh.h>
#include <vector>

constexpr float volumetric_integration_points[12]{};

class MatrixManager {
private:
  // These are the integration points for tetrahedra in reference space
  // given by gmsh.

  size_t n_elem;

  double eps;
  double mu;

  const Mesh &mesh;

  // Computes the jacobian and determinant of the jacobian of a tetrahedron
  void compute_jacobian(size_t index);

  void build_T_matrices(size_t index);
  void build_S_matrix(size_t index);
  void build_AF_matrices(size_t index);
  void clean_matrix(Eigen::Matrix<double, 6, 6> &A);

public:
  MatrixManager(size_t n_elem, double eps, double mu, const Mesh &mesh);

  const Eigen::Matrix<double, 3, 4> volumetric_integration_points =
      (Eigen::Matrix<double, 3, 4>() << 0.1381966, 0.5854102, 0.1381966,
       0.1381966, 0.1381966, 0.1381966, 0.5854102, 0.1381966, 0.1381966,
       0.1381966, 0.1381966, 0.5854102)
          .finished();
  const std::array<double, 4> volumetric_integration_weights = {
      0.04166667, 0.04166667, 0.04166667, 0.04166667};
  const Eigen::Matrix<double, 2, 3> surface_integration_points =
      (Eigen::Matrix<double, 2, 3>() << 2.0 / 3.0, 1.0 / 6.0, 1.0 / 6.0,
       1.0 / 6.0, 2.0 / 3.0, 1.0 / 6.0)
          .finished();
  const std::array<double, 3> surface_integration_weights = {
      1.0 / 6.0, 1.0 / 6.0, 1.0 / 6.0};

  void build_matrices();

  std::vector<double> jacobian_det;
  std::vector<double> jacobian_signed_det;
  // Matrices
  std::vector<Eigen::Matrix<double, 3, 3>> jacobian;
  std::vector<Eigen::PartialPivLU<Eigen::Matrix3d>> jacobian_T_decomp;
  std::vector<Eigen::PartialPivLU<Eigen::Matrix3d>> jacobian_decomp;

  std::vector<Eigen::Matrix<double, 6, 6>> T_eps;
  std::vector<Eigen::Matrix<double, 6, 6>> T_mu;
  std::vector<Eigen::PartialPivLU<Eigen::Matrix<double, 6, 6>>> T_eps_decomp;
  std::vector<Eigen::PartialPivLU<Eigen::Matrix<double, 6, 6>>> T_mu_decomp;
  std::vector<Eigen::Matrix<double, 6, 6>> S;

  std::vector<std::array<Eigen::Matrix<double, 6, 6>, 4>> F;
  std::vector<std::array<Eigen::Matrix<double, 6, 6>, 4>> A_int;
  std::vector<std::array<Eigen::Matrix<double, 6, 6>, 4>> A_ext;
};
