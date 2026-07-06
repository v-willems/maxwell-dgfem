#include "matrix_manager.h"
#include "tetrahedron.h"
#include <shape_functions.h>
#include <tqdm.hpp>

MatrixManager::MatrixManager(size_t n_elem, double eps, double mu,
                             const Mesh &mesh)
    : n_elem(n_elem), eps(eps), mu(mu), mesh(mesh) {

  this->jacobian_det = std::vector<double>{};
  this->jacobian_det.resize(n_elem);
  this->jacobian_signed_det = std::vector<double>{};
  this->jacobian_signed_det.resize(n_elem);

  this->jacobian = std::vector<Eigen::Matrix<double, 3, 3>>{};
  this->jacobian.resize(n_elem);
  this->jacobian_T_decomp =
      std::vector<Eigen::PartialPivLU<Eigen::Matrix3d>>{};
  this->jacobian_T_decomp.resize(n_elem);
  this->jacobian_decomp =
      std::vector<Eigen::PartialPivLU<Eigen::Matrix3d>>{};
  this->jacobian_decomp.resize(n_elem);

  this->T_eps = std::vector<Eigen::Matrix<double, 6, 6>>{};
  this->T_eps.resize(n_elem);
  this->T_mu = std::vector<Eigen::Matrix<double, 6, 6>>{};
  this->T_mu.resize(n_elem);
  this->T_eps_decomp =
      std::vector<Eigen::PartialPivLU<Eigen::Matrix<double, 6, 6>>>{};
  this->T_eps_decomp.resize(n_elem);
  this->T_mu_decomp =
      std::vector<Eigen::PartialPivLU<Eigen::Matrix<double, 6, 6>>>{};
  this->T_mu_decomp.resize(n_elem);
  this->S = std::vector<Eigen::Matrix<double, 6, 6>>{};
  this->S.resize(n_elem);

  this->F = std::vector<std::array<Eigen::Matrix<double, 6, 6>, 4>>{};
  this->F.resize(n_elem);
  this->A_int = std::vector<std::array<Eigen::Matrix<double, 6, 6>, 4>>{};
  this->A_int.resize(n_elem);
  this->A_ext = std::vector<std::array<Eigen::Matrix<double, 6, 6>, 4>>{};
  this->A_ext.resize(n_elem);
}

void MatrixManager::build_matrices() {
  std::cout << "\nBuilding jacobians...\n";
  for (size_t i : tq::trange(this->n_elem)) {
    compute_jacobian(i);
  }
  std::cout << "\nBuilding other matrices...\n";
  for (size_t i : tq::trange(this->n_elem)) {
    build_T_matrices(i);
    build_S_matrix(i);
    build_AF_matrices(i);
  }
  // std::vector<std::size_t> idx(this->n_elem);
  // std::iota(idx.begin(), idx.end(), 0);
  //
  // std::for_each(std::execution::par, idx.begin(), idx.end(),
  //               [&](std::size_t i) {
  //                 compute_jacobian(i);
  //                 build_T_matrices(i);
  //                 build_S_matrix(i);
  //               });
};

void MatrixManager::compute_jacobian(size_t index) {
  const auto &coords = this->mesh.get_tetrahedron(index).get_node_coords();
  Eigen::Matrix<double, 3, 3> jac{};
  jac << (coords.col(1) - coords.col(0)), coords.col(2) - coords.col(0),
      coords.col(3) - coords.col(0);
  this->jacobian[index] = jac;
  this->jacobian_signed_det[index] = jac.determinant();
  this->jacobian_det[index] = std::abs(this->jacobian_signed_det[index]);
  this->jacobian_T_decomp[index].compute(jac.transpose());
  this->jacobian_decomp[index].compute(jac);
};
void MatrixManager::build_T_matrices(size_t index) {
  Eigen::Matrix<double, 6, 6> T_eps = Eigen::Matrix<double, 6, 6>::Zero();
  Eigen::Matrix<double, 6, 6> T_mu = Eigen::Matrix<double, 6, 6>::Zero();

  const auto &jac_T_decomp = this->jacobian_T_decomp[index];

  for (size_t i = 0; i < 6; i++) {
    for (size_t j = 0; j < 6; j++) {
      for (int k = 0; k < this->volumetric_integration_points.cols(); k++) {
        Eigen::Vector3d r = this->volumetric_integration_points.col(k);
        double w = this->volumetric_integration_weights[k];

        Eigen::Vector3d N_phys_i = jac_T_decomp.solve(ShapeFunctions[i](r));
        Eigen::Vector3d N_phys_j = jac_T_decomp.solve(ShapeFunctions[j](r));

        T_eps(i, j) += (this->eps * N_phys_i).dot(N_phys_j) *
                       this->jacobian_det[index] * w;
        T_mu(i, j) +=
            (this->mu * N_phys_i).dot(N_phys_j) * this->jacobian_det[index] * w;
      }
    }
  }

  this->T_eps[index] = T_eps;
  this->T_mu[index] = T_mu;
  this->T_eps_decomp[index].compute(T_eps);
  this->T_mu_decomp[index].compute(T_mu);
};
void MatrixManager::build_S_matrix(size_t index) {
  Eigen::Matrix<double, 6, 6> S = Eigen::Matrix<double, 6, 6>::Zero();

  const auto &jac = this->jacobian[index];
  const auto &jac_T_decomp = this->jacobian_T_decomp[index];

  for (size_t i = 0; i < 6; i++) {
    for (size_t j = 0; j < 6; j++) {
      for (int k = 0; k < this->volumetric_integration_points.cols(); k++) {
        Eigen::Vector3d r = this->volumetric_integration_points.col(k);
        double w = this->volumetric_integration_weights[k];

        Eigen::Vector3d N_phys_i = jac_T_decomp.solve(ShapeFunctions[i](r));
        Eigen::Vector3d N_curl_j = (1 / this->jacobian_signed_det[index]) *
                                   (jac * CurlShapeFunctions[j](r));
        S(i, j) += N_phys_i.dot(N_curl_j) * w * this->jacobian_det[index];
      }
    }
  }

  this->S[index] = S;
};

void MatrixManager::build_AF_matrices(size_t index) {
  const Tetrahedron &tetra = this->mesh.get_tetrahedron(index);
  const auto &faces = tetra.get_faces();
  const auto &neighbors = tetra.get_neighbors();
  const Eigen::Matrix<double, 3, 4> &tetra_coords = tetra.get_node_coords();

  const auto &jac_decomp = this->jacobian_decomp[index];
  const auto &jac_T_decomp = this->jacobian_T_decomp[index];

  for (size_t f = 0; f < 4; f++) {
    const auto &face_coords = this->mesh.face_coordinates.at(faces[f]);

    const Eigen::Vector3d e1 = face_coords.col(1) - face_coords.col(0);
    const Eigen::Vector3d e2 = face_coords.col(2) - face_coords.col(0);

    Eigen::Vector3d normal = e1.cross(e2);
    const double area_scale = (normal).norm();
    normal = normal / normal.norm();

    const Eigen::Vector3d tetra_center =
        (tetra_coords.col(0) + tetra_coords.col(1) + tetra_coords.col(2) +
         tetra_coords.col(3)) /
        4;
    const Eigen::Vector3d face_center =
        (face_coords.col(0) + face_coords.col(1) + face_coords.col(2)) / 3;

    if (normal.dot(face_center - tetra_center) < 0)
      normal *= -1;

    Eigen::Vector3d x0_e = tetra_coords.col(0);

    Eigen::Matrix<double, 6, 6> A_int = Eigen::Matrix<double, 6, 6>::Zero();
    Eigen::Matrix<double, 6, 6> A_ext = Eigen::Matrix<double, 6, 6>::Zero();
    Eigen::Matrix<double, 6, 6> F = Eigen::Matrix<double, 6, 6>::Zero();
    Eigen::Vector3d x0_p = Eigen::Vector3d::Zero();

    for (size_t i = 0; i < 6; i++) {
      for (size_t j = 0; j < 6; j++) {
        for (int k = 0; k < this->surface_integration_points.cols(); k++) {
          const double r = this->surface_integration_points(0, k);
          const double s = this->surface_integration_points(1, k);
          const double w = this->surface_integration_weights[k];

          Eigen::Vector3d x_phys = face_coords.col(0) + r * e1 + s * e2;
          Eigen::Vector3d xi_e = jac_decomp.solve(x_phys - x0_e);

          Eigen::Vector3d Ne_phys_i =
              jac_T_decomp.solve(ShapeFunctions[i](xi_e));
          Eigen::Vector3d Ne_phys_j =
              jac_T_decomp.solve(ShapeFunctions[j](xi_e));

          double integrand = Ne_phys_i.dot(normal.cross(Ne_phys_j));

          A_int(i, j) += integrand * (area_scale * w);

          if (neighbors.at(f) != -1) {
            x0_p = this->mesh.get_tetrahedron(neighbors.at(f))
                       .get_node_coords()
                       .col(0);
            Eigen::Vector3d xi_p =
                this->jacobian_decomp[neighbors[f]].solve(x_phys - x0_p);
            Eigen::Vector3d Np_phys =
                this->jacobian_T_decomp[neighbors[f]].solve(
                    ShapeFunctions[j](xi_p));

            integrand = Ne_phys_i.dot(normal.cross(Np_phys));
            A_ext(i, j) += integrand * (area_scale * w);

            // ABCI and ABCO physical groups are group 1, 2 for this geometry,
            // but not always
            // todo: make physical group dependent
          } else {
            int group = this->mesh.face_physical_group.at(faces[f]);
            if (group == this->mesh.ABCO || group == this->mesh.ABCI) {
              integrand = Ne_phys_i.dot(normal.cross(normal.cross(Ne_phys_j)));
              F(i, j) += integrand * (area_scale * w);
            }
          }
        }
      }
    }

    this->A_ext[index][f] = A_ext;
    this->A_int[index][f] = A_int;
    this->F[index][f] = F;
  }
};

void MatrixManager::clean_matrix(Eigen::Matrix<double, 6, 6> &A) {
  const double abs_tol = 1e-15;
  const double rel_tol = 1e-12;
  const double scale = A.diagonal().cwiseAbs().maxCoeff();
  const double tau = std::max(abs_tol, rel_tol * scale);
  A = A.unaryExpr([&](double x) { return (std::abs(x) < tau) ? 0.0 : x; });
};
