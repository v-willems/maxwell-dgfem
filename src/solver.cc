#include "shape_functions.h"
#include "state_view.h"
#include <Eigen/SVD>
#include <cmath>
#include <iostream>
#include <numbers>
#include <solver.h>
#include <sstream>
#include <stdexcept>
#include <tqdm.hpp>

Solver::Solver(double mu, double eps, const Mesh &mesh,
               const MatrixManager &manager, double f, double P)
    : mu(mu), eps(eps), mesh(mesh), manager(manager), f(f), P(P) {

  this->n_elems = mesh.get_n_elements();
  this->mu_r = mu / constants::MU_0;
  this->eps_r = eps / constants::EPS_0;

  this->dt = (this->mesh.get_smallest_edge_len() / 50.0) *
             std::sqrt(this->mu_r * this->eps_r) / constants::C;

  this->omega = 2 * std::numbers::pi * (f * 1e9);

  this->a = mesh.ymax - mesh.ymin;
  this->b = mesh.zmax - mesh.zmin;

  this->k = this->omega * std::sqrt(mu * eps);
  this->k_c_2 = ((this->m * std::numbers::pi) / this->a) *
                    ((this->m * std::numbers::pi) / this->a) +
                ((this->n * std::numbers::pi) / this->b) *
                    ((this->n * std::numbers::pi) / this->b);
  this->k_c = std::sqrt(this->k_c_2);

  double d = this->k * this->k - this->k_c_2;
  if (d <= 0.0) {
    const double cutoff_hz =
        this->k_c / (2.0 * std::numbers::pi * std::sqrt(mu * eps));
    std::ostringstream msg;
    msg << "Excitation frequency " << f
        << " GHz is below the TE mode cutoff frequency " << cutoff_hz / 1.0e9
        << " GHz";
    throw std::invalid_argument(msg.str());
  }
  this->beta = std::sqrt(d);

  this->Z_waveguide = (this->omega * this->mu) / this->beta;
  this->Z_intrinsic = std::sqrt(mu / eps);

  this->E0 = std::sqrt((4 * this->P * this->omega * mu) /
                       (this->a * this->b * this->beta));

  this->old_E_iterates =
      std::vector<Eigen::Vector<double, 6>,
                  Eigen::aligned_allocator<Eigen::Vector<double, 6>>>(
          this->n_elems, Eigen::Vector<double, 6>::Zero());
  this->new_E_iterates =
      std::vector<Eigen::Vector<double, 6>,
                  Eigen::aligned_allocator<Eigen::Vector<double, 6>>>(
          this->n_elems, Eigen::Vector<double, 6>::Zero());
  this->old_H_iterates =
      std::vector<Eigen::Vector<double, 6>,
                  Eigen::aligned_allocator<Eigen::Vector<double, 6>>>(
          this->n_elems, Eigen::Vector<double, 6>::Zero());
  this->new_H_iterates =
      std::vector<Eigen::Vector<double, 6>,
                  Eigen::aligned_allocator<Eigen::Vector<double, 6>>>(
          this->n_elems, Eigen::Vector<double, 6>::Zero());

  this->normal = std::vector<std::array<Eigen::Vector3d, 4>>{};
  this->normal.resize(this->n_elems);

  this->scaled_weights = std::vector<std::array<std::array<double, 3>, 4>>{};
  this->scaled_weights.resize(this->n_elems);

  this->x_phys = std::vector<std::array<std::array<Eigen::Vector3d, 3>, 4>>{};
  this->x_phys.resize(this->n_elems);

  this->Ne_phys = std::vector<
      std::array<std::array<std::array<Eigen::Vector3d, 3>, 6>, 4>>{};
  this->Ne_phys.resize(this->n_elems);
};

void Solver::prepare() {
  std::cout << "\nPreparing components for solving...\n";

  for (const int &t_index : tq::trange(this->mesh.get_n_elements())) {
    const auto &faces = this->mesh.get_tetrahedron(t_index).get_faces();
    const auto &tetra_coords =
        this->mesh.get_tetrahedron(t_index).get_node_coords();

    const auto &jac_decomp = this->manager.jacobian_decomp[t_index];
    const auto &jac_T_decomp = this->manager.jacobian_T_decomp[t_index];

    for (size_t f = 0; f < 4; f++) {

      size_t f_tag = faces.at(f);

      auto face_coords = this->mesh.face_coordinates.at(f_tag);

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

      this->normal.at(t_index).at(f) = normal;

      for (int k = 0; k < 3; k++) {
        double r = this->manager.surface_integration_points(0, k);
        double s = this->manager.surface_integration_points(1, k);
        this->x_phys.at(t_index).at(f).at(k) =
            face_coords.col(0) + r * e1 + s * e2;

        double w = this->manager.surface_integration_weights.at(k);
        this->scaled_weights.at(t_index).at(f).at(k) = area_scale * w;
      }

      for (int i = 0; i < 6; i++) {
        for (int k = 0; k < 3; k++) {
          Eigen::Vector3d xi_e =
              jac_decomp.solve(this->x_phys.at(t_index).at(f).at(k) - x0_e);
          this->Ne_phys.at(t_index).at(f).at(i).at(k) =
              jac_T_decomp.solve(ShapeFunctions[i](xi_e));
        }
      }
    }
  }
};

Eigen::Vector3d Solver::E_inc(double time,
                              const Eigen::Vector3d &x_phys) const {
  double x = x_phys(0);
  double y = x_phys(1);
  double phase = this->omega * time - this->beta * x;

  Eigen::Vector3d out{};
  out << 0.0, 0.0,
      this->E0 * std::sin((std::numbers::pi * y) / this->a) * std::cos(phase);
  return out;
};

Eigen::Vector3d Solver::H_inc(double time,
                              const Eigen::Vector3d &x_phys) const {

  double x = x_phys(0);
  double y = x_phys(1);
  double phase = this->omega * time - this->beta * x;

  double Hx = -(std::numbers::pi / (this->omega * this->mu * this->a)) *
              this->E0 * std::cos((std::numbers::pi * y) / this->a) *
              std::sin(phase);

  double Hy = -(this->beta / (this->omega * this->mu)) * this->E0 *
              std::sin((std::numbers::pi * y) / this->a) * std::cos(phase);

  Eigen::Vector3d out{};
  out << Hx, Hy, 0.0;
  return out;
};

Eigen::Vector<double, 6> Solver::compute_flux_E(size_t t_index, size_t epoch) {

  const Eigen::Vector<double, 6> &E_int =
      epoch > 0 ? this->old_E_iterates[t_index] : this->zero_vec;

  const Eigen::Vector<double, 6> &H_int = this->new_H_iterates[t_index];
  Eigen::Vector<double, 6> flux = Eigen::Vector<double, 6>::Zero();

  const auto &faces = this->mesh.get_tetrahedron(t_index).get_faces();
  const auto &neighbors = this->mesh.get_tetrahedron(t_index).get_neighbors();

  const auto &A_externals = this->manager.A_ext[t_index];
  const auto &A_internals = this->manager.A_int[t_index];
  const auto &Fs = this->manager.F[t_index];

  const double timestep = epoch * this->dt;

  // Iterate over the faces
  for (int f_index = 0; f_index < 4; f_index++) {

    const auto &A_ext = A_externals[f_index];
    const auto &A_int = A_internals[f_index];
    const auto &F = Fs[f_index];

    size_t face_tag = faces.at(f_index);

    int physical_group = this->mesh.face_physical_group.at(face_tag);

    if (neighbors.at(f_index) == -1) {
      if (physical_group == this->mesh.ABCI) {
        const auto &bH = this->build_bH(t_index, f_index, timestep);
        flux.noalias() += (this->abci_impedance_scale * 0.5 *
                           (1 / this->Z_waveguide) * (F * E_int)) -
                          (0.5 * (A_int * H_int)) -
                          ((1 / this->Z_waveguide) * bH);
      } else if (physical_group == this->mesh.ABCO) {
        flux.noalias() +=
            -0.5 * (A_int * H_int) + this->abco_impedance_scale * 0.5 *
                                         (1 / this->Z_waveguide) * (F * E_int);
      } else if (physical_group == this->mesh.Dirichlet) {
        flux.noalias() += Eigen::Vector<double, 6>::Zero();
      }
    } else {
      const auto &H_ext = this->new_H_iterates[neighbors.at(f_index)];
      flux.noalias() += 0.5 * (A_ext * H_ext) - 0.5 * (A_int * H_int);
    }
  }

  return flux;
};
Eigen::Vector<double, 6> Solver::compute_flux_H(size_t t_index, size_t epoch) {
  const Eigen::Vector<double, 6> &E_int =
      epoch > 0 ? this->old_E_iterates[t_index] : this->zero_vec;
  const Eigen::Vector<double, 6> &H_int =
      epoch > 0 ? this->old_H_iterates[t_index] : this->zero_vec;

  Eigen::Vector<double, 6> flux = Eigen::Vector<double, 6>::Zero();

  const auto &faces = this->mesh.get_tetrahedron(t_index).get_faces();
  const auto &neighbors = this->mesh.get_tetrahedron(t_index).get_neighbors();

  const auto &A_externals = this->manager.A_ext[t_index];
  const auto &A_internals = this->manager.A_int[t_index];
  const auto &Fs = this->manager.F[t_index];

  const double timestep = epoch * this->dt;

  // Iterate over the faces
  for (int f_index = 0; f_index < 4; f_index++) {

    const auto &A_ext = A_externals[f_index];
    const auto &A_int = A_internals[f_index];
    const auto &F = Fs[f_index];

    size_t face_tag =
        faces.at(f_index); // Maybe not stepping be 1/2 is correct here?

    int physical_group = this->mesh.face_physical_group.at(face_tag);

    if (neighbors.at(f_index) == -1) {
      if (physical_group == this->mesh.ABCI) {
        const auto &bE = this->build_bE(t_index, f_index, timestep);
        flux.noalias() += bE -
                          (this->abci_impedance_scale * 0.5 *
                           this->Z_waveguide * (F * H_int)) -
                          (0.5 * (A_int * E_int));
      } else if (physical_group == this->mesh.ABCO) {
        flux.noalias() += -0.5 * (A_int * E_int) - this->abco_impedance_scale *
                                                       0.5 * this->Z_waveguide *
                                                       (F * H_int);
      } else if (physical_group == this->mesh.Dirichlet) {
        flux += -(A_int * E_int);
      }
    } else {
      const auto &E_ext = epoch > 0
                              ? this->old_E_iterates[neighbors.at(f_index)]
                              : this->zero_vec;
      flux.noalias() += 0.5 * (A_ext * E_ext) - 0.5 * (A_int * E_int);
    }
  }

  return flux;
};

Eigen::Vector<double, 6> Solver::build_bE(size_t t_index, size_t f_index,
                                          double time) const {
  const auto &normal = this->normal.at(t_index).at(f_index);
  const auto &x_phys = this->x_phys.at(t_index).at(f_index);
  const auto &Ne_phys = this->Ne_phys.at(t_index).at(f_index);
  const auto &scaled_weight = this->scaled_weights.at(t_index).at(f_index);

  Eigen::Vector<double, 6> bE = Eigen::Vector<double, 6>::Zero();

  for (int i = 0; i < bE.rows(); i++) {
    for (size_t j = 0; j < x_phys.size(); j++) {
      auto E = normal.cross(this->E_inc(time, x_phys.at(j)));
      bE(i) += Ne_phys.at(i).at(j).dot(E) * scaled_weight.at(j);
    }
  }

  return bE;
};

Eigen::Vector<double, 6> Solver::build_bH(size_t t_index, size_t f_index,
                                          double time) const {
  const auto &normal = this->normal.at(t_index).at(f_index);
  const auto &x_phys = this->x_phys.at(t_index).at(f_index);
  const auto &Ne_phys = this->Ne_phys.at(t_index).at(f_index);
  const auto &scaled_weights = this->scaled_weights.at(t_index).at(f_index);

  Eigen::Vector<double, 6> bH = Eigen::Vector<double, 6>::Zero();

  for (int i = 0; i < bH.rows(); i++) {
    for (size_t j = 0; j < x_phys.size(); j++) {
      auto H = normal.cross(this->H_inc(time, x_phys.at(j)));
      bH(i) += Ne_phys.at(i).at(j).dot(H) * scaled_weights.at(j);
    }
  }

  return bH;
};

void Solver::first_step() {
  if (epoch > 0)
    throw std::runtime_error("Called first step at epoch later than 0");
#pragma omp parallel

  {
#pragma omp for schedule(static)
    for (size_t t_index = 0; t_index < this->n_elems; t_index++) {
      const auto flux_H = this->compute_flux_H(t_index, 0);
      this->new_H_iterates[t_index] =
          -this->dt * this->manager.T_mu_decomp[t_index].solve(flux_H);
    }

#pragma omp for schedule(static)
    for (size_t t_index = 0; t_index < this->n_elems; t_index++) {
      const auto flux_E = this->compute_flux_E(t_index, 0);
      this->new_E_iterates[t_index] =
          this->dt * this->manager.T_eps_decomp[t_index].solve(flux_E);
    }
  }
  this->old_E_iterates.swap(this->new_E_iterates);
  this->old_H_iterates.swap(this->new_H_iterates);
  this->epoch++;
}

void Solver::step() {
  if (epoch == 0)
    throw std::runtime_error(
        "Step called on epoch 0 - call first_step instead");
#pragma omp parallel

  {
#pragma omp for schedule(static)
    for (size_t t_index = 0; t_index < this->n_elems; t_index++) {
      const auto &T_mu_dec = this->manager.T_mu_decomp[t_index];
      const auto &S = this->manager.S[t_index];

      const auto flux_H = this->compute_flux_H(t_index, this->epoch);

      const auto solved =
          T_mu_dec.solve(S * this->old_E_iterates[t_index] + flux_H);
      this->new_H_iterates[t_index] =
          this->old_H_iterates[t_index] - this->dt * solved;
    }

#pragma omp for schedule(static)
    for (size_t t_index = 0; t_index < this->n_elems; t_index++) {
      const auto &T_eps_dec = this->manager.T_eps_decomp[t_index];
      const auto &S = this->manager.S[t_index];

      const auto flux_E = this->compute_flux_E(t_index, this->epoch);

      const auto solved =
          T_eps_dec.solve(S * this->new_H_iterates[t_index] + flux_E);
      this->new_E_iterates[t_index] =
          this->old_E_iterates[t_index] + this->dt * solved;
    }
  }

  // Swap old and new interpolation vectors
  this->old_E_iterates.swap(this->new_E_iterates);
  this->old_H_iterates.swap(this->new_H_iterates);
  this->epoch++;
}

StateView Solver::state() const {
  return {.epoch = this->epoch,
          .time = this->epoch * this->dt,
          .E_interpolation = this->old_E_iterates,
          .H_interpolation = this->old_H_iterates};
}

void Solver::reset() {
  this->epoch = 0;
  for (auto &v : old_E_iterates) {
    v.setZero();
  }
  for (auto &v : old_H_iterates) {
    v.setZero();
  }
}
