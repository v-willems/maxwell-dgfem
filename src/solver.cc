#include "shape_functions.h"
#include <Eigen/SVD>
#include <cmath>
#include <iostream>
#include <numbers>
#include <solver.h>
#include <sstream>
#include <stdexcept>
#include <tqdm.hpp>

Solver::Solver(double mu, double eps, const Mesh &mesh,
               const MatrixManager &manager, int iterations, double f, double P)
    : mu(mu), eps(eps), mesh(mesh), manager(manager), iterations(iterations),
      f(f), P(P) {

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

  this->E_iterates =
      std::vector<Eigen::Vector<double, 6>,
                  Eigen::aligned_allocator<Eigen::Vector<double, 6>>>{};
  this->E_iterates.resize(this->n_elems * iterations);
  this->H_iterates =
      std::vector<Eigen::Vector<double, 6>,
                  Eigen::aligned_allocator<Eigen::Vector<double, 6>>>{};
  this->H_iterates.resize(this->n_elems * iterations);

  this->old_E_iterates =
      std::vector<Eigen::Vector<double, 6>,
                  Eigen::aligned_allocator<Eigen::Vector<double, 6>>>{};
  this->old_E_iterates.resize(this->n_elems);
  this->new_E_iterates =
      std::vector<Eigen::Vector<double, 6>,
                  Eigen::aligned_allocator<Eigen::Vector<double, 6>>>{};
  this->new_E_iterates.resize(this->n_elems);
  this->old_H_iterates =
      std::vector<Eigen::Vector<double, 6>,
                  Eigen::aligned_allocator<Eigen::Vector<double, 6>>>{};
  this->old_H_iterates.resize(this->n_elems);
  this->new_H_iterates =
      std::vector<Eigen::Vector<double, 6>,
                  Eigen::aligned_allocator<Eigen::Vector<double, 6>>>{};
  this->new_H_iterates.resize(this->n_elems);

  this->E_approx =
      std::vector<Eigen::Vector<double, 3>,
                  Eigen::aligned_allocator<Eigen::Vector<double, 3>>>{};
  this->E_approx.resize(this->n_elems * iterations);
  this->H_approx =
      std::vector<Eigen::Vector<double, 3>,
                  Eigen::aligned_allocator<Eigen::Vector<double, 3>>>{};
  this->H_approx.resize(this->n_elems * iterations);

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
      epoch > 0 ? this->E_iterates.at(_index(t_index, epoch - 1))
                : this->zero_vec;
  const Eigen::Vector<double, 6> &H_int =
      this->H_iterates.at(_index(t_index, epoch));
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
      const auto &H_ext =
          this->H_iterates.at(_index(neighbors.at(f_index), epoch));
      flux.noalias() += 0.5 * (A_ext * H_ext) - 0.5 * (A_int * H_int);
    }
  }

  return flux;
};
Eigen::Vector<double, 6> Solver::compute_flux_H(size_t t_index, size_t epoch) {
  const Eigen::Vector<double, 6> &E_int =
      epoch > 0 ? this->E_iterates.at(_index(t_index, epoch - 1))
                : this->zero_vec;
  const Eigen::Vector<double, 6> &H_int =
      epoch > 0 ? this->H_iterates.at(_index(t_index, epoch - 1))
                : this->zero_vec;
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
      const auto &E_ext =
          epoch > 0
              ? this->E_iterates.at(_index(neighbors.at(f_index), epoch - 1))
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

inline size_t Solver::_index(size_t t_index, size_t epoch) const {
  return this->n_elems * epoch + t_index;
}

void Solver::solve(){
#pragma omp parallel
    {

#pragma omp for schedule(static)
        for (size_t t_index = 0; t_index < this -> n_elems;
             t_index++){const auto flux_H = this->compute_flux_H(t_index, 0);
this->H_iterates.at(_index(t_index, 0)) =
    -this->dt * this->manager.T_mu_decomp[t_index].solve(flux_H);
}
#pragma omp for schedule(static)
for (size_t t_index = 0; t_index < this->n_elems; t_index++) {
  const auto flux_E = this->compute_flux_E(t_index, 0);
  this->E_iterates.at(_index(t_index, 0)) =
      this->dt * this->manager.T_eps_decomp[t_index].solve(flux_E);
}

for (const size_t i : tq::trange(this->iterations - 1)) {
  size_t epoch = i + 1;

#pragma omp for schedule(static)
  for (size_t t_index = 0; t_index < this->n_elems; t_index++) {
    const auto &T_mu_dec = this->manager.T_mu_decomp[t_index];
    const auto &S = this->manager.S[t_index];

    const auto flux_H = this->compute_flux_H(t_index, epoch);

    const auto solved = T_mu_dec.solve(
        S * this->E_iterates[_index(t_index, epoch - 1)] + flux_H);
    this->H_iterates[_index(t_index, epoch)] =
        this->H_iterates[_index(t_index, epoch - 1)] - this->dt * solved;
  }

#pragma omp for schedule(static)
  for (size_t t_index = 0; t_index < this->n_elems; t_index++) {
    const auto &T_eps_dec = this->manager.T_eps_decomp[t_index];
    const auto &S = this->manager.S[t_index];

    const auto flux_E = this->compute_flux_E(t_index, epoch);

    const auto solved =
        T_eps_dec.solve(S * this->H_iterates[_index(t_index, epoch)] + flux_E);
    this->E_iterates[_index(t_index, epoch)] =
        this->E_iterates[_index(t_index, epoch - 1)] + this->dt * solved;
  }
}
}
}
;

void Solver::postprocess() {

  std::cout << "\nPost-processing...\n";

  Eigen::Vector3d center{1.0 / 4.0, 1.0 / 4.0, 1.0 / 4.0};

  std::array<Eigen::Vector3d, 6> shape_function_eval{};
  for (size_t i = 0; i < 6; i++) {
    shape_function_eval.at(i) = ShapeFunctions[i](center);
  }

  for (size_t t_index : tq::trange(this->n_elems)) {
    Eigen::Matrix<double, 6, 3> phys_eval;

    const auto &jac_T_decomp = manager.jacobian_T_decomp[t_index];
    for (size_t i = 0; i < 6; ++i) {
      // solve gives 3×1; assign to 1×3 row -> transpose
      phys_eval.row(i) =
          jac_T_decomp.solve(shape_function_eval.at(i)).transpose();
    }

#pragma omp parallel for schedule(static)
    for (size_t epoch = 0; epoch < iterations; ++epoch) {
      const auto &e6 = E_iterates.at(_index(t_index, epoch));           // 6×1
      const auto &h6 = H_iterates.at(_index(t_index, epoch));           // 6×1
      E_approx.at(_index(t_index, epoch)) = phys_eval.transpose() * e6; // 3×1
      H_approx.at(_index(t_index, epoch)) = phys_eval.transpose() * h6; // 3×1
    }
  }
};

double Solver::get_E_approx_value(size_t t_index, size_t epoch,
                                  size_t component) {
  return this->E_approx.at(_index(t_index, epoch))(component);
}
double Solver::get_H_approx_value(size_t t_index, size_t epoch,
                                  size_t component) {
  return this->H_approx.at(_index(t_index, epoch))(component);
}

double Solver::get_scaled_weight(size_t t_index, size_t face_index,
                                 size_t quadrature_index) const {
  return this->scaled_weights.at(t_index).at(face_index).at(quadrature_index);
}

double Solver::get_E_coefficient_norm(size_t t_index, size_t epoch) const {
  return this->E_iterates.at(_index(t_index, epoch)).norm();
}

double Solver::get_H_coefficient_norm(size_t t_index, size_t epoch) const {
  return this->H_iterates.at(_index(t_index, epoch)).norm();
}

const Eigen::Vector<double, 6> &Solver::get_E_coefficients(size_t t_index,
                                                           size_t epoch) const {
  return this->E_iterates.at(_index(t_index, epoch));
}

const Eigen::Vector<double, 6> &Solver::get_H_coefficients(size_t t_index,
                                                           size_t epoch) const {
  return this->H_iterates.at(_index(t_index, epoch));
}

Eigen::Vector3d
Solver::get_E_value_at_reference(size_t t_index, size_t epoch,
                                 const Eigen::Vector3d &xi) const {
  Eigen::Vector3d value = Eigen::Vector3d::Zero();
  const auto &coefficients = this->E_iterates.at(_index(t_index, epoch));
  const auto &jac_T_decomp = manager.jacobian_T_decomp[t_index];
  for (size_t i = 0; i < 6; ++i) {
    value += coefficients(i) * jac_T_decomp.solve(ShapeFunctions[i](xi));
  }
  return value;
}

Eigen::Vector3d
Solver::get_H_value_at_reference(size_t t_index, size_t epoch,
                                 const Eigen::Vector3d &xi) const {
  Eigen::Vector3d value = Eigen::Vector3d::Zero();
  const auto &coefficients = this->H_iterates.at(_index(t_index, epoch));
  const auto &jac_T_decomp = manager.jacobian_T_decomp[t_index];
  for (size_t i = 0; i < 6; ++i) {
    value += coefficients(i) * jac_T_decomp.solve(ShapeFunctions[i](xi));
  }
  return value;
}

Eigen::Vector3d
Solver::get_E_value_at_physical(size_t t_index, size_t epoch,
                                const Eigen::Vector3d &x) const {
  const auto &coords = this->mesh.get_tetrahedron(t_index).get_node_coords();
  const auto &jac_decomp = manager.jacobian_decomp[t_index];
  const Eigen::Vector3d xi = jac_decomp.solve(x - coords.col(0));
  return get_E_value_at_reference(t_index, epoch, xi);
}

Eigen::Vector3d
Solver::get_H_value_at_physical(size_t t_index, size_t epoch,
                                const Eigen::Vector3d &x) const {
  const auto &coords = this->mesh.get_tetrahedron(t_index).get_node_coords();
  const auto &jac_decomp = manager.jacobian_decomp[t_index];
  const Eigen::Vector3d xi = jac_decomp.solve(x - coords.col(0));
  return get_H_value_at_reference(t_index, epoch, xi);
}

double Solver::get_time_step() const { return this->dt; }

void Solver::set_port_impedance_scales(double abci_scale, double abco_scale) {
  if (abci_scale < 0.0 || abco_scale < 0.0) {
    throw std::invalid_argument("Port impedance scales must be non-negative");
  }
  this->abci_impedance_scale = abci_scale;
  this->abco_impedance_scale = abco_scale;
}

double Solver::discrete_energy(size_t epoch) const {
  double energy = 0.0;
  for (size_t t_index = 0; t_index < this->n_elems; ++t_index) {
    const auto &E = this->E_iterates.at(_index(t_index, epoch));
    const auto &H = this->H_iterates.at(_index(t_index, epoch));
    energy += E.dot(this->manager.T_eps[t_index] * E);
    energy += H.dot(this->manager.T_mu[t_index] * H);
  }
  return energy;
}

Solver::EnergyDiagnostic Solver::energy_diagnostic(size_t epoch) const {
  EnergyDiagnostic diagnostic{};
  diagnostic.epoch = static_cast<int>(epoch);
  diagnostic.time = epoch * this->dt;
  diagnostic.energy = discrete_energy(epoch);
  diagnostic.energy_rate =
      epoch > 0 ? (diagnostic.energy - discrete_energy(epoch - 1)) / this->dt
                : 0.0;

  for (size_t t_index = 0; t_index < this->n_elems; ++t_index) {
    const auto &faces = this->mesh.get_tetrahedron(t_index).get_faces();
    const auto &neighbors = this->mesh.get_tetrahedron(t_index).get_neighbors();
    const auto &E_coeff = this->E_iterates.at(_index(t_index, epoch));
    const auto &H_coeff = this->H_iterates.at(_index(t_index, epoch));

    for (size_t f_index = 0; f_index < faces.size(); ++f_index) {
      if (neighbors.at(f_index) != -1) {
        continue;
      }

      const int physical_group =
          this->mesh.face_physical_group.at(faces.at(f_index));
      const auto &normal = this->normal.at(t_index).at(f_index);
      const auto &x_phys = this->x_phys.at(t_index).at(f_index);
      const auto &Ne_phys = this->Ne_phys.at(t_index).at(f_index);
      const auto &scaled_weights = this->scaled_weights.at(t_index).at(f_index);

      double outward_power = 0.0;
      double incident_outward_power = 0.0;
      for (size_t q = 0; q < x_phys.size(); ++q) {
        Eigen::Vector3d E = Eigen::Vector3d::Zero();
        Eigen::Vector3d H = Eigen::Vector3d::Zero();
        for (size_t i = 0; i < 6; ++i) {
          E += E_coeff(i) * Ne_phys.at(i).at(q);
          H += H_coeff(i) * Ne_phys.at(i).at(q);
        }

        outward_power += E.cross(H).dot(normal) * scaled_weights.at(q);

        if (physical_group == this->mesh.ABCI) {
          const Eigen::Vector3d E_i =
              this->E_inc(diagnostic.time, x_phys.at(q));
          const Eigen::Vector3d H_i =
              this->H_inc(diagnostic.time, x_phys.at(q));
          incident_outward_power +=
              E_i.cross(H_i).dot(normal) * scaled_weights.at(q);
        }
      }

      if (physical_group == this->mesh.ABCI) {
        diagnostic.abci_outward_power += outward_power;
        diagnostic.incident_inward_power -= incident_outward_power;

        const auto bE = this->build_bE(t_index, f_index, diagnostic.time);
        const auto bH = this->build_bH(t_index, f_index, diagnostic.time);
        diagnostic.source_work_rate +=
            2.0 *
            (E_coeff.dot(-(1.0 / this->Z_waveguide) * bH) - H_coeff.dot(bE));
        diagnostic.abci_impedance_rate +=
            this->abci_impedance_scale *
            ((1.0 / this->Z_waveguide) *
                 E_coeff.dot(this->manager.F[t_index][f_index] * E_coeff) +
             this->Z_waveguide *
                 H_coeff.dot(this->manager.F[t_index][f_index] * H_coeff));
      } else if (physical_group == this->mesh.ABCO) {
        diagnostic.abco_outward_power += outward_power;
        diagnostic.abco_impedance_rate +=
            this->abco_impedance_scale *
            ((1.0 / this->Z_waveguide) *
                 E_coeff.dot(this->manager.F[t_index][f_index] * E_coeff) +
             this->Z_waveguide *
                 H_coeff.dot(this->manager.F[t_index][f_index] * H_coeff));
      } else if (physical_group == this->mesh.Dirichlet) {
        diagnostic.dirichlet_outward_power += outward_power;
      }
    }
  }

  return diagnostic;
}

void Solver::print_energy_diagnostics(size_t epoch_stride) const {
  if (epoch_stride == 0) {
    epoch_stride = 1;
  }

  std::cout << "\nEnergy diagnostics:\n"
            << "epoch,time,energy,dE_dt,source_work_rate,ABCI_impedance_rate,"
               "ABCO_impedance_rate,ABCI_outward_power,ABCO_outward_power,"
               "Dirichlet_outward_power,incident_inward_power\n";
  for (size_t epoch = 0; epoch < static_cast<size_t>(this->iterations);
       epoch += epoch_stride) {
    const auto d = energy_diagnostic(epoch);
    std::cout << d.epoch << "," << d.time << "," << d.energy << ","
              << d.energy_rate << "," << d.source_work_rate << ","
              << d.abci_impedance_rate << "," << d.abco_impedance_rate << ","
              << d.abci_outward_power << "," << d.abco_outward_power << ","
              << d.dirichlet_outward_power << "," << d.incident_inward_power
              << "\n";
  }
}
