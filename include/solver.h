#pragma once
#include "interpolation_typing.h"
#include "matrix_manager.h"
#include "state_view.h"
#include <array>
#include <gmsh.h>
#include <mesh.h>
#include <numbers>
#include <vector>

namespace constants {
inline constexpr double C = 299792458.0;
inline constexpr double MU_0 = std::numbers::pi * 4.0 * 1e-7;
inline constexpr double EPS_0 = 1.0 / (MU_0 * (C * C));
} // namespace constants

class Solver {
private:
  const double mu, eps; // Permeability, permittivity
  double mu_r, eps_r;   // Relative ...
  const int m = 1;
  const int n = 0; // Mode
  const Mesh &mesh;
  const MatrixManager &manager;
  double dt;                       // Time-step
  const double f;                  // Frequency in GHz
  const double P;                  // Power in watts
  double omega;                    // angular frequency rad/s
  double k;                        // Freespace wavenumber
  double k_c, k_c_2;               // Cutoff wavenumbers
  double a, b;                     // Necessary for incident field computation
  double beta;                     // Propagation constant
  double Z_waveguide, Z_intrinsic; // Impedance
  double E0;                       // Incidence E-field
  double abci_impedance_scale{1.0};
  double abco_impedance_scale{1.0};
  size_t epoch{0};
  size_t n_elems;

  // These vectors have to be 2D ~ n_elements * iterations
  // To compute the index, we compute the usual index function
  InterpolationVector new_E_iterates, old_E_iterates, new_H_iterates,
      old_H_iterates;

  inline size_t _index(size_t t_index, size_t epoch) const;

  std::vector<std::array<Eigen::Vector3d, 4>>
      normal; // We save the normals, physical points for each face by index of
              // tetrahedron

  std::vector<std::array<std::array<double, 3>, 4>> scaled_weights;
  std::vector<std::array<std::array<Eigen::Vector3d, 3>, 4>> x_phys;
  std::vector<std::array<std::array<std::array<Eigen::Vector3d, 3>, 6>, 4>>
      Ne_phys;

  static inline const Eigen::Vector<double, 6> zero_vec =
      Eigen::Vector<double, 6>::Zero();

  Eigen::Vector3d E_inc(double time, const Eigen::Vector3d &x_phys) const,
      H_inc(double time, const Eigen::Vector3d &x_phys) const;
  Eigen::Vector<double, 6> compute_flux_E(size_t t_index, size_t epoch),
      compute_flux_H(size_t t_index, size_t epoch);
  Eigen::Vector<double, 6> build_bE(size_t t_index, size_t f_index,
                                    double time) const;
  Eigen::Vector<double, 6> build_bH(size_t t_index, size_t f_index,
                                    double time) const;

public:
  Solver(double mu, double eps, const Mesh &mesh, const MatrixManager &manager,
         double f, double P);

  void prepare();
  void step();
  void first_step();
  StateView state() const;
  void reset();
};
