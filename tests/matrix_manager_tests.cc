#include "gtest/gtest.h"

#include "matrix_manager.h"
#include "mesh.h"
#include "shape_functions.h"

#include <Eigen/Dense>
#include <cmath>
#include <filesystem>
#include <gmsh.h>
#include <memory>

namespace {

constexpr double kTol = 1e-12;
constexpr std::array<std::array<int, 2>, 6> kNedelecEdges = {
    std::array<int, 2>{2, 3}, std::array<int, 2>{1, 3},
    std::array<int, 2>{1, 2}, std::array<int, 2>{0, 3},
    std::array<int, 2>{0, 2}, std::array<int, 2>{0, 1}};

const std::array<Eigen::Vector3d, 4> kReferenceTetNodes = {
    Eigen::Vector3d{0.0, 0.0, 0.0}, Eigen::Vector3d{1.0, 0.0, 0.0},
    Eigen::Vector3d{0.0, 1.0, 0.0}, Eigen::Vector3d{0.0, 0.0, 1.0}};

double reference_edge_dof(size_t basis_index, int edge_start, int edge_end) {
  const Eigen::Vector3d start = kReferenceTetNodes.at(edge_start);
  const Eigen::Vector3d tangent =
      kReferenceTetNodes.at(edge_end) - kReferenceTetNodes.at(edge_start);

  double dof = 0.0;
  for (double point : {0.21132486540518713, 0.78867513459481287}) {
    const Eigen::Vector3d x = start + point * tangent;
    dof += 0.5 * ShapeFunctions.at(basis_index)(x).dot(tangent);
  }
  return dof;
}

Eigen::Vector<double, 6>
constant_field_edge_coefficients(const Eigen::Matrix<double, 3, 4> &coords,
                                 const Eigen::Vector3d &field) {
  Eigen::Vector<double, 6> coefficients = Eigen::Vector<double, 6>::Zero();
  for (size_t edge = 0; edge < kNedelecEdges.size(); ++edge) {
    const auto [start, end] = kNedelecEdges.at(edge);
    coefficients(edge) = field.dot(coords.col(end) - coords.col(start));
  }
  return coefficients;
}

Eigen::Vector3d evaluate_physical_nedelec_field(
    const Mesh &mesh, const MatrixManager &manager, size_t t_index,
    const Eigen::Vector<double, 6> &coefficients,
    const Eigen::Vector3d &physical_point) {
  const auto &coords = mesh.get_tetrahedron(t_index).get_node_coords();
  const Eigen::Vector3d xi =
      manager.jacobian_decomp.at(t_index).solve(physical_point -
                                                         coords.col(0));

  Eigen::Vector3d field = Eigen::Vector3d::Zero();
  for (size_t basis = 0; basis < 6; ++basis) {
    field += coefficients(basis) *
             manager.jacobian_T_decomp.at(t_index).solve(
                 ShapeFunctions[basis](xi));
  }
  return field;
}

Eigen::Matrix<double, 6, 6>
expected_boundary_f_matrix(const Mesh &mesh, const MatrixManager &manager,
                           size_t t_index, size_t face_index) {
  const auto &tetra = mesh.get_tetrahedron(t_index);
  const auto faces = tetra.get_faces();
  const auto &tetra_coords = tetra.get_node_coords();
  const auto &face_coords = mesh.face_coordinates.at(faces[face_index]);

  const Eigen::Vector3d e1 = face_coords.col(1) - face_coords.col(0);
  const Eigen::Vector3d e2 = face_coords.col(2) - face_coords.col(0);

  Eigen::Vector3d normal = e1.cross(e2);
  const double area_scale = normal.norm();
  normal.normalize();

  const Eigen::Vector3d tetra_center =
      (tetra_coords.col(0) + tetra_coords.col(1) + tetra_coords.col(2) +
       tetra_coords.col(3)) /
      4.0;
  const Eigen::Vector3d face_center =
      (face_coords.col(0) + face_coords.col(1) + face_coords.col(2)) / 3.0;

  if (normal.dot(face_center - tetra_center) < 0) {
    normal *= -1.0;
  }

  const Eigen::Vector3d x0_e = tetra_coords.col(0);
  Eigen::Matrix<double, 6, 6> expected = Eigen::Matrix<double, 6, 6>::Zero();

  for (size_t i = 0; i < 6; ++i) {
    for (size_t j = 0; j < 6; ++j) {
      for (size_t k = 0; k < 3; ++k) {
        const double r = manager.surface_integration_points(0, k);
        const double s = manager.surface_integration_points(1, k);
        const double w = manager.surface_integration_weights[k];

        const Eigen::Vector3d x_phys = face_coords.col(0) + r * e1 + s * e2;
        const Eigen::Vector3d xi_e =
            manager.jacobian_decomp.at(t_index).solve(x_phys - x0_e);

        const Eigen::Vector3d Ne_phys_i =
            manager.jacobian_T_decomp.at(t_index).solve(
                ShapeFunctions[i](xi_e));
        const Eigen::Vector3d Ne_phys_j =
            manager.jacobian_T_decomp.at(t_index).solve(
                ShapeFunctions[j](xi_e));

        const double integrand =
            Ne_phys_i.dot(normal.cross(normal.cross(Ne_phys_j)));
        expected(i, j) += integrand * area_scale * w;
      }
    }
  }

  return expected;
}

} // namespace

TEST(NedelecBasis, ReferenceFunctionsAreDualToTheirOrientedEdges) {
  for (size_t basis = 0; basis < kNedelecEdges.size(); ++basis) {
    for (size_t edge = 0; edge < kNedelecEdges.size(); ++edge) {
      const auto [start, end] = kNedelecEdges.at(edge);
      const double expected = basis == edge ? 1.0 : 0.0;
      EXPECT_NEAR(reference_edge_dof(basis, start, end), expected, kTol)
          << "basis " << basis << " on oriented edge " << start << " -> "
          << end;
    }
  }
}

class MatrixManagerFixture : public ::testing::Test {
protected:
  std::unique_ptr<Mesh> mesh;
  std::unique_ptr<MatrixManager> manager;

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
  }

  void TearDown() override {
    manager.reset();
    mesh.reset();
    gmsh::finalize();
  }
};

TEST_F(MatrixManagerFixture, BoundaryFMatrixUsesFullSurfaceJacobianScale) {
  for (size_t t_index = 0; t_index < mesh->get_n_elements(); ++t_index) {
    const auto faces = mesh->get_tetrahedron(t_index).get_faces();
    const auto neighbors = mesh->get_tetrahedron(t_index).get_neighbors();

    for (size_t face_index = 0; face_index < faces.size(); ++face_index) {
      if (neighbors[face_index] != -1) {
        continue;
      }

      const int group = mesh->face_physical_group.at(faces[face_index]);
      if (group != mesh->ABCI && group != mesh->ABCO) {
        continue;
      }

      const Eigen::Matrix<double, 6, 6> expected =
          expected_boundary_f_matrix(*mesh, *manager, t_index, face_index);
      const Eigen::Matrix<double, 6, 6> actual =
          manager->F.at(t_index).at(face_index);

      for (int row = 0; row < actual.rows(); ++row) {
        for (int col = 0; col < actual.cols(); ++col) {
          EXPECT_NEAR(actual(row, col), expected(row, col), kTol)
              << "F matrix entry mismatch at row " << row << ", col " << col;
        }
      }
      return;
    }
  }

  FAIL() << "No ABC boundary face found in test mesh";
}

TEST_F(MatrixManagerFixture, PhysicalNedelecBasisReproducesConstantFields) {
  const Eigen::Vector3d field{0.7, -1.3, 2.1};

  for (size_t t_index = 0; t_index < mesh->get_n_elements(); ++t_index) {
    const auto &coords = mesh->get_tetrahedron(t_index).get_node_coords();
    const Eigen::Vector<double, 6> coefficients =
        constant_field_edge_coefficients(coords, field);

    for (int q = 0; q < manager->volumetric_integration_points.cols(); ++q) {
      const Eigen::Vector3d xi = manager->volumetric_integration_points.col(q);
      const Eigen::Vector3d physical_point =
          coords.col(0) + manager->jacobian.at(t_index) * xi;

      const Eigen::Vector3d reconstructed = evaluate_physical_nedelec_field(
          *mesh, *manager, t_index, coefficients, physical_point);

      EXPECT_NEAR((reconstructed - field).norm(), 0.0, 1.0e-10)
          << "Constant field reconstruction failed for tet " << t_index
          << " at quadrature point " << q;
    }
  }
}

TEST_F(MatrixManagerFixture, PhysicalNedelecBasisIsConsistentAcrossSharedFaces) {
  const Eigen::Vector3d field{0.2, 0.5, -0.4};

  for (size_t t_index = 0; t_index < mesh->get_n_elements(); ++t_index) {
    const auto faces = mesh->get_tetrahedron(t_index).get_faces();
    const auto neighbors = mesh->get_tetrahedron(t_index).get_neighbors();

    for (size_t face_index = 0; face_index < faces.size(); ++face_index) {
      if (neighbors[face_index] == -1 ||
          t_index > static_cast<size_t>(neighbors[face_index])) {
        continue;
      }

      const size_t neighbor_index = static_cast<size_t>(neighbors[face_index]);
      const auto &left_coords = mesh->get_tetrahedron(t_index).get_node_coords();
      const auto &right_coords =
          mesh->get_tetrahedron(neighbor_index).get_node_coords();
      const Eigen::Vector<double, 6> left_coefficients =
          constant_field_edge_coefficients(left_coords, field);
      const Eigen::Vector<double, 6> right_coefficients =
          constant_field_edge_coefficients(right_coords, field);

      const auto &face_coords = mesh->face_coordinates.at(faces[face_index]);
      const Eigen::Vector3d physical_point =
          (face_coords.col(0) + face_coords.col(1) + face_coords.col(2)) / 3.0;

      const Eigen::Vector3d left = evaluate_physical_nedelec_field(
          *mesh, *manager, t_index, left_coefficients, physical_point);
      const Eigen::Vector3d right = evaluate_physical_nedelec_field(
          *mesh, *manager, neighbor_index, right_coefficients, physical_point);

      EXPECT_NEAR((left - right).norm(), 0.0, 1.0e-10)
          << "Constant field mismatch across face " << faces[face_index]
          << " between tets " << t_index << " and " << neighbor_index;
    }
  }
}

TEST_F(MatrixManagerFixture, BoundaryFMatrixIsNegativeSemidefinite) {
  for (size_t t_index = 0; t_index < mesh->get_n_elements(); ++t_index) {
    const auto faces = mesh->get_tetrahedron(t_index).get_faces();
    const auto neighbors = mesh->get_tetrahedron(t_index).get_neighbors();

    for (size_t face_index = 0; face_index < faces.size(); ++face_index) {
      if (neighbors[face_index] != -1) {
        continue;
      }

      const int group = mesh->face_physical_group.at(faces[face_index]);
      if (group != mesh->ABCI && group != mesh->ABCO) {
        continue;
      }

      const auto &F = manager->F.at(t_index).at(face_index);
      Eigen::SelfAdjointEigenSolver<Eigen::Matrix<double, 6, 6>> eig(
          0.5 * (F + F.transpose()));
      ASSERT_EQ(eig.info(), Eigen::Success);
      EXPECT_LE(eig.eigenvalues().maxCoeff(), kTol)
          << "Boundary F matrix must be negative semidefinite";
      return;
    }
  }

  FAIL() << "No ABC boundary face found in test mesh";
}

TEST_F(MatrixManagerFixture, ElectricMassMatricesAreWellConditioned) {
  for (size_t t_index = 0; t_index < mesh->get_n_elements(); ++t_index) {
    const auto &T_eps = manager->T_eps.at(t_index);
    Eigen::SelfAdjointEigenSolver<Eigen::Matrix<double, 6, 6>> eig(
        0.5 * (T_eps + T_eps.transpose()));
    ASSERT_EQ(eig.info(), Eigen::Success);

    const double min_ev = eig.eigenvalues().minCoeff();
    const double max_ev = eig.eigenvalues().maxCoeff();
    ASSERT_GT(min_ev, 0.0) << "T_eps is not positive definite for tet "
                           << t_index;
    EXPECT_LT(max_ev / min_ev, 1.0e12)
        << "T_eps is badly conditioned for tet " << t_index;
  }
}

TEST_F(MatrixManagerFixture, VolumetricQuadraturePointsAreInsideReferenceTet) {
  for (int q = 0; q < manager->volumetric_integration_points.cols(); ++q) {
    const Eigen::Vector3d p = manager->volumetric_integration_points.col(q);
    EXPECT_GT(p.minCoeff(), 0.0);
    EXPECT_LT(p.sum(), 1.0);
  }

  for (int i = 0; i < manager->volumetric_integration_points.cols(); ++i) {
    for (int j = i + 1; j < manager->volumetric_integration_points.cols();
         ++j) {
      EXPECT_GT((manager->volumetric_integration_points.col(i) -
                 manager->volumetric_integration_points.col(j))
                    .norm(),
                1.0e-6);
    }
  }
}

TEST_F(MatrixManagerFixture, CurlTransformUsesSignedJacobianDeterminant) {
  bool found_negative = false;
  for (size_t t_index = 0; t_index < mesh->get_n_elements(); ++t_index) {
    const auto &coords = mesh->get_tetrahedron(t_index).get_node_coords();
    Eigen::Matrix<double, 3, 3> jac{};
    jac << coords.col(1) - coords.col(0), coords.col(2) - coords.col(0),
        coords.col(3) - coords.col(0);

    const double signed_det = jac.determinant();
    found_negative = found_negative || signed_det < 0.0;
    EXPECT_NEAR(manager->jacobian_signed_det.at(t_index), signed_det,
                std::abs(signed_det) * 1.0e-12);

    const Eigen::Vector3d r = manager->volumetric_integration_points.col(0);
    const Eigen::Vector3d expected_curl =
        (jac * CurlShapeFunctions[0](r)) / signed_det;
    const Eigen::Vector3d actual_curl =
        (manager->jacobian.at(t_index) * CurlShapeFunctions[0](r)) /
        manager->jacobian_signed_det.at(t_index);

    EXPECT_NEAR((actual_curl - expected_curl).norm(), 0.0, kTol)
        << "Curl transform must preserve the sign of det(J) for tet "
        << t_index;
  }

  if (!found_negative) {
    SUCCEED() << "Test mesh has no negatively oriented tetrahedra";
  }
}
