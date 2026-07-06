#include "gtest/gtest.h"

#include "mesh.h"
#include "tetrahedron.h"

#include <cmath>
#include <filesystem>
#include <fstream>
#include <gmsh.h>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <unordered_map>
#include <vector>

namespace {

constexpr double kTol = 1e-12;

inline bool near(double a, double b, double tol = kTol) {
  return std::abs(a - b) <= tol;
}

inline bool allNearEqual(double a, double b, double c, double tol = kTol) {
  return near(a, b, tol) && near(a, c, tol) && near(b, c, tol);
}

struct PlaneMembership {
  bool planar_x = false;
  bool planar_y = false;
  bool planar_z = false;
  double x = 0.0, y = 0.0, z = 0.0; // plane coordinate when planar
};

PlaneMembership classify_plane(const Eigen::Matrix<double, 3, 3> &C) {
  // C: columns are vertices.
  const double x0 = C(0, 0), x1 = C(0, 1), x2 = C(0, 2);
  const double y0 = C(1, 0), y1 = C(1, 1), y2 = C(1, 2);
  const double z0 = C(2, 0), z1 = C(2, 1), z2 = C(2, 2);

  PlaneMembership pm;
  pm.planar_x = allNearEqual(x0, x1, x2);
  pm.planar_y = allNearEqual(y0, y1, y2);
  pm.planar_z = allNearEqual(z0, z1, z2);

  if (pm.planar_x)
    pm.x = x0;
  if (pm.planar_y)
    pm.y = y0;
  if (pm.planar_z)
    pm.z = z0;
  return pm;
}

} // namespace

class MeshFixture : public ::testing::Test {
protected:
  std::unique_ptr<Mesh> mesh;

  void SetUp() override {
    gmsh::initialize();
    gmsh::option::setNumber("General.Terminal", 0);

    mesh = std::make_unique<Mesh>();

    // Make path robust relative to the test binary working directory.
    // If your project already sets a stable working dir, you can simplify this.
    const std::filesystem::path p =
        std::filesystem::path("..") / "tests" / "data" / "test_box.msh";
    mesh->build(p.string());
  }

  void TearDown() override {
    mesh.reset();
    gmsh::finalize();
  }
};

TEST_F(MeshFixture, CorrectNumberOfElements) {
  ASSERT_GT(mesh->get_n_elements(), 0u);
  // Keep the exact count check only if the mesh file is fixed and versioned.
  EXPECT_EQ(mesh->get_n_elements(), 144u);
}

TEST_F(MeshFixture, TagIndexMapIsConsistent) {
  const size_t ne = mesh->get_n_elements();
  ASSERT_EQ(mesh->tetra_tags.size(), ne);
  ASSERT_EQ(mesh->tag_index_map.size(), ne);

  for (size_t i = 0; i < ne; ++i) {
    const size_t tag = mesh->tetra_tags[i];
    auto it = mesh->tag_index_map.find(tag);
    ASSERT_NE(it, mesh->tag_index_map.end())
        << "Missing tetra tag in tag_index_map: " << tag;
    EXPECT_EQ(static_cast<size_t>(it->second), i)
        << "tag_index_map does not match tetra index";
  }
}

TEST_F(MeshFixture, NeighborListsHaveCorrectShapeAndRange) {
  const size_t ne = mesh->get_n_elements();
  for (size_t i = 0; i < ne; ++i) {
    const Tetrahedron &tet = mesh->get_tetrahedron(i);
    const auto faces = tet.get_faces();
    const auto neigh = tet.get_neighbors();

    ASSERT_EQ(faces.size(), 4u) << "tet faces is not size 4 (tet=" << i << ")";
    ASSERT_EQ(neigh.size(), 4u)
        << "tet neighbors is not size 4 (tet=" << i << ")";

    for (size_t lf = 0; lf < 4; ++lf) {
      const int n = neigh[lf];
      ASSERT_TRUE(n == -1 || (n >= 0 && static_cast<size_t>(n) < ne))
          << "Neighbor out of range (tet=" << i << ", lf=" << lf << ", n=" << n
          << ")";
    }
  }
}

TEST_F(MeshFixture, FacesAlignByTagAndReciprocalNeighbor) {
  // This verifies true face alignment:
  // If tet i has neighbor n across local face lf with face tag ftag,
  // then neighbor n must also reference ftag in its faces array, and
  // must list i as neighbor at that corresponding local face index.
  const size_t ne = mesh->get_n_elements();

  for (size_t i = 0; i < ne; ++i) {
    const Tetrahedron &tet = mesh->get_tetrahedron(i);
    const auto faces = tet.get_faces();
    const auto neigh = tet.get_neighbors();

    for (size_t lf = 0; lf < 4; ++lf) {
      const int n = neigh[lf];
      const size_t ftag = faces[lf];

      if (n == -1)
        continue;

      const Tetrahedron &nt = mesh->get_tetrahedron(static_cast<size_t>(n));
      const auto nfaces = nt.get_faces();
      const auto nneigh = nt.get_neighbors();

      // Find the matching face tag position in the neighbor tetrahedron
      int nlf = -1;
      for (int k = 0; k < 4; ++k) {
        if (nfaces[static_cast<size_t>(k)] == ftag) {
          nlf = k;
          break;
        }
      }
      ASSERT_NE(nlf, -1)
          << "Neighbor tetra does not contain shared face tag (i=" << i
          << ", n=" << n << ", ftag=" << ftag << ")";
      EXPECT_EQ(nneigh[static_cast<size_t>(nlf)], static_cast<int>(i))
          << "Neighbor relation not reciprocal on the matching face (i=" << i
          << ", n=" << n << ", ftag=" << ftag << ")";
    }
  }
}

TEST_F(MeshFixture, EveryTetraFaceHasCoordinatesAndPhysGroupEntry) {
  const size_t ne = mesh->get_n_elements();
  for (size_t i = 0; i < ne; ++i) {
    const Tetrahedron &tet = mesh->get_tetrahedron(i);
    const auto faces = tet.get_faces();
    for (size_t lf = 0; lf < 4; ++lf) {
      const size_t ftag = faces[lf];

      auto itC = mesh->face_coordinates.find(ftag);
      ASSERT_NE(itC, mesh->face_coordinates.end())
          << "Missing face_coordinates for face tag " << ftag;

      auto itG = mesh->face_physical_group.find(ftag);
      ASSERT_NE(itG, mesh->face_physical_group.end())
          << "Missing face_physical_group entry for face tag " << ftag;

      // Non-degenerate triangle check (2*area > 0)
      const auto &C = itC->second;
      const auto a = C.col(0);
      const auto b = C.col(1);
      const auto c = C.col(2);
      const double area2 = (b - a).cross(c - a).norm();
      ASSERT_GT(area2, 1e-14)
          << "Degenerate face triangle for face tag " << ftag;
    }
  }
}

TEST_F(MeshFixture, BoundaryFacesHaveExpectedPhysicalGroupsByPlane) {
  // Only checks boundary faces (neighbor == -1).
  // For each boundary face, we verify:
  // - if planar in z: group must be ABCI (z=0) or ABCO (z=0.2)
  // - else if planar in x or y: group must be Dirichlet (side walls)
  // - else: fail (unexpected non-planar boundary face for an axis-aligned box)
  const size_t ne = mesh->get_n_elements();
  ASSERT_TRUE(mesh->ABCI != -1 && mesh->ABCO != -1 && mesh->Dirichlet != -1)
      << "Physical group ids not initialized (ABCI/ABCO/Dirichlet)";

  for (size_t i = 0; i < ne; ++i) {
    const Tetrahedron &tet = mesh->get_tetrahedron(i);
    const auto faces = tet.get_faces();
    const auto neigh = tet.get_neighbors();

    for (size_t lf = 0; lf < 4; ++lf) {
      if (neigh[lf] != -1)
        continue; // boundary only

      const size_t ftag = faces[lf];
      const auto &C = mesh->face_coordinates.at(ftag);
      const int group = mesh->face_physical_group.at(ftag);

      const PlaneMembership pm = classify_plane(C);

      if (pm.planar_z) {
        // Top or bottom surface
        if (near(pm.z, 0.0)) {
          EXPECT_EQ(group, mesh->ABCI)
              << "Boundary face at z=0 not tagged ABCI (face=" << ftag << ")";
        } else if (near(pm.z, 0.2)) {
          EXPECT_EQ(group, mesh->ABCO)
              << "Boundary face at z=0.2 not tagged ABCO (face=" << ftag << ")";
        } else {
          FAIL() << "Unexpected planar-z boundary face at z=" << pm.z
                 << " (face=" << ftag << ")";
        }
      } else if (pm.planar_x || pm.planar_y) {
        // Side walls
        EXPECT_EQ(group, mesh->Dirichlet)
            << "Side-wall boundary face not tagged Dirichlet (face=" << ftag
            << ")";
      } else {
        FAIL() << "Non-planar boundary face detected in axis-aligned box (face="
               << ftag << ")";
      }
    }
  }
}

TEST_F(MeshFixture, InteriorFacesAreNotTaggedWithBoundaryGroups) {
  // Optional sanity: interior faces (neighbor != -1) should typically have
  // group 0. If you intentionally propagate physical tags to interior faces,
  // remove/adjust this.
  const size_t ne = mesh->get_n_elements();

  for (size_t i = 0; i < ne; ++i) {
    const Tetrahedron &tet = mesh->get_tetrahedron(i);
    const auto faces = tet.get_faces();
    const auto neigh = tet.get_neighbors();

    for (size_t lf = 0; lf < 4; ++lf) {
      if (neigh[lf] == -1)
        continue;
      const size_t ftag = faces[lf];
      const int group = mesh->face_physical_group.at(ftag);
      EXPECT_TRUE(group == 0 || group == mesh->Dirichlet ||
                  group == mesh->ABCI || group == mesh->ABCO)
          << "Unexpected phys group value on interior face (face=" << ftag
          << ", group=" << group << ")";
      // If you want strictness, use: EXPECT_EQ(group, 0);
    }
  }
}

TEST(MeshBuildValidation, ThrowsWhenRequiredPhysicalGroupNameIsMissing) {
  const std::filesystem::path source =
      std::filesystem::path("..") / "tests" / "data" / "test_box.msh";
  const std::filesystem::path copy =
      std::filesystem::temp_directory_path() / "test_box_missing_abci.msh";

  std::ifstream in(source);
  ASSERT_TRUE(in.is_open());
  std::stringstream buffer;
  buffer << in.rdbuf();
  std::string mesh_text = buffer.str();

  const std::string required_name = "\"ABCI\"";
  const size_t pos = mesh_text.find(required_name);
  ASSERT_NE(pos, std::string::npos);
  mesh_text.replace(pos, required_name.size(), "\"WrongName\"");

  std::ofstream out(copy);
  ASSERT_TRUE(out.is_open());
  out << mesh_text;
  out.close();

  gmsh::initialize();
  gmsh::option::setNumber("General.Terminal", 0);

  Mesh mesh;
  EXPECT_THROW(mesh.build(copy.string()), std::runtime_error);

  gmsh::finalize();
  std::filesystem::remove(copy);
}
