#pragma once

#include <Eigen/Dense>
#include <array>
#include <vector>

class Tetrahedron {
private:
  // Contain the indices of the neighbors
  // Contains the indices of the tetrahedrons faces
  Eigen::Matrix<double, 3, 4> node_coordinates;
  std::array<size_t, 4> node_tags;
  std::vector<int> neighbors;  // By index in tetra-vector.
                               // If there is no neighbor, tag is -1
  std::array<size_t, 4> faces; // By gmsh tag of face
  // Contains the gmsh tag

public:
  size_t tag; // gmsh tag
  int index;  // tetra-vector index

  Tetrahedron(size_t tag, int index, Eigen::Matrix<double, 3, 4> nc,
              std::array<size_t, 4> node_tags);

  Eigen::Matrix<double, 3, 3> compute_jacobian();

  void add_neighbor(int neighbor_tag);
  std::vector<int> get_neighbors() const;
  void set_faces(const size_t f1, const size_t f2, const size_t f3,
                 const size_t f4);
  std::array<size_t, 4> get_faces() const;

  const Eigen::Matrix<double, 3, 4> &get_node_coords() const;
  const std::array<size_t, 4> &get_node_tags() const;
};
