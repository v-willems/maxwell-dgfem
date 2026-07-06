#pragma once

#include <Eigen/Dense>
#include <string>
#include <tetrahedron.h>
#include <trikeyhash.h>
#include <unordered_map>
#include <vector>

class Mesh {
private:
  // Tetrahedra aren't ordered by their tag, but by the index of the vector
  std::vector<Tetrahedron> tetrahedra;

  size_t n_elem;

  // Bounding box of the mesh
  double smallest_edge_len;

public:
  double xmin, xmax, ymin, ymax, zmin, zmax;
  // Use this map to map from a tetrahedron tag to index of tetrahedra
  std::unordered_map<size_t, int> tag_index_map;
  std::unordered_map<size_t, int> face_physical_group;
  // Accessed by tag of the face.
  std::unordered_map<size_t, Eigen::Matrix<double, 3, 3>> face_coordinates{};

  Mesh();
  void build(const std::string &file);
  const Tetrahedron &get_tetrahedron(size_t index) const;
  size_t get_n_elements() const;
  double get_smallest_edge_len() const;
  // Iotas for the boundary conditions
  int ABCI{-1};
  int ABCO{-1};
  int Dirichlet{-1};
  std::vector<size_t> tetra_tags;
};
