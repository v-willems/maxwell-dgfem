#include "tetrahedron.h"

Tetrahedron::Tetrahedron(size_t tag, int index, Eigen::Matrix<double, 3, 4> nc,
                         std::array<size_t, 4> node_tags)
    : node_coordinates(std::move(nc)), node_tags(node_tags), tag(tag),
      index(index) {
  this->faces = std::array<size_t, 4>{0, 0, 0, 0};
  this->neighbors = std::vector<int>{};
}

void Tetrahedron::set_faces(const size_t f1, const size_t f2, const size_t f3,
                            const size_t f4) {
  this->faces[0] = f1;
  this->faces[1] = f2;
  this->faces[2] = f3;
  this->faces[3] = f4;
}

std::array<size_t, 4> Tetrahedron::get_faces() const { return this->faces; };

void Tetrahedron::add_neighbor(const int neighbor_tag) {
  this->neighbors.push_back(neighbor_tag);
}
std::vector<int> Tetrahedron::get_neighbors() const { return this->neighbors; };

const Eigen::Matrix<double, 3, 4> &Tetrahedron::get_node_coords() const {
  return this->node_coordinates;
}

const std::array<size_t, 4> &Tetrahedron::get_node_tags() const {
  return this->node_tags;
}
