#include "mesh.h"
#include "tetrahedron.h"
#include "tqdm.hpp"
#include <Eigen/Dense>
#include <array>
#include <algorithm>
#include <gmsh.h>
#include <iostream>
#include <limits>
#include <map>
#include <stdexcept>
#include <unordered_map>
#include <vector>

namespace {
std::array<size_t, 3> canonical_face_key(size_t n1, size_t n2, size_t n3) {
  std::array<size_t, 3> key = {n1, n2, n3};
  std::sort(key.begin(), key.end());
  return key;
}
} // namespace

Mesh::Mesh() {
  this->tetrahedra = std::vector<Tetrahedron>{};
  this->tag_index_map = std::unordered_map<size_t, int>{};
  this->face_physical_group = std::unordered_map<size_t, int>{};
  this->smallest_edge_len = std::numeric_limits<double>::infinity();
  this->face_coordinates =
      std::unordered_map<size_t, Eigen::Matrix<double, 3, 3>>{};
  this->n_elem = 0;
  this->xmin = 0;
  this->ymin = 0;
  this->zmin = 0;
  this->xmax = 0;
  this->ymax = 0;
  this->zmax = 0;
  this->ABCI = -1;
  this->ABCO = -1;
  this->Dirichlet = -1;
};

void Mesh::build(const std::string &file) {
  gmsh::open(file);
  gmsh::model::getBoundingBox(-1, -1, this->xmin, this->ymin, this->zmin,
                              this->xmax, this->ymax, this->zmax);
  gmsh::model::mesh::createEdges();
  gmsh::model::mesh::createFaces();

  std::cout << "Opened file" << file << "with dimensions:\n";
  std::cout << "\txmin: " << this->xmin << " xmax: " << this->xmax << "\n";
  std::cout << "\tymin: " << this->ymin << " ymax: " << this->ymax << "\n";
  std::cout << "\tzmin: " << this->zmin << " zmax: " << this->zmax << std::endl;

  std::vector<size_t> node_tags{};
  std::vector<double> node_coords{};
  std::vector<double> throwaway{};
  gmsh::model::mesh::getNodes(node_tags, node_coords, throwaway, -1, -1, true,
                              false);

  std::unordered_map<size_t, Eigen::Vector3d> node_dict{};
  for (size_t i = 0; i < node_tags.size(); i++) {
    const auto &tag = node_tags[i];
    node_dict[tag] = Eigen::Vector3d{node_coords[i * 3], node_coords[i * 3 + 1],
                                     node_coords[i * 3 + 2]};
  }

  const int tetrahedron_type =
      gmsh::model::mesh::getElementType("tetrahedron", 1);

  std::vector<size_t> tetrahedron_nodes{};
  gmsh::model::mesh::getElementsByType(tetrahedron_type, this->tetra_tags,
                                       tetrahedron_nodes);

  this->n_elem = this->tetra_tags.size();

  // Build tetrahedra
  this->tetrahedra.reserve(this->tetra_tags.size());
  std::cout << "Creating tetahedra...\n";
  for (int i : tq::trange(this->tetra_tags.size())) {
    const size_t n1 = tetrahedron_nodes[i * 4];
    const size_t n2 = tetrahedron_nodes[i * 4 + 1];
    const size_t n3 = tetrahedron_nodes[i * 4 + 2];
    const size_t n4 = tetrahedron_nodes[i * 4 + 3];

    Eigen::Matrix<double, 3, 4> m{};
    m.col(0) = node_dict[n1];
    m.col(1) = node_dict[n2];
    m.col(2) = node_dict[n3];
    m.col(3) = node_dict[n4];

    size_t tag = this->tetra_tags[i];

    this->tetrahedra.push_back(Tetrahedron{tag, i, m, {n1, n2, n3, n4}});
    this->tag_index_map.insert({tag, i});
  }
  std::cout << std::endl;

  std::vector<size_t> face_nodes{};
  gmsh::model::mesh::getElementFaceNodes(tetrahedron_type, 3, face_nodes);

  std::vector<size_t> face_tags{};
  std::vector<int> face_orientations{};
  gmsh::model::mesh::getFaces(3, face_nodes, face_tags, face_orientations);

  std::cout << "Adding face tags to tetrahedra...\n";
  // Map the face tags
  // Face_tag to tetratag
  std::multimap<size_t, size_t> face_tetra_map{};
  for (size_t i : tq::trange(this->tetrahedra.size())) {
    size_t j = i * 4;
    const size_t f1 = face_tags[j];
    const size_t f2 = face_tags[j + 1];
    const size_t f3 = face_tags[j + 2];
    const size_t f4 = face_tags[j + 3];

    this->tetrahedra.at(i).set_faces(f1, f2, f3, f4);

    size_t tetra_tag = this->tetrahedra.at(i).tag;

    face_tetra_map.emplace(f1, tetra_tag);
    face_tetra_map.emplace(f2, tetra_tag);
    face_tetra_map.emplace(f3, tetra_tag);
    face_tetra_map.emplace(f4, tetra_tag);
  }
  std::cout << "\nEstablishing neighbor relations...\n";
  for (std::size_t i : tq::trange(tetrahedra.size())) {
    auto &tet = tetrahedra[i];
    const auto &faces = tet.get_faces(); // std::array<size_t,4>

    for (std::size_t f : faces) {
      bool found = false;
      auto [it, last] = face_tetra_map.equal_range(f);
      for (; it != last; ++it) {
        std::size_t other = it->second; // value in multimap
        if (other != tet.tag) {         // or tet.get_tag()
          if (found) {
            std::cout << "Face with more than one neighbor pair\n";
          }
          tet.add_neighbor(tag_index_map.at(other));
          found = true;
        }
      }
      if (!found) {
        tet.add_neighbor(-1);
      }
    }
  }

  std::cout << "\nAssigning physical groups to faces...\n";
  std::unordered_map<std::array<size_t, 3>, size_t, TriKeyHashFNV1>
      node_face_map{};
  // First we map the node triples to faces.
  for (size_t i : tq::trange(face_tags.size())) {
    size_t n1 = face_nodes.at(i * 3);
    size_t n2 = face_nodes.at(i * 3 + 1);
    size_t n3 = face_nodes.at(i * 3 + 2);
    std::array<size_t, 3> key = canonical_face_key(n1, n2, n3);
    node_face_map.insert({key, face_tags.at(i)});

    Eigen::Matrix<double, 3, 3> coords{};
    coords.col(0) = node_dict[n1];
    coords.col(1) = node_dict[n2];
    coords.col(2) = node_dict[n3];

    this->face_coordinates.insert({face_tags[i], coords});
    // We have to insert a 0 value here, as not all faces will be queried later
    this->face_physical_group.insert({face_tags[i], 0});
  }

  std::cout << "\nListing all physical groups, matching iotas...\n";
  std::vector<std::pair<int, int>> all_phys_groups{};
  gmsh::model::getPhysicalGroups(all_phys_groups);
  for (const auto &[dim, tag] : all_phys_groups) {
    if (dim != 2) {
      continue;
    }
    std::string name{};
    gmsh::model::getPhysicalName(dim, tag, name);
    if (name == "ABCI") {
      this->ABCI = tag;
    }
    if (name == "ABCO") {
      this->ABCO = tag;
    }
    if (name == "Dirichlet") {
      this->Dirichlet = tag;
    }
  }
  if (this->ABCI == -1 || this->ABCO == -1 || this->Dirichlet == -1) {
    throw std::runtime_error(
        "Mesh is missing required physical surface groups: ABCI, ABCO, "
        "Dirichlet");
  }
  std::cout << "\tABCI: " << this->ABCI << "\n\tABCO: " << this->ABCO
            << "\n\tDirichlet: " << this->Dirichlet << "\n";

  // Then we iterate over the surface triangles and assign the physical
  // group to the face.
  std::vector<std::pair<int, int>> surfaces{};
  gmsh::model::getEntities(surfaces, 2);
  const int triangle_type = gmsh::model::mesh::getElementType("triangle", 1);

  std::vector<std::size_t> t_tags{}, nt_tags{};
  gmsh::model::mesh::getElementsByType(triangle_type, t_tags, nt_tags);
  std::cout << "\nTriangle tag count: " << t_tags.size()
            << " Face tag count: " << face_coordinates.size() << std::endl;

  for (const auto &entity : surfaces) {
    const int surface_tag = entity.second;
    std::vector<int> physical_groups{};
    gmsh::model::getPhysicalGroupsForEntity(2, surface_tag, physical_groups);

    // We only allow one physical group per surface.
    if (physical_groups.size() > 1) {
      std::cout << "found surface with more than one physical group.\n";
    }

    if (physical_groups.empty()) {
      throw std::runtime_error(
          "Surface entity is missing a physical group assignment");
    }

    size_t physical_group = physical_groups.at(0);
    std::vector<int> types;
    std::vector<std::vector<size_t>> elemTags, elemNodes;
    gmsh::model::mesh::getElements(types, elemTags, elemNodes, 2, surface_tag);

    // We now iterate over the triangle nodes and assign the physical group
    // to the faces
    for (size_t k = 0; k < types.size(); k++) {
      if (types[k] != triangle_type)
        continue;

      const auto &triangle_nodes = elemNodes[k];

      for (size_t i = 0; i < elemTags[k].size(); i++) {

        std::array<size_t, 3> key =
            canonical_face_key(triangle_nodes.at(i * 3),
                               triangle_nodes.at(i * 3 + 1),
                               triangle_nodes.at(i * 3 + 2));
        auto it = node_face_map.find(key);
        if (it == node_face_map.end()) {
          // either ignore, or better:
          // throw std::runtime_error("Triangle nodes do not match any face");
          continue;
        }
        size_t f = it->second;
        this->face_physical_group.insert_or_assign(f, physical_group);
      }
    }
  }

  std::cout << "\nFinding smallest edge...\n";
  std::vector<size_t> edge_tags{};
  std::vector<size_t> edge_nodes{};
  gmsh::model::mesh::getAllEdges(edge_tags, edge_nodes);

  for (size_t i : tq::trange(edge_tags.size())) {
    size_t n1 = edge_nodes[i * 2];
    size_t n2 = edge_nodes[i * 2 + 1];
    double diff = (node_dict[n2] - node_dict[n1]).norm();

    if (diff < this->smallest_edge_len) {
      this->smallest_edge_len = diff;
    }
  }
  std::cout << "\nSmallest edge length: " << this->smallest_edge_len << "\n";
}

const Tetrahedron &Mesh::get_tetrahedron(size_t index) const {
  return this->tetrahedra.at(index);
}

size_t Mesh::get_n_elements() const { return this->n_elem; }

double Mesh::get_smallest_edge_len() const { return this->smallest_edge_len; }
