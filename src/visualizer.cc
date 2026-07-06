#include "visualizer.h"
#include "gmsh.h"
#include "iostream"
#include "solver.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <unordered_map>
#include <tqdm.hpp>

namespace {
struct NodeAccumulator {
  double ez{0.0};
  double hx{0.0};
  double hy{0.0};
  size_t count{0};
};

bool append_unique_point(std::vector<Eigen::Vector3d> &points,
                         const Eigen::Vector3d &candidate) {
  constexpr double tol = 1.0e-12;
  for (const auto &point : points) {
    if ((point - candidate).norm() < tol) {
      return false;
    }
  }
  points.push_back(candidate);
  return true;
}

bool tetrahedron_z_slice_sample(const Eigen::Matrix<double, 3, 4> &coords,
                                double z, Eigen::Vector3d &sample) {
  constexpr double tol = 1.0e-12;
  constexpr std::array<std::array<int, 2>, 6> edges = {
      std::array<int, 2>{0, 1}, std::array<int, 2>{0, 2},
      std::array<int, 2>{0, 3}, std::array<int, 2>{1, 2},
      std::array<int, 2>{1, 3}, std::array<int, 2>{2, 3}};

  std::vector<Eigen::Vector3d> intersection_points{};
  for (const auto &[a, b] : edges) {
    const Eigen::Vector3d p0 = coords.col(a);
    const Eigen::Vector3d p1 = coords.col(b);
    const double d0 = p0.z() - z;
    const double d1 = p1.z() - z;

    if (std::abs(d0) < tol) {
      append_unique_point(intersection_points, p0);
    }
    if (std::abs(d1) < tol) {
      append_unique_point(intersection_points, p1);
    }
    if (d0 * d1 < 0.0) {
      const double t = (z - p0.z()) / (p1.z() - p0.z());
      append_unique_point(intersection_points, p0 + t * (p1 - p0));
    }
  }

  if (intersection_points.size() < 3) {
    return false;
  }

  sample = Eigen::Vector3d::Zero();
  for (const auto &point : intersection_points) {
    sample += point;
  }
  sample /= static_cast<double>(intersection_points.size());
  return true;
}

bool tetrahedron_z_slice_polygon(const Eigen::Matrix<double, 3, 4> &coords,
                                 double z,
                                 std::vector<Eigen::Vector3d> &polygon) {
  constexpr double tol = 1.0e-12;
  constexpr std::array<std::array<int, 2>, 6> edges = {
      std::array<int, 2>{0, 1}, std::array<int, 2>{0, 2},
      std::array<int, 2>{0, 3}, std::array<int, 2>{1, 2},
      std::array<int, 2>{1, 3}, std::array<int, 2>{2, 3}};

  polygon.clear();
  for (const auto &[a, b] : edges) {
    const Eigen::Vector3d p0 = coords.col(a);
    const Eigen::Vector3d p1 = coords.col(b);
    const double d0 = p0.z() - z;
    const double d1 = p1.z() - z;

    if (std::abs(d0) < tol) {
      append_unique_point(polygon, p0);
    }
    if (std::abs(d1) < tol) {
      append_unique_point(polygon, p1);
    }
    if (d0 * d1 < 0.0) {
      const double t = (z - p0.z()) / (p1.z() - p0.z());
      append_unique_point(polygon, p0 + t * (p1 - p0));
    }
  }

  if (polygon.size() < 3) {
    return false;
  }

  Eigen::Vector3d centroid = Eigen::Vector3d::Zero();
  for (const auto &point : polygon) {
    centroid += point;
  }
  centroid /= static_cast<double>(polygon.size());

  std::sort(polygon.begin(), polygon.end(),
            [&centroid](const Eigen::Vector3d &a, const Eigen::Vector3d &b) {
              return std::atan2(a.y() - centroid.y(), a.x() - centroid.x()) <
                     std::atan2(b.y() - centroid.y(), b.x() - centroid.x());
            });
  return true;
}
} // namespace

Visualizer::Visualizer(Solver &solver, const Mesh &mesh,
                       const std::string model_name)
    : solver(solver), mesh(mesh), model_name(model_name) {};

void Visualizer::setup() {
  const std::array<Eigen::Vector3d, 4> reference_nodes = {
      Eigen::Vector3d{0.0, 0.0, 0.0}, Eigen::Vector3d{1.0, 0.0, 0.0},
      Eigen::Vector3d{0.0, 1.0, 0.0}, Eigen::Vector3d{0.0, 0.0, 1.0}};

  // E field is correct: Ez (Index 2)
  size_t E_z_tag = gmsh::view::add("E field z (Ez)");
  // H field should be Hx and Hy, not Hz
  size_t H_x_tag = gmsh::view::add("H field x (Hx)");
  size_t H_y_tag = gmsh::view::add("H field y (Hy)");

  std::cout << "\nComputing gmsh views...\n";
  for (int epoch : tq::trange(this->solver.iterations)) {
    std::unordered_map<size_t, NodeAccumulator> node_values{};

    for (size_t t_index = 0; t_index < this->mesh.get_n_elements(); t_index++) {
      const auto &node_tags = this->mesh.get_tetrahedron(t_index).get_node_tags();

      for (size_t local_node = 0; local_node < reference_nodes.size();
           ++local_node) {
        const Eigen::Vector3d E = this->solver.get_E_value_at_reference(
            t_index, epoch, reference_nodes[local_node]);
        const Eigen::Vector3d H = this->solver.get_H_value_at_reference(
            t_index, epoch, reference_nodes[local_node]);

        auto &accumulator = node_values[node_tags[local_node]];
        accumulator.ez += E(2);
        accumulator.hx += H(0);
        accumulator.hy += H(1);
        accumulator.count += 1;
      }
    }

    std::vector<size_t> node_tags{};
    node_tags.reserve(node_values.size());
    for (const auto &[node_tag, _] : node_values) {
      node_tags.push_back(node_tag);
    }
    std::sort(node_tags.begin(), node_tags.end());

    std::vector<std::vector<double>> E_z_data{};
    std::vector<std::vector<double>> H_x_data{};
    std::vector<std::vector<double>> H_y_data{};
    E_z_data.reserve(node_tags.size());
    H_x_data.reserve(node_tags.size());
    H_y_data.reserve(node_tags.size());

    for (size_t node_tag : node_tags) {
      const auto &accumulator = node_values.at(node_tag);
      const double weight = 1.0 / static_cast<double>(accumulator.count);
      E_z_data.push_back({accumulator.ez * weight});
      H_x_data.push_back({accumulator.hx * weight});
      H_y_data.push_back({accumulator.hy * weight});
    }

    // Plot Ez
    gmsh::view::addModelData(E_z_tag, epoch, this->model_name, "NodeData",
                             node_tags, E_z_data,
                             epoch * this->solver.get_time_step(), 1);
    // Plot Hx
    gmsh::view::addModelData(H_x_tag, epoch, this->model_name, "NodeData",
                             node_tags, H_x_data,
                             epoch * this->solver.get_time_step(), 1);
    // Plot Hy
    gmsh::view::addModelData(H_y_tag, epoch, this->model_name, "NodeData",
                             node_tags, H_y_data,
                             epoch * this->solver.get_time_step(), 1);
  };

  gmsh::view::write(E_z_tag,
                    "../out/" + this->model_name + "_E_z_solution.msh");
  gmsh::view::write(H_x_tag,
                    "../out/" + this->model_name + "_H_x_solution.msh");
  gmsh::view::write(H_y_tag,
                    "../out/" + this->model_name + "_H_y_solution.msh");
  // gmsh::view::write(H_tag, "./" + this->model_name + "_H_solution.msh"); //
  // This one is not needed
};

void Visualizer::write_z_slice_csv(const std::string &path, double z,
                                   int epoch_stride) {
  if (epoch_stride < 1) {
    epoch_stride = 1;
  }

  struct SlicePoint {
    size_t t_index;
    Eigen::Vector3d x;
  };

  std::vector<SlicePoint> slice_points{};
  for (size_t t_index = 0; t_index < this->mesh.get_n_elements(); ++t_index) {
    Eigen::Vector3d sample = Eigen::Vector3d::Zero();
    if (tetrahedron_z_slice_sample(
            this->mesh.get_tetrahedron(t_index).get_node_coords(), z, sample)) {
      slice_points.push_back({t_index, sample});
    }
  }

  std::ofstream out(path);
  out << "epoch,time,x,y,z,Ez,Hx,Hy\n";

  std::cout << "\nWriting z-slice CSV at z=" << z << " with "
            << slice_points.size() << " samples per stored epoch...\n";
  for (int epoch : tq::trange(this->solver.iterations)) {
    if (epoch % epoch_stride != 0) {
      continue;
    }
    const double time = epoch * this->solver.get_time_step();
    for (const auto &point : slice_points) {
      const Eigen::Vector3d E =
          this->solver.get_E_value_at_physical(point.t_index, epoch, point.x);
      const Eigen::Vector3d H =
          this->solver.get_H_value_at_physical(point.t_index, epoch, point.x);
      out << epoch << "," << time << "," << point.x.x() << "," << point.x.y()
          << "," << point.x.z() << "," << E.z() << "," << H.x() << ","
          << H.y() << "\n";
    }
  }
}

void Visualizer::write_z_slice_gmsh(const std::string &path, double z,
                                    int epoch_stride) {
  if (epoch_stride < 1) {
    epoch_stride = 1;
  }

  struct SliceNode {
    size_t t_index;
    Eigen::Vector3d x;
  };

  std::vector<SliceNode> slice_nodes{};
  std::vector<size_t> node_tags{};
  std::vector<double> coordinates{};
  std::vector<size_t> triangle_tags{};
  std::vector<size_t> triangle_node_tags{};

  for (size_t t_index = 0; t_index < this->mesh.get_n_elements(); ++t_index) {
    std::vector<Eigen::Vector3d> polygon{};
    if (!tetrahedron_z_slice_polygon(
            this->mesh.get_tetrahedron(t_index).get_node_coords(), z, polygon)) {
      continue;
    }

    const size_t first_node_tag = node_tags.size() + 1;
    for (const auto &point : polygon) {
      const size_t node_tag = node_tags.size() + 1;
      slice_nodes.push_back({t_index, point});
      node_tags.push_back(node_tag);
      coordinates.push_back(point.x());
      coordinates.push_back(point.y());
      coordinates.push_back(point.z());
    }

    for (size_t local_node = 1; local_node + 1 < polygon.size(); ++local_node) {
      triangle_tags.push_back(triangle_tags.size() + 1);
      triangle_node_tags.push_back(first_node_tag);
      triangle_node_tags.push_back(first_node_tag + local_node);
      triangle_node_tags.push_back(first_node_tag + local_node + 1);
    }
  }

  std::vector<int> stored_epochs{};
  for (int epoch = 0; epoch < this->solver.iterations; epoch += epoch_stride) {
    stored_epochs.push_back(epoch);
  }

  std::cout << "\nWriting binary Gmsh z-slice mesh at z=" << z << " with "
            << triangle_tags.size() << " triangles, " << slice_nodes.size()
            << " nodes and " << stored_epochs.size() << " stored epochs...\n";

  const std::string slice_model = this->model_name + "_z_slice";
  gmsh::model::add(slice_model);
  const int entity = gmsh::model::addDiscreteEntity(2);
  gmsh::model::mesh::addNodes(2, entity, node_tags, coordinates);

  const int triangle_type = gmsh::model::mesh::getElementType("triangle", 1);
  gmsh::model::mesh::addElementsByType(entity, triangle_type, triangle_tags,
                                       triangle_node_tags);

  const int ez_tag = gmsh::view::add("z-slice Ez");

  for (int epoch : stored_epochs) {
    std::vector<double> ez_data{};
    ez_data.reserve(slice_nodes.size());

    for (const auto &point : slice_nodes) {
      const Eigen::Vector3d E =
          this->solver.get_E_value_at_physical(point.t_index, epoch, point.x);
      ez_data.push_back(E.z());
    }

    const double time = epoch * this->solver.get_time_step();
    gmsh::view::addHomogeneousModelData(ez_tag, epoch, slice_model, "NodeData",
                                        node_tags, ez_data, time, 1);
  }

  gmsh::option::setNumber("Mesh.Binary", 1);
  gmsh::option::setNumber("Mesh.MshFileVersion", 4.1);
  gmsh::view::write(ez_tag, path, false);
}
