#pragma once
#include <Eigen/Dense>
#include <array>

using ShapePtr = Eigen::Vector3d (*)(const Eigen::Ref<const Eigen::Vector3d> &);

Eigen::Vector3d sf1(const Eigen::Ref<const Eigen::Vector3d> &v);
Eigen::Vector3d sf2(const Eigen::Ref<const Eigen::Vector3d> &v);
Eigen::Vector3d sf3(const Eigen::Ref<const Eigen::Vector3d> &v);
Eigen::Vector3d sf4(const Eigen::Ref<const Eigen::Vector3d> &v);
Eigen::Vector3d sf5(const Eigen::Ref<const Eigen::Vector3d> &v);
Eigen::Vector3d sf6(const Eigen::Ref<const Eigen::Vector3d> &v);
Eigen::Vector3d curl_sf1(const Eigen::Ref<const Eigen::Vector3d> &v);
Eigen::Vector3d curl_sf2(const Eigen::Ref<const Eigen::Vector3d> &v);
Eigen::Vector3d curl_sf3(const Eigen::Ref<const Eigen::Vector3d> &v);
Eigen::Vector3d curl_sf4(const Eigen::Ref<const Eigen::Vector3d> &v);
Eigen::Vector3d curl_sf5(const Eigen::Ref<const Eigen::Vector3d> &v);
Eigen::Vector3d curl_sf6(const Eigen::Ref<const Eigen::Vector3d> &v);

extern const std::array<ShapePtr, 6> ShapeFunctions;
extern const std::array<ShapePtr, 6> CurlShapeFunctions;
