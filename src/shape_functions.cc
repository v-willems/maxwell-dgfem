#include "shape_functions.h"
#include <tuple>

Eigen::Vector3d sf1(const Eigen::Ref<const Eigen::Vector3d> &v) {
  return Eigen::Vector3d(0.0f, -v.z(), v.y());
}
Eigen::Vector3d sf2(const Eigen::Ref<const Eigen::Vector3d> &v) {
  return Eigen::Vector3d(-v.z(), 0.0f, v.x());
}
Eigen::Vector3d sf3(const Eigen::Ref<const Eigen::Vector3d> &v) {
  return Eigen::Vector3d(-v.y(), v.x(), 0.0f);
}
Eigen::Vector3d sf4(const Eigen::Ref<const Eigen::Vector3d> &v) {
  return Eigen::Vector3d(v.z(), v.z(), 1.0f - v.x() - v.y());
}
Eigen::Vector3d sf5(const Eigen::Ref<const Eigen::Vector3d> &v) {
  return Eigen::Vector3d(v.y(), 1.0f - v.x() - v.z(), v.y());
}
Eigen::Vector3d sf6(const Eigen::Ref<const Eigen::Vector3d> &v) {
  return Eigen::Vector3d(1.0f - v.y() - v.z(), v.x(), v.x());
}

Eigen::Vector3d curl_sf1(const Eigen::Ref<const Eigen::Vector3d> &) {
  return Eigen::Vector3d(2.0f, 0.0f, 0.0f);
}
Eigen::Vector3d curl_sf2(const Eigen::Ref<const Eigen::Vector3d> &) {
  return Eigen::Vector3d(0.0f, -2.0f, 0.0f);
}
Eigen::Vector3d curl_sf3(const Eigen::Ref<const Eigen::Vector3d> &) {
  return Eigen::Vector3d(0.0f, 0.0f, 2.0f);
}
Eigen::Vector3d curl_sf4(const Eigen::Ref<const Eigen::Vector3d> &) {
  return Eigen::Vector3d(-2.0f, 2.0f, 0.0f);
}
Eigen::Vector3d curl_sf5(const Eigen::Ref<const Eigen::Vector3d> &) {
  return Eigen::Vector3d(2.0f, 0.0f, -2.0f);
}
Eigen::Vector3d curl_sf6(const Eigen::Ref<const Eigen::Vector3d> &) {
  return Eigen::Vector3d(0.0f, -2.0f, 2.0f);
}

const std::array<ShapePtr, 6> ShapeFunctions{&sf1, &sf2, &sf3,
                                             &sf4, &sf5, &sf6};
const std::array<ShapePtr, 6> CurlShapeFunctions{
    &curl_sf1, &curl_sf2, &curl_sf3, &curl_sf4, &curl_sf5, &curl_sf6};
