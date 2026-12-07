#pragma once
#include "state_view.h"
#include <Eigen/Dense>
#include <vector>

struct EvaluatedFields {
  std::vector<Eigen::Vector3d> E;
  std::vector<Eigen::Vector3d> H;
};
class FieldEvaluator {
public:
  virtual ~FieldEvaluator() = default;
  virtual EvaluatedFields evaluate(StateView) = 0;
};
