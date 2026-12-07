#pragma once
#include "field_evaluator.h"
#include "matrix_manager.h"
#include "mesh.h"
#include "state_view.h"
#include <Eigen/Dense>

class CompleteFieldEvalutor : public FieldEvaluator {
private:
  MatrixManager &matrix_manager;
  Mesh &mesh_manager;
  std::vector<size_t> elements;

public:
  CompleteFieldEvalutor(MatrixManager &mm, Mesh &m)
      : matrix_manager(mm), mesh_manager(m) {};
  EvaluatedFields evaluate(StateView) override;
};
