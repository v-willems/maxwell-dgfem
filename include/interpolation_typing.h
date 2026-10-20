#include <Eigen/Dense>
#include <vector>
using Interpolation = Eigen::Vector<double, 6>;
using InterpolationVector =
    std::vector<Interpolation, Eigen::aligned_allocator<Interpolation>>;
