#pragma once
#include <Eigen/Core>
#include <cstdint>

namespace force_control {
using Vector = Eigen::VectorXd;
using Matrix = Eigen::MatrixXd;
using Vec3 = Eigen::Vector3d;
using Vec6 = Eigen::Matrix<double, 6, 1>;
using Time = std::int64_t; // Monotonic nanoseconds, one clock domain.
inline double seconds(Time time) { return static_cast<double>(time) * 1e-9; }
inline Time nanoseconds(double time_s) { return static_cast<Time>(time_s * 1e9); }
} // namespace force_control
