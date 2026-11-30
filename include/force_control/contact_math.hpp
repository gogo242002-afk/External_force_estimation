#pragma once

#include "force_control/types.hpp"

#include <Eigen/Cholesky>
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace force_control {

// jacobian: [linear; angular], at one control point in a common reference frame.
// Solve residual = J^T [force; moment], using M = moment_arm_m * u_m.
inline Vec6 fitWrench(const Matrix& jacobian, const Vector& residual,
                      double damping_m = .01, double moment_arm_m = .1) {
  if (jacobian.rows() != 6 || jacobian.cols() == 0 ||
      jacobian.cols() != residual.size() || !jacobian.allFinite() ||
      !residual.allFinite() || !std::isfinite(damping_m) || damping_m <= 0 ||
      !std::isfinite(moment_arm_m) || moment_arm_m <= 0)
    throw std::invalid_argument("invalid wrench fit input");
  Matrix scaled = jacobian;
  scaled.bottomRows(3) *= moment_arm_m;
  Eigen::Matrix<double, 6, 6> normal = scaled * scaled.transpose();
  normal.diagonal().array() += damping_m * damping_m;
  if (!normal.allFinite()) throw std::runtime_error("nonfinite wrench fit system");
  const Eigen::LDLT<Eigen::Matrix<double, 6, 6>> factor(normal);
  if (factor.info() != Eigen::Success || !factor.isPositive())
    throw std::runtime_error("wrench fit factorization failed");
  Vec6 value = factor.solve(scaled * residual);
  value.tail<3>() *= moment_arm_m;
  if (!value.allFinite()) throw std::runtime_error("nonfinite wrench fit result");
  return value;
}

// jacobian is the 3 x N translational Jacobian of the receiving control point.
inline Vec3 equivalentForce(const Matrix& jacobian, const Vector& mapped_torque,
                            double damping_m = .01) {
  if (jacobian.rows() != 3 || jacobian.cols() == 0 ||
      jacobian.cols() != mapped_torque.size() || !jacobian.allFinite() ||
      !mapped_torque.allFinite() || !std::isfinite(damping_m) || damping_m <= 0)
    throw std::invalid_argument("invalid equivalent force input");
  Eigen::Matrix3d normal = jacobian * jacobian.transpose();
  normal.diagonal().array() += damping_m * damping_m;
  if (!normal.allFinite()) throw std::runtime_error("nonfinite equivalent force system");
  const Eigen::LDLT<Eigen::Matrix3d> factor(normal);
  if (factor.info() != Eigen::Success || !factor.isPositive())
    throw std::runtime_error("equivalent force factorization failed");
  const Vec3 force = factor.solve(jacobian * mapped_torque);
  if (!force.allFinite()) throw std::runtime_error("nonfinite equivalent force result");
  return force;
}

// One contact episode fixes an anchor. Displacements refine the accepted push
// direction for a short window, then a unilateral spring uses that direction.
class ContactAnchor {
 public:
  explicit ContactAnchor(double direction_window_s = .015)
      : direction_window_s_(direction_window_s) {
    if (!std::isfinite(direction_window_s) || direction_window_s < 0)
      throw std::invalid_argument("invalid contact direction window");
  }

  void reset() {
    latched_ = loaded_ = just_unloaded_ = direction_locked_ = false;
    anchor_.setZero();
    direction_.setZero();
    displacement_sum_.setZero();
    direction_started_s_ = 0;
    sample_time_s_ = last_update_s_ = -1;
    direction_dot_ = std::numeric_limits<double>::quiet_NaN();
  }

  bool directionAccepted() const { return !direction_.isZero(0.0); }
  bool directionLocked() const { return direction_locked_; }
  const Vec3& direction() const { return direction_; }
  double entryDirectionDot() const { return direction_dot_; }
  bool loaded() const { return loaded_; }
  bool justUnloaded() const { return just_unloaded_; }

  // Contact damping is present only while the spring is loaded.
  double torqueWithDamping(double spring_torque, double velocity, double damping,
                           double velocity_deadzone = .1) const {
    if (!std::isfinite(spring_torque) || !std::isfinite(velocity) ||
        !std::isfinite(damping) || damping < 0 ||
        !std::isfinite(velocity_deadzone) || velocity_deadzone < 0)
      throw std::invalid_argument("invalid contact damping input");
    if (!loaded_) return 0.0;
    const double damping_velocity = std::abs(velocity) <= velocity_deadzone + 1e-12
        ? 0.0 : std::copysign(std::abs(velocity) - velocity_deadzone, velocity);
    const double torque = spring_torque - damping * damping_velocity;
    if (!std::isfinite(torque)) throw std::runtime_error("nonfinite contact damping result");
    return torque;
  }

  // position, reaction and stiffness use one common reference frame. A zero or
  // invalid reaction cannot accept/refine a direction; a locked direction stays.
  // With a nonzero window, now_s must be the caller's monotonic cycle time.
  Vec3 force(bool active, const Vec3& position, const Vec3& stiffness,
             const Vec3& observed_reaction, double direction_min_displacement_m = .005,
             double now_s = std::numeric_limits<double>::quiet_NaN()) {
    if (!active) { reset(); return Vec3::Zero(); }
    const bool was_loaded = loaded_;
    loaded_ = just_unloaded_ = false;
    if (!position.allFinite() || !stiffness.allFinite() ||
        (stiffness.array() < 0).any() || !std::isfinite(direction_min_displacement_m) ||
        direction_min_displacement_m <= 0) {
      reset();
      throw std::invalid_argument("invalid contact anchor input");
    }
    if (direction_window_s_ > 0) {
      if (!std::isfinite(now_s) || now_s < 0 || now_s < last_update_s_) {
        reset();
        throw std::invalid_argument("invalid contact direction time");
      }
      last_update_s_ = now_s;
    }
    if (!latched_) {
      anchor_ = position;
      latched_ = true;
      return Vec3::Zero();
    }
    const Vec3 displacement = position - anchor_;
    if (!direction_locked_) {
      const bool accepted = directionAccepted();
      if (!accepted) direction_dot_ = std::numeric_limits<double>::quiet_NaN();
      const double distance = displacement.norm();
      if (!std::isfinite(distance)) {
        reset(); throw std::runtime_error("nonfinite contact displacement");
      }
      if (accepted && now_s - direction_started_s_ > direction_window_s_ + 1e-12) {
        direction_locked_ = true;
      } else {
        if (!accepted && distance < direction_min_displacement_m) return Vec3::Zero();
        if (accepted && now_s > sample_time_s_) {
          displacement_sum_ += displacement;
          sample_time_s_ = now_s;
        }
        const Vec3 sum = accepted ? displacement_sum_ : displacement;
        const double sum_norm = sum.stableNorm();
        const double reaction_norm = observed_reaction.stableNorm();
        if (!std::isfinite(sum_norm)) {
          reset(); throw std::runtime_error("nonfinite contact direction sum");
        }
        if (sum_norm > 1e-12 && observed_reaction.allFinite() &&
            std::isfinite(reaction_norm) && reaction_norm > 1e-12) {
          const Vec3 candidate = sum / sum_norm;
          const double dot = candidate.dot(observed_reaction / reaction_norm);
          if (!accepted) direction_dot_ = dot;
          if (dot <= 0.0) {
            direction_ = candidate;
            direction_dot_ = dot;
            if (!accepted) {
              displacement_sum_ = displacement;
              direction_started_s_ = sample_time_s_ = now_s;
            }
          }
        }
        if (directionAccepted() && (direction_window_s_ == 0 ||
            now_s - direction_started_s_ >= direction_window_s_ - 1e-12))
          direction_locked_ = true;
      }
      if (!directionAccepted()) return Vec3::Zero();
    }
    const double signed_displacement = direction_.dot(displacement);
    if (!std::isfinite(signed_displacement)) {
      reset(); throw std::runtime_error("nonfinite contact displacement");
    }
    const double compression = signed_displacement > 1e-12 ? signed_displacement : 0.0;
    const double stiffness_along_direction = direction_.cwiseProduct(direction_).dot(stiffness);
    const Vec3 result = -direction_ * (stiffness_along_direction * compression);
    if (!result.allFinite()) {
      reset(); throw std::runtime_error("nonfinite contact force");
    }
    loaded_ = !result.isZero(0.0);
    just_unloaded_ = was_loaded && !loaded_;
    return result;
  }

 private:
  Vec3 anchor_ = Vec3::Zero();
  Vec3 direction_ = Vec3::Zero();
  Vec3 displacement_sum_ = Vec3::Zero();
  double direction_dot_ = std::numeric_limits<double>::quiet_NaN();
  double direction_window_s_;
  double direction_started_s_ = 0, sample_time_s_ = -1, last_update_s_ = -1;
  bool latched_ = false, loaded_ = false, just_unloaded_ = false, direction_locked_ = false;
};

// Limit only the added torque. Existing feedforward and passive torque remain.
// peak and ceiling are caller-provided positive per-axis limits.
inline Vector addLimitedFeedback(Vector& feedforward, const Vector& passive_torque,
                                  const Vector& requested, const Vector& peak,
                                  const Vector& ceiling) {
  const auto n = feedforward.size();
  if (n == 0 || passive_torque.size() != n || requested.size() != n ||
      peak.size() != n || ceiling.size() != n || !feedforward.allFinite() ||
      !passive_torque.allFinite() || !requested.allFinite() || !peak.allFinite() ||
      !ceiling.allFinite() || (peak.array() <= 0).any() || (ceiling.array() <= 0).any())
    throw std::invalid_argument("invalid feedback limit input");
  Vector added(n);
  for (Eigen::Index j = 0; j < n; ++j) {
    const double effective = feedforward[j] + passive_torque[j];
    if (!std::isfinite(effective)) throw std::runtime_error("nonfinite effective torque");
    const double headroom = std::max(0.0, std::min(
        std::min(peak[j], ceiling[j]) - std::abs(effective),
        peak[j] - std::abs(feedforward[j])));
    added[j] = std::clamp(requested[j], -headroom, headroom);
  }
  feedforward += added;
  return added;
}

}  // namespace force_control
