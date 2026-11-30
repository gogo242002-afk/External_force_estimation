#pragma once

#include "force_control/types.hpp"
#include <cmath>
#include <cstdint>
#include <functional>
#include <stdexcept>
#include <utility>
#include <vector>

namespace force_control {

struct MotorFeedback {
  double q{0.0}, dq{0.0}, tau{0.0};
  std::uint64_t seq{0};
  Time receive_time{0};
  bool valid{false}, torque_valid{false};
};
using RawFeedback = std::vector<MotorFeedback>;

struct MomentumEstimate {
  Vector torque;
  Time sample_time{0};
  double dt_s{0.0};
  bool valid{false};
};

struct MomentumObserverConfig {
  double gain_per_s{30.0};
  Time max_feedback_age{50000000};
  Time max_interval{100000000};
};

// bias must include the known velocity-dependent forces, including viscous
// damping. Do not subtract those forces again from the supplied motor torque.
using Dynamics = std::function<bool(const Vector& q, const Vector& dq,
                                    Matrix& mass, Vector& bias)>;

class MomentumObserver {
 public:
  using Config = MomentumObserverConfig;
  using Estimate = MomentumEstimate;

  MomentumObserver(int dof, Dynamics dynamics, Config config = {})
      : dof_(checkedDof(dof)), dynamics_(std::move(dynamics)), config_(config),
        estimate_{Vector::Zero(dof_)},
        previous_mass_(Matrix::Identity(dof_, dof_)),
        previous_velocity_(Vector::Zero(dof_)),
        previous_momentum_(Vector::Zero(dof_)),
        previous_known_force_(Vector::Zero(dof_)),
        previous_seq_(dof_), previous_rx_(dof_) {
    if (!dynamics_ || !std::isfinite(config.gain_per_s) ||
        config.gain_per_s <= 0.0 || config.max_feedback_age <= 0 ||
        config.max_interval <= 0 || config.max_interval > nanoseconds(0.5))
      throw std::invalid_argument("invalid momentum observer configuration");
  }

  // Returns true only for a newly computed valid estimate. A duplicate feedback
  // returns false and leaves the previous estimate intact. The first fresh
  // sample after construction/reset seeds the observer and is not an estimate.
  bool update(const RawFeedback& raw, Time now) noexcept {
    try {
      if (now <= 0 || (last_seen_ && now < last_seen_) ||
          raw.size() != static_cast<std::size_t>(dof_)) {
        reset(now);
        return false;
      }
      last_seen_ = now;
      bool all_new = true;
      for (int j = 0; j < dof_; ++j) {
        const auto& f = raw[j];
        if (!f.valid || !f.torque_valid || !f.seq || f.receive_time <= 0 ||
            f.receive_time > now || now - f.receive_time > config_.max_feedback_age ||
            !std::isfinite(f.q) || !std::isfinite(f.dq) || !std::isfinite(f.tau) ||
            (seeded_ && (f.seq < previous_seq_[j] || f.receive_time < previous_rx_[j]))) {
          reset(now);
          return false;
        }
        all_new = all_new && (!seeded_ || f.seq > previous_seq_[j]);
      }
      // Check feedback identity before asking the caller to compute dynamics.
      if (seeded_ && now - previous_time_ > config_.max_interval) reset(now);
      if (seeded_ && (!all_new || now <= previous_time_)) return false;

      Vector q(dof_), dq(dof_), tau(dof_);
      for (int j = 0; j < dof_; ++j) {
        q[j] = raw[j].q;
        dq[j] = raw[j].dq;
        tau[j] = raw[j].tau;
      }
      Matrix mass(dof_, dof_);
      Vector bias(dof_);
      if (!dynamics_(q, dq, mass, bias) || mass.rows() != dof_ ||
          mass.cols() != dof_ || bias.size() != dof_ ||
          !mass.allFinite() || !bias.allFinite()) {
        reset(now);
        return false;
      }

      const Vector momentum = mass * dq;
      const Vector known_force = tau - bias;
      const double dt = seeded_ ? seconds(now - previous_time_) : 0.0;
      if (seeded_) {
        const Vector impulse = 0.5 * dt * (previous_known_force_ + known_force);
        const Vector mass_impulse =
            (mass - previous_mass_) * (0.5 * (dq + previous_velocity_));
        const Vector innovation =
            momentum - previous_momentum_ - impulse - mass_impulse;
        estimate_.torque = (estimate_.torque + config_.gain_per_s * innovation) /
                           (1.0 + config_.gain_per_s * dt);
        if (!estimate_.torque.allFinite()) {
          reset(now);
          return false;
        }
      } else {
        estimate_.torque.setZero();
      }
      estimate_.sample_time = now;
      estimate_.dt_s = dt;
      estimate_.valid = seeded_;
      previous_mass_ = mass;
      previous_velocity_ = dq;
      previous_momentum_ = momentum;
      previous_known_force_ = known_force;
      previous_time_ = now;
      seeded_ = true;
      for (int j = 0; j < dof_; ++j) {
        previous_seq_[j] = raw[j].seq;
        previous_rx_[j] = raw[j].receive_time;
      }
      return estimate_.valid;
    } catch (...) {
      reset(now);
      return false;
    }
  }

  const Estimate& estimate() const noexcept { return estimate_; }

  void reset(Time now = 0) noexcept {
    seeded_ = false;
    previous_time_ = 0;
    last_seen_ = now;
    estimate_.torque.setZero();
    estimate_.sample_time = now;
    estimate_.dt_s = 0.0;
    estimate_.valid = false;
  }

 private:
  static int checkedDof(int dof) {
    if (dof <= 0) throw std::invalid_argument("dof must be positive");
    return dof;
  }

  int dof_;
  Dynamics dynamics_;
  Config config_;
  Estimate estimate_;
  Matrix previous_mass_;
  Vector previous_velocity_, previous_momentum_, previous_known_force_;
  std::vector<std::uint64_t> previous_seq_;
  std::vector<Time> previous_rx_;
  Time previous_time_{0}, last_seen_{0};
  bool seeded_{false};
};

}  // namespace force_control
