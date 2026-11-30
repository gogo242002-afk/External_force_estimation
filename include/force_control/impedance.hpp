#pragma once
#include "force_control/contact_math.hpp"
#include "force_control/momentum_observer.hpp"
#include <deque>
#include <utility>
#include <vector>

namespace force_control {
struct IndependentGate { Eigen::Index channel; double threshold_nm; };

struct ImpedanceConfig {
  bool enabled{false};
  // All channel selections, velocity weights and mappings belong to the host.
  Matrix torque_mapping; // target_dof x source_dof; includes permutation/signs.
  std::vector<IndependentGate> independent_gates;
  std::vector<Eigen::Index> amplitude_channels, trend_channels;
  Vector speed_weights, damping, torque_scale;
  Vec3 stiffness{Vec3::Constant(500.0)};
  double hold_threshold_nm{0.6}, entry_threshold_nm{0.6};
  double position_threshold_m{0.008}, speed_deadzone_rad_s{5.0};
  double momentum_speed_gain{1.0}, position_speed_gain{0.10};
  double direction_min_displacement_m{0.005}, direction_window_s{0.015};
  double wrench_damping_m{0.01}, wrench_moment_arm_m{0.10};
  double damping_velocity_deadzone_rad_s{0.1};
  Time max_age{nanoseconds(0.20)}, speed_window{nanoseconds(0.10)};
};

// ponytail: accept an already paired snapshot; transport reordering stays in the host.
// Times use the same monotonic clock as the observer.
struct ContactSample {
  Time command_time{0}, feedback_time{0}; // Must be equal and fresh.
  Vector velocity;
  MomentumEstimate observation;
};

// Kinematics interface: the host calculates these at the corresponding states.
// World-aligned axes at each control point: source [linear; angular], target linear.
struct Kinematics {
  Vec3 tcp_position_error{Vec3::Zero()}; // FK(command)-FK(actual), metres.
  Matrix source_jacobian; // 6 x source_dof, at the paired actual state.
  Vec3 position{Vec3::Zero()}; // Target control point, in target base axes.
  Matrix jacobian; // 3 x target_dof, translational, at the latest target state.
  Time target_time{0};
};

struct ImpedanceInput {
  ContactSample sample;
  Kinematics kinematics;
  Vector target_velocity;
  bool following{false}; // Host validates authority, task, mode and actual output.
  Time following_time{0};
};

struct ImpedanceResult {
  Vector torque; // Requested increment only; never a total motor command.
  bool active{false}, loaded{false}, direction_locked{false};
};

// One source contact -> one target control point. Single-threaded, no timers/I/O.
class ContactImpedance {
 public:
  explicit ContactImpedance(ImpedanceConfig config)
      : config_(std::move(config)), anchor_(config_.direction_window_s) {
    const auto n=config_.torque_mapping.cols(), m=config_.torque_mapping.rows();
    const auto nonnegative=[](double x) { return std::isfinite(x) && x>=0; };
    const auto weights=[&](const Vector& v,Eigen::Index size) {
      return v.size()==size && v.allFinite() && (v.array()>=0).all();
    };
    if(n<=0 || m<=0 || !config_.torque_mapping.allFinite() ||
       !weights(config_.speed_weights,n) || !weights(config_.damping,m) ||
       !weights(config_.torque_scale,m) || !config_.stiffness.allFinite() ||
       (config_.stiffness.array()<0).any() || config_.max_age<=0 || config_.speed_window<0 ||
       !nonnegative(config_.hold_threshold_nm) || !nonnegative(config_.entry_threshold_nm) ||
       !nonnegative(config_.position_threshold_m) || !nonnegative(config_.speed_deadzone_rad_s) ||
       !nonnegative(config_.momentum_speed_gain) || !nonnegative(config_.position_speed_gain) ||
       !nonnegative(config_.damping_velocity_deadzone_rad_s) ||
       !std::isfinite(config_.direction_min_displacement_m) || config_.direction_min_displacement_m<=0 ||
       !std::isfinite(config_.wrench_damping_m) || config_.wrench_damping_m<=0 ||
       !std::isfinite(config_.wrench_moment_arm_m) || config_.wrench_moment_arm_m<=0 ||
       config_.amplitude_channels.empty() || config_.trend_channels.empty())
      throw std::invalid_argument("invalid impedance configuration");
    const auto channel=[&](Eigen::Index i) { return i>=0 && i<n; };
    for(auto i:config_.amplitude_channels) if(!channel(i))
      throw std::invalid_argument("invalid amplitude channel");
    for(auto i:config_.trend_channels) if(!channel(i))
      throw std::invalid_argument("invalid trend channel");
    for(const auto& gate:config_.independent_gates)
      if(!channel(gate.channel) || !nonnegative(gate.threshold_nm))
        throw std::invalid_argument("invalid independent gate");
    residual_=Vector::Zero(n);
    result_.torque=Vector::Zero(m);
  }

  void reset() {
    clearContact(); peaks_.clear(); allowed_=false;
    last_now_=pair_time_=observation_time_=previous_observation_time_=ignored_pair_=ignored_observation_=0;
  }

  const ImpedanceResult& update(const ImpedanceInput& input,Time now) {
    result_.torque.setZero();
    try {
      if(now<=0 || (last_now_ && now<last_now_)) { reset();return result_; }
      last_now_=now;
      const auto& sample=input.sample;
      const auto& observation=sample.observation;
      const auto& k=input.kinematics;
      const bool allowed=config_.enabled && input.following && fresh(input.following_time,now);
      if(allowed!=allowed_) {
        clearContact();peaks_.clear();allowed_=allowed;
        // Do not reuse a pre-permission pair/observation, even on false->true.
        ignored_pair_=std::max({ignored_pair_,pair_time_,sample.command_time,sample.feedback_time});
        ignored_observation_=std::max({ignored_observation_,observation_time_,observation.sample_time});
        return result_;
      }
      if(!allowed) return result_;
      const auto n=config_.torque_mapping.cols(), m=config_.torque_mapping.rows();
      if(sample.command_time!=sample.feedback_time || !fresh(sample.feedback_time,now) ||
         sample.feedback_time<=ignored_pair_ || sample.feedback_time<pair_time_ ||
         sample.velocity.size()!=n || !sample.velocity.allFinite() ||
         input.target_velocity.size()!=m || !input.target_velocity.allFinite() ||
         !fresh(k.target_time,now) || !k.position.allFinite() || !k.tcp_position_error.allFinite() ||
         k.source_jacobian.rows()!=6 || k.source_jacobian.cols()!=n || !k.source_jacobian.allFinite() ||
         k.jacobian.rows()!=3 || k.jacobian.cols()!=m || !k.jacobian.allFinite()) {
        clearContact();return result_;
      }
      if(sample.feedback_time>pair_time_) {
        pair_time_=sample.feedback_time;
        const double speed=(sample.velocity.cwiseAbs().cwiseProduct(config_.speed_weights)).maxCoeff();
        while(!peaks_.empty() && peaks_.back().second<=speed) peaks_.pop_back();
        peaks_.emplace_back(pair_time_,speed);
      }
      while(!peaks_.empty() && now-peaks_.front().first>config_.speed_window) peaks_.pop_front();
      if(!observation.valid || !std::isfinite(observation.dt_s) || observation.dt_s<=0 ||
         !fresh(observation.sample_time,now) || observation.sample_time<=ignored_observation_ ||
         observation.sample_time<observation_time_ || observation.torque.size()!=n ||
         !observation.torque.allFinite()) {
        if(observation.sample_time<=now)
          observation_time_=std::max(observation_time_,observation.sample_time);
        clearContact();return result_;
      }
      if(observation.sample_time>observation_time_) {
        trend_=observation_valid_ && fresh(observation_time_,now);
        previous_observation_time_=observation_valid_ ? observation_time_ : 0;
        for(auto i:config_.trend_channels)
          trend_=trend_ && std::abs(observation.torque[i])>=std::abs(residual_[i]);
        residual_=observation.torque;
        observation_time_=observation.sample_time;
        observation_valid_=true;
      }
      if(!observation_valid_) return result_;
      bool independent=false;
      for(const auto& gate:config_.independent_gates)
        independent=independent || std::abs(residual_[gate.channel])>gate.threshold_nm;
      double amplitude=0;
      for(auto i:config_.amplitude_channels) amplitude=std::max(amplitude,std::abs(residual_[i]));
      const bool hold=independent || amplitude>config_.hold_threshold_nm;
      if(!result_.active) {
        double speed=(sample.velocity.cwiseAbs().cwiseProduct(config_.speed_weights)).maxCoeff();
        if(!peaks_.empty()) speed=std::max(speed,peaks_.front().second);
        const double excess=std::max(0.0,speed-config_.speed_deadzone_rad_s);
        result_.active=hold && trend_ && fresh(previous_observation_time_,now) &&
            (independent || amplitude>config_.entry_threshold_nm+config_.momentum_speed_gain*excess) &&
            k.tcp_position_error.norm()>config_.position_threshold_m+config_.position_speed_gain*excess;
      } else result_.active=hold;
      if(!result_.active) { anchor_.reset();result_.loaded=result_.direction_locked=false;return result_; }
      Vec3 reaction=Vec3::Zero();
      if(!anchor_.directionLocked()) {
        const Vec6 wrench=fitWrench(k.source_jacobian,residual_,config_.wrench_damping_m,
                                   config_.wrench_moment_arm_m);
        const Vector mapped=config_.torque_mapping*(k.source_jacobian.topRows(3).transpose()*wrench.head<3>());
        reaction=equivalentForce(k.jacobian,mapped,config_.wrench_damping_m);
      }
      const Vec3 force=anchor_.force(true,k.position,config_.stiffness,reaction,
                                   config_.direction_min_displacement_m,seconds(now));
      if(anchor_.justUnloaded()) { clearContact();return result_; }
      result_.torque=k.jacobian.transpose()*force;
      for(Eigen::Index j=0;j<m;++j)
        result_.torque[j]=config_.torque_scale[j]*anchor_.torqueWithDamping(
            result_.torque[j],input.target_velocity[j],config_.damping[j],config_.damping_velocity_deadzone_rad_s);
      if(!result_.torque.allFinite()) { clearContact();return result_; }
      result_.loaded=anchor_.loaded();result_.direction_locked=anchor_.directionLocked();
      return result_;
    } catch(const std::exception&) { clearContact();return result_; }
  }

 private:
  bool fresh(Time time,Time now) const { return time>0 && time<=now && now-time<=config_.max_age; }
  void clearContact() {
    // Invalid snapshots discard trend too: recovery accumulates two fresh observations.
    anchor_.reset();observation_valid_=trend_=false;previous_observation_time_=0;
    result_.torque.setZero();result_.active=result_.loaded=result_.direction_locked=false;
  }
  ImpedanceConfig config_;
  ContactAnchor anchor_;
  ImpedanceResult result_;
  Vector residual_;
  std::deque<std::pair<Time,double>> peaks_;
  Time last_now_{0},pair_time_{0},observation_time_{0},previous_observation_time_{0};
  Time ignored_pair_{0},ignored_observation_{0};
  bool allowed_{false},observation_valid_{false},trend_{false};
};
} // namespace force_control
