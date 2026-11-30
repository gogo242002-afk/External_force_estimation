#include "force_control/impedance.hpp"
#include <iostream>

using namespace force_control;

static void require(bool condition,const char* message) {
  if(!condition) throw std::runtime_error(message);
}

int main() {
  // Synthetic numerical fixture, not a physical model or hardware parameters.
  constexpr int n=3;
  int dynamics_calls=0;
  Dynamics dynamics=[&](const Vector& q,const Vector&,Matrix& mass,Vector& bias) {
    ++dynamics_calls;
    mass=Matrix::Identity(q.size(),q.size());bias=Vector::Zero(q.size());
    return true;
  };
  MomentumObserver observer(n,dynamics);
  RawFeedback raw(n);
  Time now=nanoseconds(1.0);
  const Time step=nanoseconds(0.01);
  const auto observe=[&]() {
    now+=step;
    for(int i=0;i<n;++i) {
      auto& f=raw[i];
      f.valid=f.torque_valid=true;f.receive_time=now;++f.seq;
      f.tau=i==0 ? 2.0 : 0.0; // Constant balance against an external -2 torque.
    }
    return observer.update(raw,now);
  };
  require(!observe(),"first sample must only initialize the observer");
  for(int i=0;i<199;++i) require(observe(),"fresh feedback must produce an estimate");
  require(std::abs(observer.estimate().torque[0]+2.0)<1e-10,"constant disturbance estimate");
  const int calls=dynamics_calls;
  require(!observer.update(raw,now+1) && calls==dynamics_calls,"duplicate must not recalculate dynamics");

  ImpedanceConfig config;
  config.enabled=true; // Default is false; caller explicitly enables feedback.
  config.torque_mapping=Matrix::Identity(n,n);
  config.amplitude_channels={0};config.trend_channels={0};
  config.speed_weights=Vector::Ones(n);
  config.damping=Vector::Constant(n,0.3);config.torque_scale=Vector::Ones(n);
  ContactImpedance impedance(config);
  ImpedanceInput input;
  input.sample.velocity=Vector::Zero(n);input.target_velocity=Vector::Zero(n);
  input.kinematics.source_jacobian=Matrix::Zero(6,n);
  input.kinematics.source_jacobian.topRows(3).setIdentity();
  input.kinematics.jacobian=Matrix::Identity(3,n);
  input.kinematics.tcp_position_error=Vec3(0.02,0,0);
  input.following=true;
  const auto tick=[&](double position) -> ImpedanceResult {
    require(observe(),"observer update during impedance calculation");
    input.sample.command_time=input.sample.feedback_time=now;
    input.sample.observation=observer.estimate();
    input.kinematics.position=Vec3(position,0,0);
    input.kinematics.target_time=input.following_time=now;
    return impedance.update(input,now);
  };
  require(!tick(0).active,"permission entry discards preceding samples");
  require(!tick(0).active,"one observation cannot enter contact");
  require(tick(0).active,"two fresh observations must enter contact");
  auto result=tick(0.006);
  require(result.loaded && std::abs(result.torque[0]+3.0)<1e-10,"6 mm spring compression");
  tick(0.008);
  result=tick(0.010);
  require(result.direction_locked && std::abs(result.torque[0]+5.0)<1e-10,"locked 10 mm spring");
  Vector feedforward=Vector::Ones(n);
  const Vector added=addLimitedFeedback(feedforward,Vector::Zero(n),result.torque,
      Vector::Constant(n,4),Vector::Constant(n,3));
  require(std::abs(added[0]+2.0)<1e-10,"remaining torque headroom");
  require(!tick(0).active,"unloaded spring ends contact");
  require(!tick(0).active,"unload requires two new observations");
  require(tick(0).active,"contact re-entry after two new observations");
  input.following=false;input.following_time=now;
  result=impedance.update(input,now);
  require(!result.active && result.torque.isZero(0),"permission revocation removes increment");
  auto invalid=raw;invalid[0].valid=false;
  require(!observer.update(invalid,now+1) && !observer.estimate().valid,"invalid feedback resets observer");
  std::cout << "Observer, contact entry, spring, direction lock, limit, release and permission checks passed.\n";
}
