#ifndef EGG_MODEL_INLINE_HPP
#define EGG_MODEL_INLINE_HPP

#include "config.hpp"

#ifdef EGG_MODEL

#include "Particle.hpp"
#include "random.hpp"
#include "rotation.hpp"
#include "thermostat.hpp"

#include <utils/Vector.hpp>

#include <cmath>

// called from VirtualSitesRelative::update()
inline void egg_model_update_axis(Particle const &p_ref, Particle &p) {
      p.egg_model_params().axis_quat_space_fixed = p_ref.quat() * p.egg_model_params().axis_quat_body_fixed;
}


// called from force_calc()
inline void egg_model_calc_internal_magnetic_torque(Particle &p) {
    
        Utils::Vector3d vec_e = p.calc_director();
        Utils::Vector3d vec_n = p.calc_axis(); // quat_space_fixed

        auto torque = 2 * p.aniso_energy() * vector_product(vec_e,vec_n) * (vec_e * vec_n);

        torque = convert_vector_space_to_body(p, torque);

        // torque = mask(p.rotation(), torque);

        p.internal_magnetic_torque() = torque;
        
}

// called from brownian_dynamics_propagator()
inline void egg_model_bd_internal_rotation(BrownianThermostat const &brownian, Particle &p, double dt, double kT) {

  Utils::Vector3d dphi = {};

#ifdef STOCHASTIC_TERMS
  Utils::Vector3d st_tmp = {};
  Utils::Vector3d bd_tmp = {};
#endif

  auto const noise = Random::noise_gaussian<RNGSalt::BROWNIAN_ROT_INC>(brownian.rng_counter(), brownian.rng_seed(), p.id());
  double const dt_gamma_inv = dt / p.egg_gamma();
  double const noise_pref = sqrt(2. * kT * dt_gamma_inv);

  for (int j = 0; j < 3; j++) {

    // if (p.can_rotate_around(j)) {
     dphi[j] = (p.torque()[j] + p.internal_magnetic_torque()[j]) * dt_gamma_inv;
#ifdef STOCHASTIC_TERMS
     bd_tmp[j] = dphi[j];
     st_tmp[j] = noise[j] * noise_pref;
     dphi[j] += st_tmp[j];
#else
     dphi[j] += noise[j] * noise_pref;
#endif

     // }

  }

  // dphi = mask(p.rotation(), dphi);

  double dphi_m = dphi.norm();

#ifdef STOCHASTIC_TERMS
  p.rot_st() = st_tmp; // for st_tmp == 0
  p.omega() = bd_tmp / dt; // omega
  double st_tmp_m = st_tmp.norm();
#endif

  if (dphi_m != 0.) {
    auto const dphi_u = dphi / dphi_m;

#ifdef STOCHASTIC_TERMS
  if (st_tmp_m != 0.) {
    auto const st_tmp_u = st_tmp / st_tmp_m;
    p.rot_st() = st_tmp_m * convert_vector_body_to_space(p, st_tmp_u) / dt; // omega_th
  }
#endif

    if (std::abs(dphi_m) > std::numeric_limits<double>::epsilon())
      // p.vs_relative().quat = p.vs_relative().quat * boost::qvm::rot_quat(mask(p.rotation(), dphi_u), phi);
      // boost::qvm::rot_quat(mask(p.rotation(), axis_body_frame), phi);
      p.vs_relative().quat = p.vs_relative().quat * boost::qvm::rot_quat(dphi_u, dphi_m);
  }
}

#endif // EGG_MODEL
#endif // EGG_MODEL_INLINE_HPP
