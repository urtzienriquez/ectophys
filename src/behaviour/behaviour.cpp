#include "behaviour.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

#include "../numerics/root_finding.h"

namespace ectophys {

namespace {

// a predicted temperature this close to the target range counts as in it (the shade is
// solved to this precision)
const double thermal_tolerance_C = 0.05;
const double shade_tolerance_percent = 0.5;
// options whose shortfalls differ by less than these are equally good
const double thermal_tie_C = 0.05;
const double hydric_tie = 1e-4;

bool same_posture(const Posture& a, const Posture& b) {
  return a.orientation == b.orientation && a.water_conserving == b.water_conserving &&
         a.pressed_to_ground == b.pressed_to_ground;
}

}  // namespace

bool same_soil(const Place& a, const Place& b) {
  return a.microhabitat.kind == b.microhabitat.kind && a.microhabitat.node == b.microhabitat.node &&
         a.microhabitat.shaded_ground == b.microhabitat.shaded_ground;
}

bool same_place(const Place& a, const Place& b) {
  return same_soil(a, b) && same_posture(a.posture, b.posture) &&
         (a.microhabitat.kind != MicrohabitatKind::surface || a.shade_percent == b.shade_percent);
}

struct Behaviour::Hour {
  size_t index;
  double time_s, duration_s;
  double temperature_core_C, body_mass_kg, hydration;
  double hydration_target;
  Place current;
  double time_since_contact_s;
  // when the conditions of an option are taken: the middle of the hour (the target_range
  // rules predict the coming hour) or its start (the threshold rules use the steady state
  // of the hour)
  double conditions_time_s;
};

Behaviour::Behaviour(const Parameters& p, const Animal& animal, const PlaceConditions& places)
    : parameters_(p), animal_(animal), places_(places) {
  const Microclimate& climate = places.climate();
  default_place_.microhabitat = parse_microhabitat(p.microhabitat, climate);
  default_place_.shade_percent = p.shade_percent;
  default_place_.posture = animal.default_posture();

  std::vector<double> depths = p.retreat_depths_cm;
  std::sort(depths.begin(), depths.end());
  const RetreatGround ground = animal.options().retreat_ground;
  for (double depth : depths) {
    for (bool shaded : {false, true}) {
      if ((shaded && ground == RetreatGround::open) || (!shaded && ground == RetreatGround::shaded)) continue;
      Microhabitat retreat;
      retreat.kind = MicrohabitatKind::retreat;
      retreat.shaded_ground = shaded;
      bool found = false;
      for (size_t node = 0; node < climate.depths_cm.size(); ++node) {
        if (std::fabs(climate.depths_cm[node] - depth) < 1e-9) {
          retreat.node = node;
          found = true;
        }
      }
      if (!found) throw std::invalid_argument("retreat_depths_cm: no soil node at " + std::to_string(depth) + " cm");
      if (depth <= 0.0) throw std::invalid_argument("retreat_depths_cm: retreats must be below the surface");
      retreats_.push_back(retreat);
    }
  }

  if (p.water_refuge) {
    if (climate.temperature_water_C.empty()) {
      throw std::invalid_argument("water_refuge needs the water temperature in the microclimate");
    }
    water_refuge_ = true;
  }

  const double precision = p.temperature_precision;
  if (!(precision >= 0.0 && precision <= 1.0)) {
    throw std::invalid_argument("temperature_precision must be between 0 and 1");
  }
  const double t_pref = p.temperature_preferred_C;
  if (!(p.temperature_voluntary_min_C <= t_pref && t_pref <= p.temperature_voluntary_max_C)) {
    throw std::invalid_argument("temperature_preferred_C must be between the voluntary minimum and maximum");
  }
  if (!(p.hydration_voluntary_min <= p.hydration_resume)) {
    throw std::invalid_argument("hydration_resume must be at least hydration_voluntary_min");
  }
  // the target range of the body temperature, with p = temperature_precision:
  //   T_low  = T_pref - (1 - p) (T_pref - VT_min)
  //   T_high = T_pref + (1 - p) (VT_max - T_pref)
  target_low_C_ = t_pref - (1.0 - precision) * (t_pref - p.temperature_voluntary_min_C);
  target_high_C_ = t_pref + (1.0 - precision) * (p.temperature_voluntary_max_C - t_pref);
}

Place Behaviour::surface_place(double shade_percent, const Posture& posture) const {
  Place place;
  place.microhabitat.kind = MicrohabitatKind::surface;
  place.microhabitat.node = 0;
  place.shade_percent = shade_percent;
  place.posture = posture;
  return place;
}

Behaviour::Option Behaviour::predict(const Hour& h, const Place& place) {
  ++predictions_;
  const double dt = h.duration_s;
  const Conditions c = places_.conditions_at(place.microhabitat, place.shade_percent, h.conditions_time_s);
  const double elapsed = h.conditions_time_s - h.time_s;
  const double contact = same_soil(place, h.current) ? h.time_since_contact_s + elapsed : elapsed;
  // body temperature at the end of the hour: the core balance (Eq. 7) linearised at the
  // current temperature T, dT/dt = (T_ss - T) / tau, with the time constant tau of the
  // model (core/animal.cpp), has the steady state
  //   T_ss = T + tau dT/dt
  // and over the hour dt the solution and its mean
  //   T(t + dt) = T_ss + (T - T_ss) exp(-dt / tau)
  //   T_mean    = T_ss + (T - T_ss) (tau / dt) (1 - exp(-dt / tau))
  const Fluxes now = animal_.fluxes(c, contact, h.temperature_core_C, h.body_mass_kg, place.posture, true);
  const double tau = now.time_constant_s;
  double end_temperature = h.temperature_core_C, mean_temperature = h.temperature_core_C;
  double steady_temperature = h.temperature_core_C;
  if (tau > 0.0 && std::isfinite(tau)) {
    const double target = h.temperature_core_C + tau * now.temperature_core_rate_K_s;
    steady_temperature = target;
    const double decay = std::exp(-dt / tau);
    end_temperature = target + (h.temperature_core_C - target) * decay;
    mean_temperature = target + (h.temperature_core_C - target) * (tau / dt) * (1.0 - decay);
  }
  // hydration at the end of the hour, from the net water gain m_st at the mean
  // temperature: theta(t + dt) = (m + m_st dt) / W
  const Fluxes mean = animal_.fluxes(c, contact, mean_temperature, h.body_mass_kg, place.posture, false,
                                    now.temperature_skin_C);
  Option option;
  option.place = place;
  option.temperature_predicted_C = end_temperature;
  option.temperature_steady_C = steady_temperature;
  option.hydration_predicted = (h.body_mass_kg + mean.storage_kg_s * dt) / animal_.standard_mass_kg();
  // shortfalls, zero when the regulation is off:
  //   d_T     = max(T_low - T(t + dt), 0, T(t + dt) - T_high)
  //   d_theta = max(theta_target - theta(t + dt), 0)
  option.temperature_shortfall_C =
      parameters_.thermoregulation
          ? std::max({target_low_C_ - end_temperature, 0.0, end_temperature - target_high_C_})
          : 0.0;
  option.hydration_shortfall =
      parameters_.hydroregulation ? std::max(h.hydration_target - option.hydration_predicted, 0.0) : 0.0;
  if (log_) log_->push_back(option);
  return option;
}

Behaviour::Option Behaviour::predict_steady(const Hour& h, const Place& place) {
  ++predictions_;
  const Conditions c = places_.conditions_at(place.microhabitat, place.shade_percent, h.conditions_time_s);
  const double contact = same_soil(place, h.current) ? h.time_since_contact_s : 0.0;
  const Fluxes steady = animal_.steady_state(c, h.hydration, contact, place.posture);
  Option option;
  option.place = place;
  option.temperature_predicted_C = steady.temperature_core_C;
  option.temperature_steady_C = steady.temperature_core_C;
  option.hydration_predicted = h.hydration;
  option.temperature_shortfall_C = 0.0;
  option.hydration_shortfall = 0.0;
  if (log_) log_->push_back(option);
  return option;
}

bool Behaviour::acceptable(const Option& o) const {
  return o.temperature_shortfall_C <= thermal_tolerance_C && o.hydration_shortfall <= 0.0;
}

bool Behaviour::better(const Option& a, const Option& b) const {
  const bool hydration_first = animal_.options().regulation_priority == RegulationPriority::hydration;
  const double tie1 = hydration_first ? hydric_tie : thermal_tie_C;
  const double tie2 = hydration_first ? thermal_tie_C : hydric_tie;
  const double a1 = hydration_first ? a.hydration_shortfall : a.temperature_shortfall_C;
  const double b1 = hydration_first ? b.hydration_shortfall : b.temperature_shortfall_C;
  if (std::fabs(a1 - b1) > tie1) return a1 < b1;
  const double a2 = hydration_first ? a.temperature_shortfall_C : a.hydration_shortfall;
  const double b2 = hydration_first ? b.temperature_shortfall_C : b.hydration_shortfall;
  return a2 < b2 - tie2;
}

Place Behaviour::choose(size_t hour, double time_s, double next_time_s, double temperature_core_C,
                        double body_mass_kg, const Place& current, double time_since_contact_s) {
  Hour h;
  h.index = hour;
  h.time_s = time_s;
  h.duration_s = next_time_s - time_s;
  h.temperature_core_C = temperature_core_C;
  h.body_mass_kg = body_mass_kg;
  h.hydration = body_mass_kg / animal_.standard_mass_kg();
  // the hydration target, with hysteresis: theta_min (hydration_voluntary_min), or
  // theta_resume (hydration_resume) from when theta falls below theta_min until it is back
  // at theta_resume
  if (h.hydration < parameters_.hydration_voluntary_min) recovering_ = true;
  if (h.hydration >= parameters_.hydration_resume) recovering_ = false;
  h.hydration_target = recovering_ ? parameters_.hydration_resume : parameters_.hydration_voluntary_min;
  h.current = current;
  h.time_since_contact_s = time_since_contact_s;
  h.conditions_time_s = time_s + 0.5 * h.duration_s;
  if (!parameters_.thermoregulation && !parameters_.hydroregulation) return default_place_;
  if (animal_.options().behaviour_rules == BehaviourRules::thresholds) {
    h.conditions_time_s = time_s;
    return choose_by_thresholds(h);
  }

  Option best, current_option;
  bool have_best = false, have_current = false;
  // predicts a place, keeps the best so far, and says whether it meets the targets
  auto consider = [&](const Place& place, Option* result = nullptr) {
    const Option option = predict(h, place);
    if (!have_best || better(option, best)) {
      best = option;
      have_best = true;
    }
    if (same_place(place, current)) {
      current_option = option;
      have_current = true;
    }
    if (result) *result = option;
    return acceptable(option);
  };

  // the water, a refuge tried before the soil retreats
  Place water;
  water.microhabitat.kind = MicrohabitatKind::water;
  water.posture = animal_.default_posture();

  // outside its active periods the animal chooses among its refuges only: first its usual
  // place if that is a refuge (its home burrow or the water), then the water and the
  // retreats
  if (!in_active_period(hour)) {
    if (default_place_.microhabitat.kind != MicrohabitatKind::surface && consider(default_place_)) return default_place_;
    if (water_refuge_ && consider(water)) return water;
    for (const Microhabitat& retreat : retreats_) {
      Place place;
      place.microhabitat = retreat;
      place.posture = animal_.default_posture();
      if (consider(place)) return place;
    }
    if (!have_best) return current;  // no retreats: it stays where it is
    if (have_current && !better(best, current_option)) return current;
    return best.place;
  }

  // 1. the place of the parameters, where the animal returns when it can (or stays, if
  // it is there)
  Option default_option;
  if (consider(default_place_, &default_option)) return default_place_;

  // 2. staying at the surface (from a retreat: the surface at the shade of the parameters)
  const bool at_surface = current.microhabitat.kind == MicrohabitatKind::surface;
  const Place base = at_surface ? current : surface_place(parameters_.shade_percent, animal_.default_posture());
  Option base_option;
  if (same_place(base, default_place_)) {
    base_option = default_option;
  } else if (consider(base, &base_option)) {
    return base;
  }
  const bool hot = parameters_.thermoregulation && base_option.temperature_predicted_C > target_high_C_ + thermal_tolerance_C;
  const bool cold = parameters_.thermoregulation && base_option.temperature_predicted_C < target_low_C_ - thermal_tolerance_C;
  const bool dry = parameters_.hydroregulation && base_option.hydration_shortfall > 0.0;

  // 3. a posture (the orientation matters unless the silhouette is Eq. 11 at the zenith angle)
  Posture posture = base.posture;
  if (orientation_matters(animal_.options())) {
    if (hot) posture.orientation = Orientation::parallel_to_sun;
    if (cold) posture.orientation = Orientation::normal_to_sun;
  }
  if (dry) posture.water_conserving = true;
  if (!same_posture(posture, base.posture)) {
    Place place = base;
    place.posture = posture;
    if (consider(place)) return place;
  }

  // 4. the shade that brings the temperature to the edge of the target range: the shade s
  // at which T(t + dt; s) = T_high (too hot) or T_low (too cold), found by Brent's method
  // between the minimum and the maximum shade of the hour
  const Microclimate& climate = places_.climate();
  const double minimum = climate.shade_min_percent[hour], maximum = climate.shade_max_percent[hour];
  if (maximum > minimum && (hot || cold)) {
    const double edge = hot ? target_high_C_ : target_low_C_;
    Option last;
    auto excess = [&](double shade) {
      consider(surface_place(shade, posture), &last);
      return last.temperature_predicted_C - edge;
    };
    const double at_minimum = excess(minimum);
    const Option minimum_option = last;
    const double at_maximum = excess(maximum);
    const Option maximum_option = last;
    if (at_minimum * at_maximum < 0.0) {
      const double shade = brent_root(excess, minimum, at_minimum, maximum, at_maximum, shade_tolerance_percent);
      if (last.place.shade_percent != shade) excess(shade);
      if (acceptable(last)) return last.place;
    }
    if (acceptable(minimum_option)) return minimum_option.place;
    if (acceptable(maximum_option)) return maximum_option.place;
  } else if (maximum > minimum && dry) {
    const Place place = surface_place(maximum, posture);
    if (consider(place)) return place;
  }

  // 5. the water, then the retreats, from the shallowest to the deepest
  if (water_refuge_ && consider(water)) return water;
  for (const Microhabitat& retreat : retreats_) {
    Place place;
    place.microhabitat = retreat;
    place.posture = animal_.default_posture();
    place.posture.water_conserving = dry;
    if (consider(place)) return place;
  }
  // no option meets the targets: the best one, or staying where it is if that is as good
  if (have_current && !better(best, current_option)) return current;
  return best.place;
}

// the period of an hour: night without global solar radiation, twilight with light but the
// sun below the horizon (zenith angle >= 90 degrees), otherwise day
bool Behaviour::in_active_period(size_t hour) const {
  const Microclimate& m = places_.climate();
  if (m.solar_global_W_m2[hour] <= 0.0) return parameters_.active_night;
  if (m.zenith_deg[hour] >= 90.0) return parameters_.active_twilight;  // light, sun below the horizon
  return parameters_.active_day;
}

double Behaviour::soil_temperature_C(const Microhabitat& retreat, size_t hour) const {
  const Microclimate& m = places_.climate();
  const SoilProfile& soil = retreat.shaded_ground ? m.shaded_soil : m.open_soil;
  return soil.temperature_C[retreat.node][hour];
}

bool Behaviour::in_threshold_active_period(size_t hour) const {
  // an animal that is active only at twilight may be at the surface at every hour (the
  // activity periods are checked for a diurnal animal, a nocturnal one, and one with none,
  // and this case is none of them)
  const Parameters& p = parameters_;
  if (p.active_twilight && !p.active_day && !p.active_night) return true;
  return in_active_period(hour);
}

Place Behaviour::burrow_by_soil_temperature(size_t hour) const {
  // the shallowest retreat whose soil is between CT_min and CT_max - (CT_max - VT_max) / 2,
  // or the deepest one (one ground per depth: open before shaded)
  const double lowest = parameters_.temperature_critical_min_C;
  const double highest = parameters_.temperature_critical_max_C -
                         0.5 * (parameters_.temperature_critical_max_C - parameters_.temperature_voluntary_max_C);
  Place place;
  place.posture = animal_.default_posture();
  place.microhabitat = retreats_.back();
  for (const Microhabitat& retreat : retreats_) {
    const double soil = soil_temperature_C(retreat, hour);
    if (soil > lowest && soil < highest) {
      place.microhabitat = retreat;
      break;
    }
  }
  return place;
}

Place Behaviour::choose_by_thresholds(const Hour& h) {
  const Parameters& p = parameters_;
  // 1. an animal in a burrow colder than T_RB_min stays underground
  if (h.current.microhabitat.kind == MicrohabitatKind::retreat &&
      soil_temperature_C(h.current.microhabitat, h.index) < p.temperature_emergence_min_C) {
    return burrow_by_soil_temperature(h.index);
  }
  // 2. outside its active periods it goes underground (without retreats it stays at the
  // surface and thermoregulates there)
  const bool can_burrow = !retreats_.empty();
  if (can_burrow && !in_threshold_active_period(h.index)) return burrow_by_soil_temperature(h.index);
  // where it goes when the rules send it underground; without retreats, the surface place
  // reached so far
  auto underground_or = [&](const Place& at_surface) { return can_burrow ? burrow_by_soil_temperature(h.index) : at_surface; };

  // 3. at the surface, in the open
  const Microclimate& climate = places_.climate();
  const double minimum = climate.shade_min_percent[h.index], maximum = climate.shade_max_percent[h.index];
  const Posture usual = animal_.default_posture();
  const bool orientable = orientation_matters(animal_.options());
  auto steady = [&](const Place& place) { return predict_steady(h, place).temperature_steady_C; };
  // the least shade, in steps of shade_step_percent from the minimum, at which
  // excess(shade) <= 0, given excess(minimum) > 0 >= excess(maximum)
  auto least_shade = [&](const Posture& posture, auto excess_at, double at_minimum, double at_maximum) {
    auto excess = [&](double shade) { return excess_at(surface_place(shade, posture)); };
    double shade = brent_root(excess, minimum, at_minimum, maximum, at_maximum, 0.1);
    const double step = p.shade_step_percent;
    // rounded up to the steps: s = s_min + step ceil((s - s_min) / step)
    if (step > 0.0) {
      shade = std::min(maximum, minimum + step * std::ceil((shade - minimum) / step - 1e-9));
      if (shade < maximum && excess(shade) > 0.0) shade = std::min(maximum, shade + step);
    }
    return surface_place(shade, posture);
  };
  const Place open = surface_place(minimum, usual);
  const double basking = p.temperature_basking_min_C;
  // the posture is not reset at the start of an hour: an animal that turned normal to the
  // sun because it was cold keeps that posture (and its contact) until its body reaches
  // VT_min. The hour starts in the open in that posture, or in the posture of the
  // parameters.
  const bool carried = h.current.microhabitat.kind == MicrohabitatKind::surface &&
                       h.current.posture.orientation == Orientation::normal_to_sun &&
                       !same_posture(h.current.posture, usual) &&
                       h.temperature_core_C < p.temperature_voluntary_min_C;
  const Place start = carried ? surface_place(minimum, h.current.posture) : open;
  const double at_start = steady(start);
  double in_open_cache = std::numeric_limits<double>::quiet_NaN();
  auto in_open = [&]() {  // in the open in the posture of the parameters
    if (!carried) return at_start;
    if (std::isnan(in_open_cache)) in_open_cache = steady(open);
    return in_open_cache;
  };
  // too cold (below T_B_min): normal to the sun, and pressed against the ground if it is
  // warmer than the body; an animal already in that posture keeps it
  auto cold_posture = [&]() {
    if (carried) return start.posture;
    Posture posture = usual;
    if (orientable) posture.orientation = Orientation::normal_to_sun;
    const Conditions c = places_.conditions_at(open.microhabitat, open.shade_percent, h.conditions_time_s);
    posture.pressed_to_ground = c.temperature_substrate_C > at_start;
    return posture;
  };
  // the temperature in the open in the cold posture
  auto facing_temperature = [&](const Place& facing) {
    return same_posture(facing.posture, start.posture) ? at_start : steady(facing);
  };

  if (climate.zenith_deg[h.index] >= 90.0) {
    // sun below the horizon: it stays between T_B_min and VT_max;
    // too hot, it goes underground; too cold, it turns normal to the sun, then takes the
    // least shade (less cold sky) that brings it to T_B_min, else goes underground
    if (at_start >= p.temperature_voluntary_max_C) return underground_or(start);
    if (at_start >= basking) return start;
    const Posture facing = cold_posture();
    const Place facing_open = surface_place(minimum, facing);
    const double facing_open_temperature = facing_temperature(facing_open);
    if (facing_open_temperature >= basking) return facing_open;
    if (maximum > minimum) {
      auto shortfall = [&](const Place& place) { return basking - steady(place); };
      const double at_maximum = shortfall(surface_place(maximum, facing));
      if (at_maximum <= 0.0) return least_shade(facing, shortfall, basking - facing_open_temperature, at_maximum);
      return underground_or(surface_place(maximum, facing));
    }
    return underground_or(facing_open);
  }

  // sun above the horizon: it stays between T_B_min (basking below
  // VT_min) and T_pref
  if (at_start >= basking && at_start <= p.temperature_preferred_C) return start;
  if (at_start > p.temperature_preferred_C) {
    // too hot, from the posture of the parameters: parallel to the sun first (only above
    // VT_max and not from the cold posture), then shade
    const double hot = in_open();
    if (carried && hot <= p.temperature_preferred_C) {  // back to the usual posture, one step of shade
      return surface_place(std::min(maximum, minimum + std::max(p.shade_step_percent, 0.0)), usual);
    }
    if (!carried && hot > p.temperature_voluntary_max_C && orientable) {
      Place parallel = open;
      parallel.posture.orientation = Orientation::parallel_to_sun;
      if (steady(parallel) <= p.temperature_preferred_C) return parallel;
    }
    if (maximum > minimum) {
      const Place most_shade = surface_place(maximum, usual);
      const double at_maximum = steady(most_shade);
      // the least shade at which T_ss is at most T_pref
      auto excess = [&](const Place& place) { return steady(place) - p.temperature_preferred_C; };
      if (at_maximum <= p.temperature_preferred_C) {
        return least_shade(usual, excess, hot - p.temperature_preferred_C, at_maximum - p.temperature_preferred_C);
      }
      // at maximum shade it tolerates up to VT_max
      if (at_maximum <= p.temperature_voluntary_max_C) return most_shade;
    } else if (hot <= p.temperature_voluntary_max_C) {
      return open;
    }
    return underground_or(maximum > minimum ? surface_place(maximum, usual) : open);
  }
  // too cold: normal to the sun (and pressed against warmer ground), else underground
  const Place facing = surface_place(minimum, cold_posture());
  if (!same_posture(facing.posture, start.posture) && facing_temperature(facing) >= basking) return facing;
  return underground_or(facing);
}

bool Behaviour::active(const Place& place, double temperature_core_C, double body_mass_kg) const {
  return place.microhabitat.kind == MicrohabitatKind::surface &&
         temperature_core_C >= parameters_.temperature_voluntary_min_C &&
         temperature_core_C <= parameters_.temperature_voluntary_max_C &&
         body_mass_kg / animal_.standard_mass_kg() >= parameters_.hydration_voluntary_min;
}

}  // namespace ectophys
