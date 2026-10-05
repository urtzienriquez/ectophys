#include "behaviour.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

#include "../numerics/root_finding.h"

namespace frog {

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
  double core_temperature_C, body_mass_kg, hydration;
  double hydration_target;
  Place current;
  double time_since_contact_s;
  // when the conditions of an option are taken: the middle of the hour (the ectophys
  // rules predict the coming hour) or its start (the nichemapr rules, as NicheMapR's
  // steady state of the hour)
  double conditions_time_s;
};

Behaviour::Behaviour(const Parameters& p, const FrogModel& model, const PlaceConditions& places)
    : parameters_(p), model_(model), places_(places) {
  const Microclimate& climate = places.climate();
  default_place_.microhabitat = parse_microhabitat(p.microhabitat, climate);
  default_place_.shade_percent = p.shade_percent;
  default_place_.posture = model.default_posture();

  std::vector<double> depths = p.retreat_depths_cm;
  std::sort(depths.begin(), depths.end());
  const RetreatGround ground = model.options().retreat_ground;
  for (double depth : depths) {
    for (bool shaded : {false, true}) {
      if ((shaded && ground == RetreatGround::open) || (!shaded && ground == RetreatGround::shaded)) continue;
      MicrohabitatPlace retreat;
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

  const double precision = p.thermoregulation_precision;
  if (!(precision >= 0.0 && precision <= 1.0)) {
    throw std::invalid_argument("thermoregulation_precision must be between 0 and 1");
  }
  const double t_pref = p.preferred_temperature_C;
  if (!(p.voluntary_minimum_temperature_C <= t_pref && t_pref <= p.voluntary_maximum_temperature_C)) {
    throw std::invalid_argument("preferred_temperature_C must be between the voluntary minimum and maximum");
  }
  if (!(p.voluntary_minimum_hydration <= p.resume_hydration)) {
    throw std::invalid_argument("resume_hydration must be at least voluntary_minimum_hydration");
  }
  target_low_C_ = t_pref - (1.0 - precision) * (t_pref - p.voluntary_minimum_temperature_C);
  target_high_C_ = t_pref + (1.0 - precision) * (p.voluntary_maximum_temperature_C - t_pref);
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
  // body temperature at the end of the hour: the core balance linearised at the current
  // temperature, dT/dt = (T_ss - T) / tau, with the time constant tau of the model, has
  // the steady state T_ss = T_b + tau dT/dt, approached exponentially
  const Fluxes now = model_.fluxes(c, contact, h.core_temperature_C, h.body_mass_kg, place.posture, true);
  const double tau = now.time_constant_s;
  double end_temperature = h.core_temperature_C, mean_temperature = h.core_temperature_C;
  double steady_temperature = h.core_temperature_C;
  if (tau > 0.0 && std::isfinite(tau)) {
    const double target = h.core_temperature_C + tau * now.core_temperature_rate;
    steady_temperature = target;
    const double decay = std::exp(-dt / tau);
    end_temperature = target + (h.core_temperature_C - target) * decay;
    mean_temperature = target + (h.core_temperature_C - target) * (tau / dt) * (1.0 - decay);
  }
  // hydration at the end of the hour, from the net water gain at the mean temperature
  const Fluxes mean = model_.fluxes(c, contact, mean_temperature, h.body_mass_kg, place.posture, false,
                                    now.surface_temperature_C);
  Option option;
  option.place = place;
  option.temperature_C = end_temperature;
  option.steady_temperature_C = steady_temperature;
  option.hydration = (h.body_mass_kg + mean.storage * dt) / model_.standard_mass_kg();
  option.thermal_shortfall =
      parameters_.thermoregulation
          ? std::max({target_low_C_ - end_temperature, 0.0, end_temperature - target_high_C_})
          : 0.0;
  option.hydric_shortfall =
      parameters_.hydroregulation ? std::max(h.hydration_target - option.hydration, 0.0) : 0.0;
  if (log_) log_->push_back(option);
  return option;
}

Behaviour::Option Behaviour::predict_steady(const Hour& h, const Place& place) {
  ++predictions_;
  const Conditions c = places_.conditions_at(place.microhabitat, place.shade_percent, h.conditions_time_s);
  const double contact = same_soil(place, h.current) ? h.time_since_contact_s : 0.0;
  const Fluxes steady = model_.steady_state(c, h.hydration, contact, place.posture);
  Option option;
  option.place = place;
  option.temperature_C = steady.core_temperature_C;
  option.steady_temperature_C = steady.core_temperature_C;
  option.hydration = h.hydration;
  option.thermal_shortfall = 0.0;
  option.hydric_shortfall = 0.0;
  if (log_) log_->push_back(option);
  return option;
}

bool Behaviour::acceptable(const Option& o) const {
  return o.thermal_shortfall <= thermal_tolerance_C && o.hydric_shortfall <= 0.0;
}

bool Behaviour::better(const Option& a, const Option& b) const {
  const bool hydration_first = model_.options().regulation_priority == RegulationPriority::hydration;
  const double tie1 = hydration_first ? hydric_tie : thermal_tie_C;
  const double tie2 = hydration_first ? thermal_tie_C : hydric_tie;
  const double a1 = hydration_first ? a.hydric_shortfall : a.thermal_shortfall;
  const double b1 = hydration_first ? b.hydric_shortfall : b.thermal_shortfall;
  if (std::fabs(a1 - b1) > tie1) return a1 < b1;
  const double a2 = hydration_first ? a.thermal_shortfall : a.hydric_shortfall;
  const double b2 = hydration_first ? b.thermal_shortfall : b.hydric_shortfall;
  return a2 < b2 - tie2;
}

Place Behaviour::choose(size_t hour, double time_s, double next_time_s, double core_temperature_C,
                        double body_mass_kg, const Place& current, double time_since_contact_s) {
  Hour h;
  h.index = hour;
  h.time_s = time_s;
  h.duration_s = next_time_s - time_s;
  h.core_temperature_C = core_temperature_C;
  h.body_mass_kg = body_mass_kg;
  h.hydration = body_mass_kg / model_.standard_mass_kg();
  if (h.hydration < parameters_.voluntary_minimum_hydration) recovering_ = true;
  if (h.hydration >= parameters_.resume_hydration) recovering_ = false;
  h.hydration_target = recovering_ ? parameters_.resume_hydration : parameters_.voluntary_minimum_hydration;
  h.current = current;
  h.time_since_contact_s = time_since_contact_s;
  h.conditions_time_s = time_s + 0.5 * h.duration_s;
  if (!parameters_.thermoregulation && !parameters_.hydroregulation) return default_place_;
  if (model_.options().behaviour_rules == BehaviourRules::nichemapr) {
    h.conditions_time_s = time_s;
    return choose_nichemapr(h);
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

  // outside its active periods the animal chooses among the retreats only
  if (!in_active_period(hour)) {
    for (const MicrohabitatPlace& retreat : retreats_) {
      Place place;
      place.microhabitat = retreat;
      place.posture = model_.default_posture();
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
  const Place base = at_surface ? current : surface_place(parameters_.shade_percent, model_.default_posture());
  Option base_option;
  if (same_place(base, default_place_)) {
    base_option = default_option;
  } else if (consider(base, &base_option)) {
    return base;
  }
  const bool hot = parameters_.thermoregulation && base_option.temperature_C > target_high_C_ + thermal_tolerance_C;
  const bool cold = parameters_.thermoregulation && base_option.temperature_C < target_low_C_ - thermal_tolerance_C;
  const bool dry = parameters_.hydroregulation && base_option.hydric_shortfall > 0.0;

  // 3. a posture (the orientation matters unless the silhouette is Eq. 11 at the zenith angle)
  Posture posture = base.posture;
  if (orientation_matters(model_.options())) {
    if (hot) posture.orientation = SunPosture::parallel_to_sun;
    if (cold) posture.orientation = SunPosture::normal_to_sun;
  }
  if (dry) posture.water_conserving = true;
  if (!same_posture(posture, base.posture)) {
    Place place = base;
    place.posture = posture;
    if (consider(place)) return place;
  }

  // 4. the shade that brings the temperature to the edge of the target range
  const Microclimate& climate = places_.climate();
  const double minimum = climate.minimum_shade_percent[hour], maximum = climate.maximum_shade_percent[hour];
  if (maximum > minimum && (hot || cold)) {
    const double edge = hot ? target_high_C_ : target_low_C_;
    Option last;
    auto excess = [&](double shade) {
      consider(surface_place(shade, posture), &last);
      return last.temperature_C - edge;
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

  // 5. the retreats, from the shallowest to the deepest
  for (const MicrohabitatPlace& retreat : retreats_) {
    Place place;
    place.microhabitat = retreat;
    place.posture = model_.default_posture();
    place.posture.water_conserving = dry;
    if (consider(place)) return place;
  }
  // no option meets the targets: the best one, or staying where it is if that is as good
  if (have_current && !better(best, current_option)) return current;
  return best.place;
}

bool Behaviour::in_active_period(size_t hour) const {
  const Microclimate& m = places_.climate();
  if (m.global_solar_W_m2[hour] <= 0.0) return parameters_.active_at_night;
  if (m.zenith_angle_deg[hour] >= 90.0) return parameters_.active_at_twilight;  // light, sun below the horizon
  return parameters_.active_by_day;
}

double Behaviour::soil_temperature_C(const MicrohabitatPlace& retreat, size_t hour) const {
  const Microclimate& m = places_.climate();
  const SoilProfile& soil = retreat.shaded_ground ? m.shaded_soil : m.open_soil;
  return soil.temperature_C[retreat.node][hour];
}

bool Behaviour::in_nichemapr_active_period(size_t hour) const {
  // ECTOTHERM.f checks the diurnal flag, then the nocturnal one, then whether all three are
  // off; an animal that is only crepuscular passes none of these checks and is therefore
  // allowed at the surface at every hour
  const Parameters& p = parameters_;
  if (p.active_at_twilight && !p.active_by_day && !p.active_at_night) return true;
  return in_active_period(hour);
}

Place Behaviour::nichemapr_burrow(size_t hour) const {
  // the shallowest retreat whose soil is between CT_min and CT_max - (CT_max - VT_max) / 2,
  // or the deepest one (one ground per depth: open before shaded)
  const double lowest = parameters_.critical_minimum_temperature_C;
  const double highest = parameters_.critical_maximum_temperature_C -
                         0.5 * (parameters_.critical_maximum_temperature_C - parameters_.voluntary_maximum_temperature_C);
  Place place;
  place.posture = model_.default_posture();
  place.microhabitat = retreats_.back();
  for (const MicrohabitatPlace& retreat : retreats_) {
    const double soil = soil_temperature_C(retreat, hour);
    if (soil > lowest && soil < highest) {
      place.microhabitat = retreat;
      break;
    }
  }
  return place;
}

Place Behaviour::choose_nichemapr(const Hour& h) {
  const Parameters& p = parameters_;
  // 1. an animal in a burrow colder than T_RB_min stays underground
  if (h.current.microhabitat.kind == MicrohabitatKind::retreat &&
      soil_temperature_C(h.current.microhabitat, h.index) < p.emergence_minimum_temperature_C) {
    return nichemapr_burrow(h.index);
  }
  // 2. outside its active periods it goes underground (without retreats it stays at the
  // surface and thermoregulates there, as NicheMapR with burrow = 0)
  const bool can_burrow = !retreats_.empty();
  if (can_burrow && !in_nichemapr_active_period(h.index)) return nichemapr_burrow(h.index);
  // where it goes when the rules send it underground; without retreats, the surface place
  // reached so far
  auto underground_or = [&](const Place& at_surface) { return can_burrow ? nichemapr_burrow(h.index) : at_surface; };

  // 3. at the surface, in the open
  const Microclimate& climate = places_.climate();
  const double minimum = climate.minimum_shade_percent[h.index], maximum = climate.maximum_shade_percent[h.index];
  const Posture usual = model_.default_posture();
  const bool orientable = orientation_matters(model_.options());
  auto steady = [&](const Place& place) { return predict_steady(h, place).steady_temperature_C; };
  // the least shade, in steps of shade_step_percent from the minimum, at which
  // excess(shade) <= 0, given excess(minimum) > 0 >= excess(maximum)
  auto least_shade = [&](const Posture& posture, auto excess_at, double at_minimum, double at_maximum) {
    auto excess = [&](double shade) { return excess_at(surface_place(shade, posture)); };
    double shade = brent_root(excess, minimum, at_minimum, maximum, at_maximum, 0.1);
    const double step = p.shade_step_percent;
    if (step > 0.0) {
      shade = std::min(maximum, minimum + step * std::ceil((shade - minimum) / step - 1e-9));
      if (shade < maximum && excess(shade) > 0.0) shade = std::min(maximum, shade + step);
    }
    return surface_place(shade, posture);
  };
  const Place open = surface_place(minimum, usual);
  const double basking = p.basking_minimum_temperature_C;
  // NicheMapR does not reset the posture at the start of an hour: an animal that turned
  // normal to the sun because it was cold keeps that posture (and its contact) until its
  // body reaches VT_min (ECTOTHERM.f). The hour starts in the open in that posture, or in
  // the posture of the parameters.
  const bool carried = h.current.microhabitat.kind == MicrohabitatKind::surface &&
                       h.current.posture.orientation == SunPosture::normal_to_sun &&
                       !same_posture(h.current.posture, usual) &&
                       h.core_temperature_C < p.voluntary_minimum_temperature_C;
  const Place start = carried ? surface_place(minimum, h.current.posture) : open;
  const double at_start = steady(start);
  double in_open_cache = std::numeric_limits<double>::quiet_NaN();
  auto in_open = [&]() {  // in the open in the posture of the parameters
    if (!carried) return at_start;
    if (std::isnan(in_open_cache)) in_open_cache = steady(open);
    return in_open_cache;
  };
  // too cold (below T_B_min): normal to the sun, and pressed against the ground if it is
  // warmer than the body (THERMO.f); an animal already in that posture keeps it
  auto cold_posture = [&]() {
    if (carried) return start.posture;
    Posture posture = usual;
    if (orientable) posture.orientation = SunPosture::normal_to_sun;
    const Conditions c = places_.conditions_at(open.microhabitat, open.shade_percent, h.conditions_time_s);
    posture.pressed_to_ground = c.substrate_temperature_C > at_start;
    return posture;
  };
  // the temperature in the open in the cold posture
  auto facing_temperature = [&](const Place& facing) {
    return same_posture(facing.posture, start.posture) ? at_start : steady(facing);
  };

  if (climate.zenith_angle_deg[h.index] >= 90.0) {
    // sun below the horizon (THERMO.f, nocturnal): it stays between T_B_min and VT_max;
    // too hot, it goes underground; too cold, it turns normal to the sun, then takes the
    // least shade (less cold sky) that brings it to T_B_min, else goes underground
    if (at_start >= p.voluntary_maximum_temperature_C) return underground_or(start);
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

  // sun above the horizon (THERMO.f, diurnal): it stays between T_B_min (basking below
  // VT_min) and T_pref
  if (at_start >= basking && at_start <= p.preferred_temperature_C) return start;
  if (at_start > p.preferred_temperature_C) {
    // too hot, from the posture of the parameters: parallel to the sun first (only above
    // VT_max and not from the cold posture), then shade
    const double hot = in_open();
    if (carried && hot <= p.preferred_temperature_C) {  // NicheMapR adds a step of shade
      return surface_place(std::min(maximum, minimum + std::max(p.shade_step_percent, 0.0)), usual);
    }
    if (!carried && hot > p.voluntary_maximum_temperature_C && orientable) {
      Place parallel = open;
      parallel.posture.orientation = SunPosture::parallel_to_sun;
      if (steady(parallel) <= p.preferred_temperature_C) return parallel;
    }
    if (maximum > minimum) {
      const Place most_shade = surface_place(maximum, usual);
      const double at_maximum = steady(most_shade);
      // the least shade at which T_ss is at most T_pref
      auto excess = [&](const Place& place) { return steady(place) - p.preferred_temperature_C; };
      if (at_maximum <= p.preferred_temperature_C) {
        return least_shade(usual, excess, hot - p.preferred_temperature_C, at_maximum - p.preferred_temperature_C);
      }
      // at maximum shade it tolerates up to VT_max
      if (at_maximum <= p.voluntary_maximum_temperature_C) return most_shade;
    } else if (hot <= p.voluntary_maximum_temperature_C) {
      return open;
    }
    return underground_or(maximum > minimum ? surface_place(maximum, usual) : open);
  }
  // too cold: normal to the sun (and pressed against warmer ground), else underground
  const Place facing = surface_place(minimum, cold_posture());
  if (!same_posture(facing.posture, start.posture) && facing_temperature(facing) >= basking) return facing;
  return underground_or(facing);
}

bool Behaviour::active(const Place& place, double core_temperature_C, double body_mass_kg) const {
  return place.microhabitat.kind == MicrohabitatKind::surface &&
         core_temperature_C >= parameters_.voluntary_minimum_temperature_C &&
         core_temperature_C <= parameters_.voluntary_maximum_temperature_C &&
         body_mass_kg / model_.standard_mass_kg() >= parameters_.voluntary_minimum_hydration;
}

}  // namespace frog
