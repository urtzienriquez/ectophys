// Behavioural thermoregulation and hydroregulation (paper/docs/design_behaviour.tex).
//
// Once per hour the animal chooses where to be for the hour: a place, which is a
// microhabitat (the surface or a retreat at a soil node), the shade at the surface and a
// posture. It keeps its body temperature within a target range,
//   T_pref - (1 - p)(T_pref - VT_min)  to  T_pref + (1 - p)(VT_max - T_pref)
// (p = thermoregulation_precision), and its hydration above a voluntary minimum (until
// back at resume_hydration once it has fallen below it).
//
// Each option is predicted cheaply for the end of the hour: the steady-state core
// temperature T_ss and time constant tau in the conditions of the option at the middle
// of the hour give T = T_ss + (T_b - T_ss) exp(-dt / tau), and the net water gain at the
// mean temperature of the hour gives the hydration. Its shortfalls are the distance of T
// outside the target range and of the hydration below its target (zero when the
// regulation is switched off). The options are tried in order, and the first with no
// shortfall is taken:
//   1. the microhabitat, shade and posture of the parameters (the animal returns there
//      when it can),
//   2. staying where it is (at the surface),
//   3. a posture: parallel to the sun when too hot, normal to it when too cold,
//      water-conserving when dehydrating,
//   4. the shade that brings T to the edge of the target range (maximum shade when only
//      dehydrating),
//   5. the retreats, from the shallowest to the deepest (so an animal underground moves
//      up or down every hour as conditions change).
// If none has, the option with the smallest shortfall in the need with priority is taken
// (ties: the other need, then the order above). Outside its active periods (day,
// twilight, night) the animal only chooses among the retreats.
//
// behaviour_rules = "nichemapr" follows instead the thermoregulation of NicheMapR's
// ectotherm model (ECTOTHERM.f, THERMO.f, SELDEP.f), from the steady-state body temperature
// T_ss of each option (the full steady state of the model, at the start of the hour):
//   1. an animal in a burrow colder than T_RB_min (emergence_minimum_temperature_C) stays
//      underground;
//   2. outside its active periods it goes underground;
//   3. at the surface, in the open and the posture of the parameters: between VT_min and
//      T_pref it stays; too hot, it turns parallel to the sun (if above VT_max), then takes
//      the least shade, in steps of shade_step_percent, that brings it to T_pref, at maximum
//      shade tolerates up to VT_max, and above it goes underground; too cold, it stays
//      (basking) above T_B_min (basking_minimum_temperature_C), else turns normal to the
//      sun and goes underground if still below T_B_min; with the sun below the horizon,
//      it stays between T_B_min and VT_max, goes underground above it, and below T_B_min
//      turns normal to the sun, then takes the least shade (less cold sky) that brings it
//      to T_B_min, else goes underground;
//   4. underground, it takes the shallowest retreat whose soil is between CT_min and
//      CT_max - (CT_max - VT_max) / 2 (SELDEP.f), or the deepest one.
// When it turns normal to the sun because it is too cold, it is also pressed against the
// ground (contact area x 1.2) if the ground is warmer than its body, and it keeps that
// posture in the next hours until its body reaches VT_min, as in NicheMapR.

#ifndef ECTOPHYS_BEHAVIOUR_BEHAVIOUR_H
#define ECTOPHYS_BEHAVIOUR_BEHAVIOUR_H

#include <vector>

#include "../body/geometry.h"
#include "../core/frog_model.h"
#include "../core/options.h"
#include "../io/parameters.h"
#include "../microhabitats/microhabitats.h"

namespace frog {

// Where the animal is during an hour.
struct Place {
  MicrohabitatPlace microhabitat;
  double shade_percent = 0.0;  // at the surface
  Posture posture;
};
bool same_place(const Place& a, const Place& b);
// whether the animal stays on the same soil (the time since contact goes on)
bool same_soil(const Place& a, const Place& b);

class Behaviour {
 public:
  Behaviour(const Parameters& parameters, const FrogModel& model, const PlaceConditions& places);

  // The place of the parameters (microhabitat, shade_percent and posture).
  const Place& default_place() const { return default_place_; }

  // The place for the hour from time_s to next_time_s (hour = index of time_s in the
  // microclimate), given the body state at time_s, the current place and the time since
  // the animal came onto its soil.
  Place choose(size_t hour, double time_s, double next_time_s, double core_temperature_C,
               double body_mass_kg, const Place& current, double time_since_contact_s);

  // Whether the animal is active: at the surface, within its voluntary temperatures and
  // above its voluntary minimum hydration.
  bool active(const Place& place, double core_temperature_C, double body_mass_kg) const;

  long predictions() const { return predictions_; }  // options predicted so far

  // An option and its prediction for the end of the hour.
  struct Option {
    Place place;
    double temperature_C;
    double hydration;
    double thermal_shortfall;  // C
    double hydric_shortfall;   // hydration
    double steady_temperature_C;  // T_ss of the linearised balance
  };
  // When set, every option considered by choose() is added to `log` (to explain choices).
  void log_options(std::vector<Option>* log) { log_ = log; }

 private:
  struct Hour;  // the time, state and current place of a decision

  Option predict(const Hour& hour, const Place& place);
  Option predict_steady(const Hour& hour, const Place& place);  // the full steady state
  Place choose_nichemapr(const Hour& hour);
  bool in_active_period(size_t hour) const;
  bool in_nichemapr_active_period(size_t hour) const;  // as ECTOTHERM.f
  double soil_temperature_C(const MicrohabitatPlace& retreat, size_t hour) const;
  Place nichemapr_burrow(size_t hour) const;  // SELDEP.f
  bool acceptable(const Option& option) const;
  bool better(const Option& a, const Option& b) const;  // a strictly better than b
  Place surface_place(double shade_percent, const Posture& posture) const;

  const Parameters& parameters_;
  const FrogModel& model_;
  const PlaceConditions& places_;
  Place default_place_;
  std::vector<MicrohabitatPlace> retreats_;  // shallowest first
  double target_low_C_, target_high_C_;
  bool recovering_ = false;  // below the minimum hydration, until back at resume_hydration
  long predictions_ = 0;
  std::vector<Option>* log_ = nullptr;
};

}  // namespace frog

#endif
