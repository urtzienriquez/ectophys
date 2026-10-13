// Behavioural thermoregulation and hydroregulation. Once per hour the animal chooses where
// to be for the hour: a place, which is a microhabitat (the surface, the water or a
// retreat at a soil node), the shade at the surface and a posture. The choice is split in
// two, each a named rule set (parameters of the animal): behaviour_active, in the active
// periods, says whether the animal stays at the surface (and how) or shelters;
// behaviour_shelter says which refuge it takes when it shelters (outside its active
// periods, or when the active rules send it to shelter). Its refuges are the parameter
// refuges, in order: soil (the retreats, shallowest first) and water.
//
// behaviour_active = "target_range": the animal keeps its body temperature within a target
// range,
//   T_pref - (1 - p)(T_pref - VT_min)  to  T_pref + (1 - p)(VT_max - T_pref)
// (p = temperature_precision), and its hydration above a voluntary minimum (until
// back at hydration_resume once it has fallen below it).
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
//   5. a refuge, chosen by behaviour_shelter.
// If none has, the option with the smallest shortfall in the need with priority is taken
// (ties: the other need, then the order above). Outside its active periods (day,
// twilight, night) the animal shelters.
//
// behaviour_active = "thresholds": the thermoregulation of the ectotherm model of NicheMapR
// (Kearney and Porter 2020), taken from its source code, compares the steady-state body
// temperature T_ss of each option (the full steady state of the model, at the start of the
// hour) with thresholds:
//   1. an animal in a burrow colder than T_RB_min (temperature_emergence_min_C) stays
//      underground (shelters);
//   2. outside its active periods it shelters;
//   3. at the surface, in the open and the posture of the parameters: between VT_min and
//      T_pref it stays; too hot, it turns parallel to the sun (if above VT_max), then takes
//      the least shade, in steps of shade_step_percent, that brings it to T_pref, at maximum
//      shade tolerates up to VT_max, and above it goes underground; too cold, it stays
//      (basking) above T_B_min (temperature_basking_min_C), else turns normal to the
//      sun and goes underground if still below T_B_min; with the sun below the horizon,
//      it stays between T_B_min and VT_max, goes underground above it, and below T_B_min
//      turns normal to the sun, then takes the least shade (less cold sky) that brings it
//      to T_B_min, else goes underground (shelters).
// When it turns normal to the sun because it is too cold, it is also pressed against the
// ground (contact area x 1.2) if the ground is warmer than its body, and it keeps that
// posture in the next hours until its body reaches VT_min. An animal that is active only
// at twilight may be at the surface at every hour, and one without refuges stays at the
// surface where it would go underground. All of this is NicheMapR's behaviour.
//
// behaviour_shelter = "first_in_range": the first refuge, in the order of the refuges, with
// no shortfall (an animal underground moves up or down every hour as conditions change),
// its usual place first if that is a refuge; if none has, as for the active rules.
// behaviour_shelter = "wettest": the refuge with the wettest soil (highest soil water
// potential; the water is 0) among those whose predicted temperature is between CT_min and
// CT_max (outside them, the closest to them), its usual place included if that is a refuge.
// behaviour_shelter = "thresholds" (NicheMapR): the shallowest retreat whose soil is
// between CT_min and CT_max - (CT_max - VT_max) / 2, or the deepest one (no water).

#ifndef ECTOPHYS_BEHAVIOUR_BEHAVIOUR_H
#define ECTOPHYS_BEHAVIOUR_BEHAVIOUR_H

#include <string>
#include <vector>

#include "../body/geometry.h"
#include "../core/animal.h"
#include "../core/options.h"
#include "../io/parameters.h"
#include "../microhabitats/microhabitats.h"

namespace ectophys {

// Where the animal is during an hour.
struct Place {
  Microhabitat microhabitat;
  double shade_percent = 0.0;         // at the surface
  double water_depth_fraction = 0.0;  // in water: 0 at the surface, 1 at the bottom
  Posture posture;
};
// the position of a place for its conditions (PlaceConditions): the shade at the surface,
// the depth fraction in water
inline double position(const Place& place) {
  return place.microhabitat.kind == MicrohabitatKind::water ? place.water_depth_fraction : place.shade_percent;
}
bool same_place(const Place& a, const Place& b);
// whether the animal stays on the same soil (the time since contact goes on)
bool same_soil(const Place& a, const Place& b);
// a place in words, e.g. "the surface at 30% shade, parallel to the sun, water_conserving"
// (to explain choices; the body state by its name unless usual)
std::string describe_place(const Place& place, const Microclimate& climate, const ModelOptions& options);

class Behaviour {
 public:
  Behaviour(const Parameters& parameters, const Animal& animal, const PlaceConditions& places);

  // The place of the parameters (microhabitat, shade_percent and posture).
  const Place& default_place() const { return default_place_; }
  // The place of an animal in the water when the pond has dried (on_dry_pond = surface):
  // the dry bed, the surface at the shade of the parameters.
  Place dry_bed() const { return surface_place(parameters_.shade_percent, animal_.default_posture()); }

  // The place for the hour from time_s to next_time_s (hour = index of time_s in the
  // microclimate), given the body state at time_s, the current place and the time since
  // the animal came onto its soil.
  Place choose(size_t hour, double time_s, double next_time_s, double temperature_core_C,
               double body_mass_kg, const Place& current, double time_since_contact_s,
               const BodyNodes& nodes = BodyNodes{});

  // Whether the animal is active: in one of its active places (the surface, the water),
  // within its voluntary temperatures and above its voluntary minimum hydration.
  bool active(const Place& place, double temperature_core_C, double body_mass_kg) const;

  long predictions() const { return predictions_; }  // options predicted so far

  // An option and its prediction for the end of the hour.
  struct Option {
    Place place;
    double temperature_predicted_C;  // T_c at the end of the hour
    double hydration_predicted;      // theta at the end of the hour
    double temperature_shortfall_C;  // distance of T_c outside the target range, C
    double hydration_shortfall;      // distance of theta below its target
    double temperature_steady_C;     // T_ss of the linearised balance
  };
  // The record of a decision (explain_behaviour): every option predicted, with the step of
  // the rules that predicted it, and every step of the rules in words, in the order taken,
  // including the checks that predict nothing (the activity period, the emergence of the
  // threshold rules, the soil temperatures of NicheMapR's burrow depth).
  struct Explanation {
    struct Predicted {
      Option option;
      std::string step;
    };
    std::vector<Predicted> options;
    std::vector<std::string> steps;
  };
  // When set, choose() records its decisions in `explanation` (nullptr: no record, no cost).
  void explain(Explanation* explanation) { explanation_ = explanation; }
  // A satiated animal (the stomach of the DEB model is full enough, deb_stomach_satiation)
  // does not forage; with the threshold rules it goes to its burrow unless its body
  // temperature has reached T_pref and T_RB_min.
  void set_satiated(bool satiated) { satiated_ = satiated; }
  bool satiated() const { return satiated_; }
  // Takes over the state of the behaviour of another animal of the life cycle (the
  // hysteresis of the hydration target), when the animal changes stage or period.
  void carry_over(const Behaviour& other) { recovering_ = other.recovering_; }

 private:
  struct Hour;  // the time, state and current place of a decision
  // the options predicted in a decision: the best so far and that of the current place
  struct Search {
    Option best, current;
    bool have_best = false, have_current = false;
  };

  Option predict(const Hour& hour, const Place& place);
  Option predict_steady(const Hour& hour, const Place& place);  // the full steady state
  // predicts a place, keeps it in the search, and says whether it meets the targets
  bool consider(Search& search, const Hour& hour, const Place& place, Option* result = nullptr);
  // the best option of the search, or the current place if that is as good
  Place best_or_current(const Search& search, const Hour& hour) const;
  // The refuge for the hour by behaviour_shelter (`dry`: the water-conserving posture in
  // the retreats; `usual_first`: the usual place first if that is a refuge). False when
  // there is no refuge, or none meets the targets (first_in_range).
  bool choose_shelter(Search& search, const Hour& hour, bool dry, bool usual_first, Place& chosen);
  Place shelter(const Hour& hour);  // the refuge for the hour, or the best one
  bool can_shelter() const;         // whether the animal has a refuge for behaviour_shelter
  Place refuge_place(const Microhabitat& refuge, bool dry) const;
  Place water_place(double depth_fraction) const;  // in water at a depth, the posture of the parameters
  bool available(const Place& place, size_t hour) const;  // false for the water of a dry pond
  // the options at the surface (staying, a posture, the shade) and in the water (staying,
  // the depth) of the target-range rules: true, with the place, when one meets the targets;
  // `usual` is the option of the usual place (if it was predicted), `dry` is set when the
  // animal is short of water there
  bool surface_options(Search& search, const Hour& hour, const Option* usual, Place& chosen, bool& dry);
  bool water_options(Search& search, const Hour& hour, const Option* usual, Place& chosen, bool& dry);
  Place choose_by_thresholds(const Hour& hour);
  bool in_active_period(size_t hour) const;
  bool in_threshold_active_period(size_t hour) const;  // with the crepuscular rule
  double soil_temperature_C(const Microhabitat& retreat, size_t hour) const;
  Place burrow_by_soil_temperature(size_t hour) const;
  bool acceptable(const Option& option) const;
  bool better(const Option& a, const Option& b) const;  // a strictly better than b
  Place surface_place(double shade_percent, const Posture& posture) const;
  // the record of a decision, only when explaining
  bool explaining() const { return explanation_ != nullptr; }
  void note(const std::string& text) const { explanation_->steps.push_back(text); }
  std::string describe(const Place& place) const { return describe_place(place, places_.climate(), animal_.options()); }
  std::string verdict(const Option& option) const;  // the prediction of an option and how it meets the targets
  std::string period_of(size_t hour) const;         // the period of an hour and why

  const Parameters& parameters_;
  const Animal& animal_;
  const PlaceConditions& places_;
  Place default_place_;
  std::vector<Microhabitat> retreats_;  // the soil refuges, shallowest first
  std::vector<Microhabitat> refuges_;   // all refuges, in the order of the parameter refuges
  double target_low_C_, target_high_C_;
  double water_depth_min_ = 0.0, water_depth_max_ = 1.0;  // water_depth_range
  bool active_at_surface_ = true, active_in_water_ = false;  // active_places
  bool recovering_ = false;  // below the minimum hydration, until back at hydration_resume
  long predictions_ = 0;
  Explanation* explanation_ = nullptr;
  const char* step_ = "";  // the step of the rules whose options are being predicted
  bool satiated_ = false;
};

}  // namespace ectophys

#endif
