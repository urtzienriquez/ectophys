#include "energy_budget.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

#include "../numerics/ode_solver.h"
#include "../numerics/root_finding.h"
#include "../physics/constants.h"

namespace ectophys {

namespace {

// the variables integrated, and the powers integrated with them
enum Variable { reserve_v, length_v, maturity_v, reproduction_v, ageing_v, hazard_v, survival_v, number_of_variables };
enum Power { mobilisation_p, somatic_p, maturity_maintenance_p, growth_p, allocation_p, number_of_powers };

// the longest step of the fixed-step integration of advance(), physiological days: the
// fastest rate of the model, v / L, is of the order of days even for a hatchling
const double step_max_d = 1.0 / 24.0;

void check_positive(double value, const char* name) {
  if (!(value > 0.0)) throw std::invalid_argument(std::string(name) + " must be positive");
}

void check_fraction(double value, const char* name) {
  if (!(value > 0.0 && value < 1.0)) throw std::invalid_argument(std::string(name) + " must be between 0 and 1");
}

// The species zoomed by DEB's covariation rules (Kooijman 2010, section 8.2), with the zoom
// factor z of deb_zoom (NicheMapR's z.mult): the surface-specific rates scale with z, the
// maturity levels with z^3 and the egg with z^4; the intensive parameters (v, kappa, [p_M],
// [E_G], k_J, the temperatures, the ageing) do not change:
//   {p_Am}, {p_Xm} -> z {p_Am}, z {p_Xm};  E_H^b, E_H^j, E_H^GS42, E_H^p -> z^3 E_H;
//   E_0 (when given) -> z^4 E_0 (computed, it follows from the other parameters)
Parameters zoomed(const Parameters& given) {
  if (given.deb_zoom == 1.0) return given;
  if (!(given.deb_zoom > 0.0) || !std::isfinite(given.deb_zoom)) throw std::invalid_argument("deb_zoom must be positive");
  Parameters p = given;
  const double z = given.deb_zoom, z3 = z * z * z;
  p.deb_p_Am *= z;
  p.deb_p_Xm *= z;
  p.deb_E_Hb *= z3;
  p.deb_E_Hj *= z3;
  p.deb_E_Hc *= z3;
  p.deb_E_Hp *= z3;
  p.deb_E_0 *= z3 * z;
  return p;
}

}  // namespace

struct EnergyBudget::Rates {
  double d[number_of_variables];
  double power[number_of_powers];
};

EnergyBudget::EnergyBudget(const Parameters& given) : parameters_(zoomed(given)), mass_balance_(parameters_) {
  const Parameters& p = parameters_;  // zoomed (deb_zoom)
  check_positive(p.deb_p_Am, "deb_p_Am");
  check_positive(p.deb_v, "deb_v");
  check_positive(p.deb_p_M, "deb_p_M");
  check_positive(p.deb_E_G, "deb_E_G");
  check_positive(p.deb_E_Hb, "deb_E_Hb");
  check_positive(p.deb_del_M, "deb_del_M");
  check_fraction(p.deb_kap, "deb_kap");
  check_fraction(p.deb_kap_X, "deb_kap_X");
  if (!(p.deb_kap_R > 0.0 && p.deb_kap_R <= 1.0)) {
    throw std::invalid_argument("deb_kap_R must be in (0, 1]");
  }
  if (!(p.deb_E_Hp > p.deb_E_Hb)) {
    throw std::invalid_argument("deb_E_Hp must exceed deb_E_Hb");
  }
  // f above 1: food better than the reference f = 1 of the parameters (as the f of an
  // Add-my-Pet data set, e.g. f = 1.29 in Romoli et al. 2025)
  if (!(p.deb_f >= 0.0 && std::isfinite(p.deb_f))) throw std::invalid_argument("deb_f must be at least 0 and finite");
  if (!(p.deb_X >= 0.0)) throw std::invalid_argument("deb_X (food density) must be at least 0 (inf = unlimited)");
  if (!(p.deb_K > 0.0)) throw std::invalid_argument("deb_K (half-saturation coefficient) must be positive");
  constant_food_f_ = functional_response(p, p.deb_X);
  if (p.deb_clutch_size < 1.0) throw std::invalid_argument("deb_clutch_size must be at least 1");
  if (p.deb_reproduction != "clutches" && p.deb_reproduction != "continuous") {
    throw std::invalid_argument("deb_reproduction must be clutches or continuous");
  }
  continuous_reproduction_ = p.deb_reproduction == "continuous";
  if (p.deb_c_T != "tempcorr" && p.deb_c_T != "tempcorr_old") {
    throw std::invalid_argument("deb_c_T must be tempcorr or tempcorr_old");
  }
  tempcorr_old_ = p.deb_c_T == "tempcorr_old";
  if (p.deb_model != "std" && p.deb_model != "romoli") throw std::invalid_argument("deb_model must be std or romoli");
  model_ = p.deb_model == "romoli" ? DebModel::romoli : DebModel::standard;
  if (model_ == DebModel::romoli) {
    if (!(p.deb_E_Hb < p.deb_E_Hc && p.deb_E_Hc < p.deb_E_Hj && p.deb_E_Hj < p.deb_E_Hp)) {
      throw std::invalid_argument("deb = romoli needs deb_E_Hb < deb_E_Hc < deb_E_Hj < deb_E_Hp");
    }
    if (!(p.deb_kap_V > 0.0 && p.deb_kap_V <= 1.0)) throw std::invalid_argument("deb_kap_V must be in (0, 1]");
    if (!std::isfinite(p.deb_b_N)) throw std::invalid_argument("deb_b_N must be finite");
  }
  // compound parameters: [E_m] = {p_Am} / v, g = [E_G] / (kappa [E_m]),
  // L_m = kappa {p_Am} / [p_M], L_T = {p_T} / [p_M]
  reserve_density_max_ = p.deb_p_Am / p.deb_v;
  investment_ratio_ = p.deb_E_G / (p.deb_kap * reserve_density_max_);
  length_max_ = p.deb_kap * p.deb_p_Am / p.deb_p_M;
  length_heating_ = p.deb_p_T / p.deb_p_M;
  standard_ = {p.deb_kap, investment_ratio_, length_max_, false};

  egg_reserve_J_ = p.deb_E_0;
  if (egg_reserve_J_ <= 0.0) {
    // E_0 such that the reserve density at birth is that of the mother, e_b = f (the
    // maternal effect of DEB theory, Kooijman 2010 section 2.6.2): Brent's method from a
    // bracket whose lower end, E_H^b / (1 - kappa), is too little to reach birth
    const double target = std::max(constant_food_f_, 1.0e-3);
    auto excess = [&](double egg) { return reserve_density_at_birth(egg) - target; };
    double lower = p.deb_E_Hb / (1.0 - p.deb_kap), upper = 2.0 * lower;
    double f_lower = excess(lower), f_upper = excess(upper);
    for (int i = 0; i < 60 && f_upper < 0.0; ++i) {
      lower = upper;
      f_lower = f_upper;
      upper *= 2.0;
      f_upper = excess(upper);
    }
    if (f_upper < 0.0) throw std::runtime_error("DEB: no egg reserve E_0 reaches birth with these parameters");
    egg_reserve_J_ = brent_root(excess, lower, f_lower, upper, f_upper, 1.0e-10 * upper);
  }
}

double EnergyBudget::temperature_correction(double temperature_C) const {
  const Parameters& p = parameters_;
  const double t = celsius_to_kelvin(temperature_C);
  const double reference = p.deb_T_ref, low = p.deb_T_L, high = p.deb_T_H;
  // the decline terms exp(T_AL / T - T_AL / T_L) and exp(T_AH / T_H - T_AH / T)
  auto below = [&](double temperature) {
    return p.deb_T_AL > 0.0 ? std::exp(p.deb_T_AL / temperature - p.deb_T_AL / low) : 0.0;
  };
  auto above = [&](double temperature) {
    return p.deb_T_AH > 0.0 ? std::exp(p.deb_T_AH / high - p.deb_T_AH / temperature)
                                        : 0.0;
  };
  const double arrhenius = std::exp(p.deb_T_A / reference - p.deb_T_A / t);
  if (tempcorr_old_) {
    // Eqs. 1.2 and 1.3 as printed, with s' = 1 / s of Eq. 1.3 (energy_budget.h):
    //   c_T = exp(T_A / T_ref - T_A / T) s'(T_ref) / s'(T),  s' = 1 + below + above
    return arrhenius * (1.0 + below(reference) + above(reference)) / (1.0 + below(t) + above(t));
  }
  // tempcorr: (1 + below(T_ref)) / (1 + below(T)) at or under T_ref, the same with `above`
  // over it
  return t <= reference ? arrhenius * (1.0 + below(reference)) / (1.0 + below(t))
                        : arrhenius * (1.0 + above(reference)) / (1.0 + above(t));
}

int EnergyBudget::stage(const DebState& s) const {
  if (s.maturity_J < parameters_.deb_E_Hb) return 0;
  return s.maturity_J < parameters_.deb_E_Hp ? 1 : 2;
}

bool EnergyBudget::climax(const DebState& s) const {
  const Parameters& p = parameters_;
  return model_ == DebModel::romoli && s.maturity_J >= p.deb_E_Hc && s.maturity_J < p.deb_E_Hj;
}

EnergyBudget::Allocation EnergyBudget::allocation(double maturity_J, double temperature_C) const {
  const Parameters& p = parameters_;
  if (model_ == DebModel::standard || maturity_J < p.deb_E_Hb || maturity_J >= p.deb_E_Hj) return standard_;
  // romoli, from birth (Gosner stage 25) to the end of the climax (46); the climax from E_H^GS42
  Allocation a = standard_;
  a.climax = maturity_J >= p.deb_E_Hc;
  if (p.deb_b_N != 0.0) {
    // kappa(T) = 1 / (1 + (1 - kappa) / kappa exp(-b_N (T_ref - T) / T_ref))  (Romoli et al. Eq. 6)
    const double t = celsius_to_kelvin(temperature_C);
    a.kappa = 1.0 / (1.0 + (1.0 - p.deb_kap) / p.deb_kap * std::exp(-p.deb_b_N * (p.deb_T_ref - t) / p.deb_T_ref));
    // g = [E_G] / (kappa [E_m]), L_m = kappa {p_Am} / [p_M]
    a.investment_ratio = p.deb_E_G / (a.kappa * reserve_density_max_);
    a.length_max = a.kappa * p.deb_p_Am / p.deb_p_M;
  }
  return a;
}

EnergyBudget::Rates EnergyBudget::derivatives(const double* y, double assimilation_J_d, int stage,
                                              double correction, const Allocation& a) const {
  const Parameters& p = parameters_;
  const double em = reserve_density_max_, g = a.investment_ratio, lm = a.length_max, lt = length_heating_;
  const double v = p.deb_v, kappa = a.kappa;
  const double reserve = std::max(y[reserve_v], 0.0), length = std::max(y[length_v], 0.0);
  const double l2 = length * length, l3 = l2 * length;
  Rates r{};
  // Eq. 2.12, printed for densities, [p_C] = [E] ([E_G] v / L + [p_S]) / (kappa [E] + [E_G]);
  // here for the amounts, finite at L = 0 (energy_budget.h):
  //   p_C = L^2 E [E_m] v (g + (L + L_T) / L_m) / (E + g [E_m] L^3)
  const double denominator = reserve + g * em * l3;
  const double mobilisation_per_l2 = denominator > 0.0 ? reserve * em * v * (g + (length + lt) / lm) / denominator : 0.0;
  const double mobilisation = mobilisation_per_l2 * l2;
  // p_S = [p_M] L^3 + {p_T} L^2;  p_J = k_J min(E_H, E_H^p)
  const double somatic = p.deb_p_M * l3 + p.deb_p_T * l2;
  const bool adult = stage == 2;
  const double maturity_maintenance =
      p.deb_k_J * (adult ? p.deb_E_Hp : std::max(y[maturity_v], 0.0));
  // kappa rule: kappa p_C - p_S to growth, (1 - kappa) p_C - p_J to maturation or the buffer
  const double growth = kappa * mobilisation - somatic;
  const double allocation = (1.0 - kappa) * mobilisation - maturity_maintenance;
  r.d[reserve_v] = assimilation_J_d - mobilisation;  // dE/dt = p_A - p_C
  double from_buffer = 0.0, burnt = 0.0;  // deficits paid from E_R or by burning structure
  if (a.climax) {
    // romoli, the climax (no food): structure recycled to reserve at E / V constant,
    // p_L = (E p_G / [E_G] + V p_C) / (E + [E_G] kappa_V V)  (Romoli et al. Eq. 4), p_G = kappa p_C - p_S;
    // dE/dt = -p_C + kappa_V [E_G] p_L (Eq. 1), dV/dt = p_G / [E_G] - p_L (Eq. 2)
    const double recycled = (reserve * growth / p.deb_E_G + l3 * mobilisation) /
                            (reserve + p.deb_E_G * p.deb_kap_V * l3);
    r.d[reserve_v] += p.deb_kap_V * p.deb_E_G * recycled;
    r.d[length_v] = length > 0.0 ? (growth / p.deb_E_G - recycled) / (3.0 * l2) : 0.0;
    if (growth > 0.0) r.power[growth_p] = growth;
  } else if (growth >= 0.0) {
    // Eq. 2.21, printed dV/dt = r V; here the kappa rule it follows from (energy_budget.h),
    // dL/dt = (kappa p_C - p_S) / (3 [E_G] L^2), finite at L = 0
    r.d[length_v] = (kappa * mobilisation_per_l2 - p.deb_p_M * length -
                     p.deb_p_T) / (3.0 * p.deb_E_G);
    r.power[growth_p] = growth;
  } else if (adult && y[reproduction_v] > 0.0) {
    from_buffer = -growth;
  } else {
    burnt = -growth;
  }
  if (adult) {
    if (allocation < 0.0 && y[reproduction_v] <= 0.0) {
      burnt -= allocation;  // maturity maintenance not covered: structure pays
    } else {
      // dE_R/dt = kappa_R p_R: the rest, (1 - kappa_R) p_R, is the overhead of
      // reproduction and is dissipated (a negative p_R is paid from the buffer 1:1)
      r.d[reproduction_v] = allocation > 0.0 ? p.deb_kap_R * allocation : allocation;
    }
    r.d[reproduction_v] -= from_buffer;
  } else {
    r.d[maturity_v] = allocation;  // dE_H/dt (negative: rejuvenation)
  }
  if (burnt > 0.0 && length > 0.0) {
    r.d[length_v] = -burnt / (mass_balance_.structure_energy_J_cm3 * 3.0 * l2);
  }
  // ageing after birth, Eq. 6.2, printed dq/dt = (q L^3 / L_m^3 s_G + h_a) e (v / L - r) - r q,
  // dh/dt = q - r h; here with r = (dV/dt) / V = 3 (dL/dt) / L, h_a c^2, and the hazard and
  // survival in real time (c the mean temperature correction; energy_budget.h)
  if (stage >= 1 && length > 0.0) {
    const double c = std::max(correction, 1.0e-12);
    const double specific_growth = 3.0 * r.d[length_v] / length;
    const double e = reserve / (em * l3);
    const double q = y[ageing_v], h = y[hazard_v];
    const double lm_ageing = length_max_;
    r.d[ageing_v] = (q * (l3 / (lm_ageing * lm_ageing * lm_ageing)) * p.deb_s_G + p.deb_h_a * c * c) * e *
                        (v / length - specific_growth) -
                    specific_growth * q;
    r.d[hazard_v] = q / c - specific_growth * h;
    r.d[survival_v] = -h * y[survival_v] / c;
  }
  r.power[mobilisation_p] = mobilisation;
  r.power[somatic_p] = somatic;
  r.power[maturity_maintenance_p] = maturity_maintenance;
  r.power[allocation_p] = allocation;
  return r;
}

// The mean assimilation (J/d) over a step of tau physiological days in which the animal
// forages or not; with a stomach, the stomach is updated.
double EnergyBudget::assimilation_and_stomach(DebState& s, double tau, bool foraging, double food_f,
                                              double& eaten_J) const {
  const Parameters& p = parameters_;
  const double l2 = s.length_cm * s.length_cm;
  if (!p.deb_gut) {
    // Eq. 2.3, as printed p_A = {p_Am} f L^2, f = X / (K + X); here while foraging, with
    // f = deb_f X / (X + K) (energy_budget.h)
    const double assimilation = (foraging ? p.deb_p_Am * food_f * l2 : 0.0);
    eaten_J = assimilation / p.deb_kap_X * tau;
    return assimilation;
  }
  // stomach: ingestion I = {p_Xm} f L^2 while foraging, processing D = {p_Am} L^2 / kappa_X,
  // capacity [E_sm] L^3; the stomach content changes at I - D until it is full (then
  // the animal eats only what is processed) or empty (then the gut processes what is eaten)
  const double ingestion = (foraging ? p.deb_p_Xm * food_f * l2 : 0.0);
  const double processing = p.deb_p_Am * l2 / p.deb_kap_X;
  const double capacity = p.deb_E_sm * l2 * s.length_cm;
  const double content = std::min(std::max(s.stomach_J, 0.0), capacity);
  const double net = ingestion - processing;
  double processed;
  if (net >= 0.0) {
    processed = processing * tau;
    const double to_full = net > 0.0 ? (capacity - content) / net : tau;
    if (to_full < tau) {
      eaten_J = ingestion * to_full + processing * (tau - to_full);
      s.stomach_J = capacity;
    } else {
      eaten_J = ingestion * tau;
      s.stomach_J = content + net * tau;
    }
  } else {
    eaten_J = ingestion * tau;
    const double to_empty = content / -net;
    if (to_empty < tau) {
      processed = processing * to_empty + ingestion * (tau - to_empty);
      s.stomach_J = 0.0;
    } else {
      processed = processing * tau;
      s.stomach_J = content + net * tau;
    }
  }
  return p.deb_kap_X * processed / tau;
}

DebStep EnergyBudget::advance(DebState& s, double tau, bool foraging, double correction, double food_f,
                              double temperature_C) const {
  const Parameters& p = parameters_;
  DebStep total;
  if (!(tau > 0.0)) return total;
  const double reserve_start = s.reserve_J + s.reproduction_J;
  const double structure_start = s.length_cm * s.length_cm * s.length_cm;
  const int steps = std::max(1, static_cast<int>(std::ceil(tau / step_max_d - 1.0e-9)));
  const double h = tau / steps;
  for (int k = 0; k < steps; ++k) {
    const int stage_now = stage(s);
    const Allocation a = allocation(s.maturity_J, temperature_C);
    double eaten = 0.0;  // no food for the embryo, nor in the climax (romoli)
    const double assimilation =
        stage_now == 0 || a.climax ? 0.0 : assimilation_and_stomach(s, h, foraging, food_f, eaten);
    double y[number_of_variables] = {s.reserve_J, s.length_cm, s.maturity_J, s.reproduction_J,
                                     s.ageing_acceleration, s.hazard_per_d, s.survival};
    // classical Runge-Kutta step, p_A constant over the step
    double stage_y[number_of_variables];
    const Rates k1 = derivatives(y, assimilation, stage_now, correction, a);
    for (int i = 0; i < number_of_variables; ++i) stage_y[i] = y[i] + 0.5 * h * k1.d[i];
    const Rates k2 = derivatives(stage_y, assimilation, stage_now, correction, a);
    for (int i = 0; i < number_of_variables; ++i) stage_y[i] = y[i] + 0.5 * h * k2.d[i];
    const Rates k3 = derivatives(stage_y, assimilation, stage_now, correction, a);
    for (int i = 0; i < number_of_variables; ++i) stage_y[i] = y[i] + h * k3.d[i];
    const Rates k4 = derivatives(stage_y, assimilation, stage_now, correction, a);
    for (int i = 0; i < number_of_variables; ++i) {
      y[i] += h / 6.0 * (k1.d[i] + 2.0 * k2.d[i] + 2.0 * k3.d[i] + k4.d[i]);
    }
    double power[number_of_powers];
    for (int i = 0; i < number_of_powers; ++i) {
      power[i] = h / 6.0 * (k1.power[i] + 2.0 * k2.power[i] + 2.0 * k3.power[i] + k4.power[i]);
    }
    s.reserve_J = std::max(y[reserve_v], 0.0);
    s.length_cm = std::max(y[length_v], 0.0);
    s.maturity_J = y[maturity_v];
    s.reproduction_J = std::max(y[reproduction_v], 0.0);
    s.ageing_acceleration = std::max(y[ageing_v], 0.0);
    s.hazard_per_d = std::max(y[hazard_v], 0.0);
    s.survival = std::min(std::max(y[survival_v], 0.0), 1.0);
    // puberty within the step: the maturation beyond E_H^p goes to the buffer (kappa_R)
    if (stage_now == 1 && s.maturity_J > p.deb_E_Hp) {
      s.reproduction_J += p.deb_kap_R * (s.maturity_J - p.deb_E_Hp);
      s.maturity_J = p.deb_E_Hp;
    }
    total.assimilation_J += assimilation * h;
    total.food_eaten_J += eaten;
    total.mobilisation_J += power[mobilisation_p];
    total.somatic_maintenance_J += power[somatic_p];
    total.maturity_maintenance_J += power[maturity_maintenance_p];
    total.growth_J += power[growth_p];
    total.allocation_J += power[allocation_p];
  }
  if (stage(s) >= 1 && s.length_cm > 0.0 &&
      s.reserve_J < 0.1 * reserve_density_max_ * s.length_cm * s.length_cm * s.length_cm) {
    s.starved = true;  // e < 0.1
  }
  total.reserve_change_J = s.reserve_J + s.reproduction_J - reserve_start;
  total.structure_change_cm3 = s.length_cm * s.length_cm * s.length_cm - structure_start;
  total.mass = mass_balance_.fluxes(total.assimilation_J, total.reserve_change_J, total.structure_change_cm3);
  return total;
}

DebStep EnergyBudget::rates(const DebState& s, bool foraging, double food_f, double temperature_C) const {
  const Parameters& p = parameters_;
  const int stage_now = stage(s);
  const Allocation a = allocation(s.maturity_J, temperature_C);
  const double l2 = s.length_cm * s.length_cm;
  double assimilation = 0.0, eaten = 0.0;
  if (stage_now >= 1 && !a.climax) {
    if (!p.deb_gut) {
      assimilation = (foraging ? p.deb_p_Am * food_f * l2 : 0.0);
      eaten = assimilation / p.deb_kap_X;
    } else {
      const double ingestion = (foraging ? p.deb_p_Xm * food_f * l2 : 0.0);
      const double processing = p.deb_p_Am * l2 / p.deb_kap_X;
      const double capacity = p.deb_E_sm * l2 * s.length_cm;
      const bool has_food = s.stomach_J > 0.0 || ingestion >= processing;
      assimilation = p.deb_kap_X * (has_food ? processing : ingestion);
      eaten = s.stomach_J >= capacity ? std::min(ingestion, processing) : ingestion;
    }
  }
  const double y[number_of_variables] = {s.reserve_J, s.length_cm, s.maturity_J, s.reproduction_J,
                                         s.ageing_acceleration, s.hazard_per_d, s.survival};
  const Rates r = derivatives(y, assimilation, stage_now, 1.0, a);
  DebStep step;
  step.assimilation_J = assimilation;
  step.food_eaten_J = eaten;
  step.mobilisation_J = r.power[mobilisation_p];
  step.somatic_maintenance_J = r.power[somatic_p];
  step.maturity_maintenance_J = r.power[maturity_maintenance_p];
  step.growth_J = r.power[growth_p];
  step.allocation_J = r.power[allocation_p];
  step.reserve_change_J = r.d[reserve_v] + r.d[reproduction_v];
  step.structure_change_cm3 = 3.0 * l2 * r.d[length_v];
  step.mass = mass_balance_.fluxes(step.assimilation_J, step.reserve_change_J, step.structure_change_cm3);
  return step;
}

bool EnergyBudget::spawn(DebState& s) const {
  const Parameters& p = parameters_;
  // continuous (males): the whole buffer released, E_R -> 0
  if (continuous_reproduction_) {
    if (stage(s) < 2 || !(s.reproduction_J > 0.0)) return false;
    s.reproduction_released_J += s.reproduction_J;
    s.reproduction_J = 0.0;
    return true;
  }
  // a clutch of n eggs when E_R > n E_0 (the buffer holds kappa_R of what was allocated)
  const double clutch_energy = p.deb_clutch_size * egg_reserve_J_;
  if (stage(s) < 2 || s.reproduction_J <= clutch_energy) return false;
  s.reproduction_J -= clutch_energy;
  s.eggs += p.deb_clutch_size;
  s.clutches += 1.0;
  return true;
}

DebMasses EnergyBudget::masses(const DebState& s) const {
  const Parameters& p = parameters_;
  const MassBalance& m = mass_balance_;
  DebMasses w;
  // structure at the density of the body (g/cm3), reserve at that of water (Add-my-Pet)
  w.structure_g = p.body_density_kg_m3 / 1000.0 * s.length_cm * s.length_cm * s.length_cm;
  // reserve and buffer: E / mu_E w_E / d_E; stomach: E_s / mu_X w_X / d_X
  w.reserve_g = s.reserve_J / p.deb_mu_E * m.molar_mass_reserve / p.deb_d_E;
  w.reproduction_g = s.reproduction_J / p.deb_mu_E * m.molar_mass_reserve / p.deb_d_E;
  w.stomach_g = s.stomach_J / p.deb_mu_X * m.molar_mass_food / p.deb_d_X;
  w.total_g = w.structure_g + w.reserve_g + w.reproduction_g + w.stomach_g;
  return w;
}

// The embryo from an egg of reserve E_0 integrated (Dormand-Prince) to birth; returns e
// at birth, or 0 when the egg never reaches birth.
double EnergyBudget::reserve_density_at_birth(double egg_reserve_J) const {
  DebState egg;
  egg.reserve_J = egg_reserve_J;
  const Parameters& p = parameters_;
  auto rhs = [&](double, const std::vector<double>& y, std::vector<double>& dydt) {
    const Rates r = derivatives(y.data(), 0.0, 0, 1.0, standard_);
    dydt.assign(r.d, r.d + number_of_variables);
  };
  auto unborn = [&](const std::vector<double>& y) { return p.deb_E_Hb - y[maturity_v]; };
  SolverOptions options;
  options.relative_tolerance.assign(7, 1.0e-10);
  options.absolute_tolerance = {1.0e-10 * egg_reserve_J, 1.0e-12, 1.0e-10 * p.deb_E_Hb, 1.0, 1.0, 1.0, 1.0};
  options.initial_step = 1.0e-3;
  options.maximum_step = 5.0;
  options.minimum_step = 1.0e-12;
  OdeIntegrator embryo(rhs, unborn, {egg_reserve_J, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0}, 0.0, options);
  if (embryo.advance_to(1.0e5) != OdeIntegrator::Outcome::event) return 0.0;
  const std::vector<double>& y = embryo.state();
  return y[reserve_v] / (reserve_density_max_ * y[length_v] * y[length_v] * y[length_v]);
}

DebState EnergyBudget::born_from_egg() const {
  const Parameters& p = parameters_;
  auto rhs = [&](double, const std::vector<double>& y, std::vector<double>& dydt) {
    const Rates r = derivatives(y.data(), 0.0, 0, 1.0, standard_);
    dydt.assign(r.d, r.d + number_of_variables);
  };
  auto unborn = [&](const std::vector<double>& y) { return p.deb_E_Hb - y[maturity_v]; };
  SolverOptions options;
  options.relative_tolerance.assign(7, 1.0e-10);
  options.absolute_tolerance = {1.0e-10 * egg_reserve_J_, 1.0e-12, 1.0e-10 * p.deb_E_Hb, 1.0, 1.0, 1.0, 1.0};
  options.initial_step = 1.0e-3;
  options.maximum_step = 5.0;
  options.minimum_step = 1.0e-12;
  OdeIntegrator embryo(rhs, unborn, {egg_reserve_J_, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0}, 0.0, options);
  if (embryo.advance_to(1.0e5) != OdeIntegrator::Outcome::event) {
    throw std::runtime_error("DEB: the egg never reaches birth (deb_E_0 too small)");
  }
  const std::vector<double>& y = embryo.state();
  DebState s;
  s.reserve_J = y[reserve_v];
  s.length_cm = y[length_v];
  s.maturity_J = p.deb_E_Hb;
  return s;
}

// From birth to puberty at constant food (foraging all the time, without stomach), at T_ref.
DebState EnergyBudget::grown_to_puberty() const {
  const Parameters& p = parameters_;
  const DebState birth = born_from_egg();
  const double assimilation_per_l2 = p.deb_p_Am * constant_food_f_;
  const double reference_C = p.deb_T_ref - celsius_to_kelvin(0.0);
  auto rhs = [&](double, const std::vector<double>& y, std::vector<double>& dydt) {
    // at T_ref; romoli: no food in the climax
    const Allocation a = allocation(y[maturity_v], reference_C);
    const double assimilation = a.climax ? 0.0 : assimilation_per_l2 * y[length_v] * y[length_v];
    const Rates r = derivatives(y.data(), assimilation, 1, 1.0, a);
    dydt.assign(r.d, r.d + number_of_variables);
  };
  auto immature = [&](const std::vector<double>& y) { return p.deb_E_Hp - y[maturity_v]; };
  SolverOptions options;
  options.relative_tolerance.assign(7, 1.0e-10);
  options.absolute_tolerance = {1.0e-10 * egg_reserve_J_, 1.0e-12, 1.0e-10 * p.deb_E_Hp, 1.0,
                                1.0e-20, 1.0e-16, 1.0e-12};
  options.initial_step = 1.0e-3;
  options.maximum_step = 5.0;
  options.minimum_step = 1.0e-12;
  OdeIntegrator juvenile(rhs, immature, {birth.reserve_J, birth.length_cm, birth.maturity_J, 0.0, 0.0, 0.0, 1.0}, 0.0,
                         options);
  if (juvenile.advance_to(1.0e6) != OdeIntegrator::Outcome::event) {
    throw std::runtime_error("DEB: puberty is never reached at the food of deb_f and deb_X");
  }
  const std::vector<double>& y = juvenile.state();
  DebState s;
  s.reserve_J = y[reserve_v];
  s.length_cm = y[length_v];
  s.maturity_J = p.deb_E_Hp;
  s.ageing_acceleration = y[ageing_v];
  s.hazard_per_d = y[hazard_v];
  s.survival = y[survival_v];
  return s;
}

DebState EnergyBudget::initial_state() const {
  const Parameters& p = parameters_;
  DebState s;
  if (p.deb_start == "egg") {
    s.reserve_J = egg_reserve_J_;
    return s;
  }
  if (p.deb_start == "birth") {
    s = born_from_egg();
  } else if (p.deb_start == "puberty") {
    s = grown_to_puberty();
  } else if (p.deb_start == "given") {
    check_positive(p.deb_structure_initial_cm3, "deb_structure_initial_cm3");
    s.length_cm = std::cbrt(p.deb_structure_initial_cm3);
    s.reserve_J = p.deb_reserve_scaled_initial * reserve_density_max_ * p.deb_structure_initial_cm3;
    s.maturity_J = p.deb_maturity_initial_J;
    s.reproduction_J = p.deb_reproduction_initial_J;
  } else {
    throw std::invalid_argument("deb_start must be egg, birth, puberty or given");
  }
  s.stomach_J = p.deb_stomach_initial_J;
  return s;
}

}  // namespace ectophys
