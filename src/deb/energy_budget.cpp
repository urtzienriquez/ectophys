#include "energy_budget.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

#include "../numerics/ode_solver.h"
#include "../numerics/root_finding.h"
#include "../physics/constants.h"

namespace ectophys
{

namespace
{

// the variables integrated, and the powers integrated with them
enum Variable
{
    reserve_v,
    length_v,
    maturity_v,
    reproduction_v,
    ageing_v,
    hazard_v,
    survival_v,
    batch_v,
    number_of_variables
};
enum Power
{
    mobilisation_p,
    somatic_p,
    maturity_maintenance_p,
    growth_p,
    allocation_p,
    number_of_powers
};

// the start states (egg to birth, birth to puberty) are integrated without the batch buffer,
// which is empty there: the variables before it
const int integrated_variables = batch_v;
struct WithBatch
{
    double y[number_of_variables] = {};
    explicit WithBatch(const std::vector<double> *integrated)
    {
        std::copy(integrated->begin(), integrated->end(), y);
    }
};

// the longest step of the fixed-step integration of advance(), physiological days: the
// fastest rate of the model, v / L, is of the order of days even for a hatchling
const double step_max_d = 1.0 / 24.0;

void check_positive(double value, const char *name)
{
    if (!(value > 0.0))
        throw std::invalid_argument(std::string(name) + " must be positive");
}

void check_fraction(double value, const char *name)
{
    if (!(value > 0.0 && value < 1.0))
        throw std::invalid_argument(std::string(name) + " must be between 0 and 1");
}

// The species zoomed by DEB's covariation rules (Kooijman 2010, section 8.2), with the zoom
// factor z of deb_zoom: the surface-specific rates scale with z, the
// maturity levels with z^3 and the egg with z^4; the intensive parameters (v, kappa, [p_M],
// [E_G], k_J, the temperatures, the ageing) do not change:
//   {p_Am}, {p_Xm} -> z {p_Am}, z {p_Xm};  E_H^b, E_H^j, E_H^GS42, E_H^p -> z^3 E_H;
//   E_0 (when given) -> z^4 E_0 (computed, it follows from the other parameters)
Parameters zoomed(const Parameters *given)
{
    if (given->deb_zoom == 1.0)
        return *given;
    if (!(given->deb_zoom > 0.0) || !std::isfinite(given->deb_zoom))
        throw std::invalid_argument("deb_zoom must be positive");
    Parameters p = *given;
    const double z = given->deb_zoom, z3 = z * z * z;
    p.deb_p_Am *= z;
    p.deb_p_Xm *= z;
    p.deb_E_Hb *= z3;
    p.deb_E_Hj *= z3;
    p.deb_E_Hc *= z3;
    p.deb_E_Hp *= z3;
    p.deb_E_0 *= z3 * z;
    p.deb_young_birth_maturity_J *= z3;
    return p;
}

struct Rates
{
    double d[number_of_variables];
    double power[number_of_powers];
    bool buffer_exhausted; // the batch drew the buffer's gain alone (reproduction.h)
};

Allocation allocation(const EnergyBudget *b, double maturity_J, double temperature_C)
{
    const Parameters &p = b->parameters;
    if (b->model == DebModel::standard || maturity_J < p.deb_E_Hb || maturity_J >= p.deb_E_Hj)
        return b->standard;
    // romoli, from birth (Gosner stage 25) to the end of the climax (46); the climax from E_H^GS42
    Allocation a = b->standard;
    a.climax = maturity_J >= p.deb_E_Hc;
    if (p.deb_b_N != 0.0)
    {
        // kappa(T) = 1 / (1 + (1 - kappa) / kappa exp(-b_N (T_ref - T) / T_ref))  (Romoli et al. Eq. 6)
        const double t = celsius_to_kelvin(temperature_C);
        a.kappa = 1.0 / (1.0 + (1.0 - p.deb_kap) / p.deb_kap * std::exp(-p.deb_b_N * (p.deb_T_ref - t) / p.deb_T_ref));
        // g = [E_G] / (kappa [E_m]), L_m = kappa {p_Am} / [p_M]
        a.investment_ratio = p.deb_E_G / (a.kappa * b->reserve_density_max);
        a.length_max = a.kappa * p.deb_p_Am / p.deb_p_M;
    }
    return a;
}

Rates derivatives(const EnergyBudget *b, const double *y, double assimilation_J_d, int stage, double correction,
                  const Allocation *a, const BatchFilling *filling = nullptr)
{
    const BatchFilling no_filling{}; // filling not given: no batch being filled
    if (!filling)
        filling = &no_filling;
    const Parameters &p = b->parameters;
    const double em = b->reserve_density_max, g = a->investment_ratio, lm = a->length_max, lt = b->length_heating;
    const double v = p.deb_v, kappa = a->kappa;
    const double reserve = std::max(y[reserve_v], 0.0), length = std::max(y[length_v], 0.0);
    const double l2 = length * length, l3 = l2 * length;
    Rates r{};
    // Eq. 2.12, printed for densities, [p_C] = [E] ([E_G] v / L + [p_S]) / (kappa [E] + [E_G]);
    // here for the amounts, finite at L = 0 (energy_budget.h):
    //   p_C = L^2 E [E_m] v (g + (L + L_T) / L_m) / (E + g [E_m] L^3)
    const double denominator = reserve + g * em * l3;
    const double mobilisation_per_l2 =
        denominator > 0.0 ? reserve * em * v * (g + (length + lt) / lm) / denominator : 0.0;
    const double mobilisation = mobilisation_per_l2 * l2;
    // p_S = [p_M] L^3 + {p_T} L^2;  p_J = k_J min(E_H, E_H^p)
    const double somatic = p.deb_p_M * l3 + p.deb_p_T * l2;
    const bool adult = stage == 2;
    const double maturity_maintenance = p.deb_k_J * (adult ? p.deb_E_Hp : std::max(y[maturity_v], 0.0));
    // kappa rule: kappa p_C - p_S to growth, (1 - kappa) p_C - p_J to maturation or the buffer
    const double growth = kappa * mobilisation - somatic;
    const double allocation = (1.0 - kappa) * mobilisation - maturity_maintenance;
    r.d[reserve_v] = assimilation_J_d - mobilisation; // dE/dt = p_A - p_C
    double from_buffer = 0.0, burnt = 0.0;            // deficits paid from E_R or by burning structure
    if (a->climax)
    {
        // romoli, the climax (no food): structure recycled to reserve at E / V constant,
        // p_L = (E p_G / [E_G] + V p_C) / (E + [E_G] kappa_V V)  (Romoli et al. Eq. 4), p_G = kappa p_C - p_S;
        // dE/dt = -p_C + kappa_V [E_G] p_L (Eq. 1), dV/dt = p_G / [E_G] - p_L (Eq. 2)
        const double recycled =
            (reserve * growth / p.deb_E_G + l3 * mobilisation) / (reserve + p.deb_E_G * p.deb_kap_V * l3);
        r.d[reserve_v] += p.deb_kap_V * p.deb_E_G * recycled;
        r.d[length_v] = length > 0.0 ? (growth / p.deb_E_G - recycled) / (3.0 * l2) : 0.0;
        if (growth > 0.0)
            r.power[growth_p] = growth;
    }
    else if (growth >= 0.0)
    {
        // Eq. 2.21, printed dV/dt = r V; here the kappa rule it follows from (energy_budget.h),
        // dL/dt = (kappa p_C - p_S) / (3 [E_G] L^2), finite at L = 0
        r.d[length_v] = (kappa * mobilisation_per_l2 - p.deb_p_M * length - p.deb_p_T) / (3.0 * p.deb_E_G);
        r.power[growth_p] = growth;
    }
    else if (adult && (y[reproduction_v] > 0.0 || y[batch_v] > 0.0))
    {
        from_buffer = -growth;
    }
    else
    {
        burnt = -growth;
    }
    if (adult)
    {
        // deficits are paid from the reproduction buffer, then from the batch buffer
        const bool buffer = y[reproduction_v] > 0.0, batch = y[batch_v] > 0.0;
        double &paying = buffer || !batch ? r.d[reproduction_v] : r.d[batch_v];
        if (allocation < 0.0 && !buffer && !batch)
        {
            burnt -= allocation; // maturity maintenance not covered: structure pays
        }
        else if (allocation < 0.0)
        {
            paying += allocation; // a negative p_R is paid 1:1
        }
        else
        {
            // dE_R/dt = kappa_R p_R: the rest, (1 - kappa_R) p_R, is the overhead of
            // reproduction and is dissipated
            r.d[reproduction_v] = p.deb_kap_R * allocation;
        }
        paying -= from_buffer;
        if (filling->on)
        {
            // the batch is prepared from the buffer (reproduction.h, batch_draw())
            const BatchInputs inputs{kappa,  em, v, g, p.deb_p_M / p.deb_E_G, p.deb_k_J * p.deb_E_Hp, length,
                                     y[reproduction_v], allocation, filling->lambda, filling->step_d};
            const BatchDraw draw = batch_draw(&b->reproduction, &inputs);
            r.d[reproduction_v] -= draw.rate_J_d;
            r.d[batch_v] += draw.rate_J_d;
            r.buffer_exhausted = draw.buffer_exhausted;
        }
    }
    else
    {
        r.d[maturity_v] = allocation; // dE_H/dt (negative: rejuvenation)
    }
    if (burnt > 0.0 && length > 0.0)
    {
        r.d[length_v] = -burnt / (b->mass_balance.structure_energy_J_cm3 * 3.0 * l2);
    }
    // ageing after birth, Eq. 6.2, printed dq/dt = (q L^3 / L_m^3 s_G + h_a) e (v / L - r) - r q,
    // dh/dt = q - r h; here with r = (dV/dt) / V = 3 (dL/dt) / L, h_a c^2, and the hazard and
    // survival in real time (c the mean temperature correction; energy_budget.h)
    if (stage >= 1 && length > 0.0)
    {
        const double c = std::max(correction, 1.0e-12);
        const double specific_growth = 3.0 * r.d[length_v] / length;
        const double e = reserve / (em * l3);
        const double q = y[ageing_v], h = y[hazard_v];
        const double lm_ageing = b->length_max;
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
double assimilation_and_stomach(const EnergyBudget *b, DebState *s, double tau, bool foraging, double food_f,
                                double *eaten_J)
{
    const Parameters &p = b->parameters;
    const double l2 = s->length_cm * s->length_cm;
    if (!p.deb_gut)
    {
        // Eq. 2.3, as printed p_A = {p_Am} f L^2, f = X / (K + X); here while foraging, with
        // f = deb_f X / (X + K) (energy_budget.h)
        const double assimilation = (foraging ? p.deb_p_Am * food_f * l2 : 0.0);
        *eaten_J = assimilation / p.deb_kap_X * tau;
        return assimilation;
    }
    // stomach: ingestion I = {p_Xm} f L^2 while foraging, processing D = {p_Am} L^2 / kappa_X,
    // capacity [E_sm] L^3; the stomach content changes at I - D until it is full (then
    // the animal eats only what is processed) or empty (then the gut processes what is eaten)
    const double ingestion = (foraging ? p.deb_p_Xm * food_f * l2 : 0.0);
    const double processing = p.deb_p_Am * l2 / p.deb_kap_X;
    const double capacity = p.deb_E_sm * l2 * s->length_cm;
    const double content = std::min(std::max(s->stomach_J, 0.0), capacity);
    const double net = ingestion - processing;
    double processed;
    if (net >= 0.0)
    {
        processed = processing * tau;
        const double to_full = net > 0.0 ? (capacity - content) / net : tau;
        if (to_full < tau)
        {
            *eaten_J = ingestion * to_full + processing * (tau - to_full);
            s->stomach_J = capacity;
        }
        else
        {
            *eaten_J = ingestion * tau;
            s->stomach_J = content + net * tau;
        }
    }
    else
    {
        *eaten_J = ingestion * tau;
        const double to_empty = content / -net;
        if (to_empty < tau)
        {
            processed = processing * to_empty + ingestion * (tau - to_empty);
            s->stomach_J = 0.0;
        }
        else
        {
            processed = processing * tau;
            s->stomach_J = content + net * tau;
        }
    }
    return p.deb_kap_X * processed / tau;
}

// The embryo of a pregnancy over tau physiological days of the mother: the equations of
// the embryo (stage 0), classical Runge-Kutta in steps of at most step_max_d.
void develop_young(const EnergyBudget *b, DebState *s, double tau)
{
    const int steps = std::max(1, static_cast<int>(std::ceil(tau / step_max_d - 1.0e-9)));
    const double h = tau / steps;
    for (int k = 0; k < steps; ++k)
    {
        double y[number_of_variables] = {
            s->young_reserve_J, s->young_length_cm, s->young_maturity_J, 0.0, 0.0, 0.0, 1.0, 0.0};
        double stage_y[number_of_variables];
        const Rates k1 = derivatives(b, y, 0.0, 0, 1.0, &b->standard);
        for (int i = 0; i < number_of_variables; ++i)
            stage_y[i] = y[i] + 0.5 * h * k1.d[i];
        const Rates k2 = derivatives(b, stage_y, 0.0, 0, 1.0, &b->standard);
        for (int i = 0; i < number_of_variables; ++i)
            stage_y[i] = y[i] + 0.5 * h * k2.d[i];
        const Rates k3 = derivatives(b, stage_y, 0.0, 0, 1.0, &b->standard);
        for (int i = 0; i < number_of_variables; ++i)
            stage_y[i] = y[i] + h * k3.d[i];
        const Rates k4 = derivatives(b, stage_y, 0.0, 0, 1.0, &b->standard);
        for (int i = 0; i < number_of_variables; ++i)
            y[i] += h / 6.0 * (k1.d[i] + 2.0 * k2.d[i] + 2.0 * k3.d[i] + k4.d[i]);
        s->young_reserve_J = std::max(y[reserve_v], 0.0);
        s->young_length_cm = std::max(y[length_v], 0.0);
        s->young_maturity_J = y[maturity_v];
    }
}

// The embryo from an egg of reserve E_0 integrated (Dormand-Prince) to birth; returns e
// at birth, or 0 when the egg never reaches birth.
double reserve_density_at_birth(const EnergyBudget *b, double egg_reserve_J)
{
    DebState egg;
    egg.reserve_J = egg_reserve_J;
    const Parameters &p = b->parameters;
    auto rhs = [&](double, const std::vector<double> *y, std::vector<double> *dydt)
    {
        const Rates r = derivatives(b, WithBatch(y).y, 0.0, 0, 1.0, &b->standard);
        dydt->assign(r.d, r.d + integrated_variables);
    };
    auto unborn = [&](const std::vector<double> *y) { return p.deb_E_Hb - (*y)[maturity_v]; };
    SolverOptions options;
    options.relative_tolerance.assign(integrated_variables, 1.0e-10);
    options.absolute_tolerance = {1.0e-10 * egg_reserve_J, 1.0e-12, 1.0e-10 * p.deb_E_Hb, 1.0, 1.0, 1.0, 1.0};
    options.initial_step = 1.0e-3;
    options.maximum_step = 5.0;
    options.minimum_step = 1.0e-12;
    OdeIntegrator embryo =
        make_ode_integrator(rhs, unborn, {egg_reserve_J, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0}, 0.0, options);
    if (advance_to(&embryo, 1.0e5) != IntegrationOutcome::event)
        return 0.0;
    const std::vector<double> &y = embryo.state;
    return y[reserve_v] / (b->reserve_density_max * y[length_v] * y[length_v] * y[length_v]);
}

DebState born_from_egg(const EnergyBudget *b)
{
    const Parameters &p = b->parameters;
    auto rhs = [&](double, const std::vector<double> *y, std::vector<double> *dydt)
    {
        const Rates r = derivatives(b, WithBatch(y).y, 0.0, 0, 1.0, &b->standard);
        dydt->assign(r.d, r.d + integrated_variables);
    };
    auto unborn = [&](const std::vector<double> *y) { return p.deb_E_Hb - (*y)[maturity_v]; };
    SolverOptions options;
    options.relative_tolerance.assign(integrated_variables, 1.0e-10);
    options.absolute_tolerance = {1.0e-10 * b->egg_reserve_J, 1.0e-12, 1.0e-10 * p.deb_E_Hb, 1.0, 1.0, 1.0, 1.0};
    options.initial_step = 1.0e-3;
    options.maximum_step = 5.0;
    options.minimum_step = 1.0e-12;
    OdeIntegrator embryo =
        make_ode_integrator(rhs, unborn, {b->egg_reserve_J, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0}, 0.0, options);
    if (advance_to(&embryo, 1.0e5) != IntegrationOutcome::event)
    {
        throw std::runtime_error("DEB: the egg never reaches birth (deb_E_0 too small)");
    }
    const std::vector<double> &y = embryo.state;
    DebState s;
    s.reserve_J = y[reserve_v];
    s.length_cm = y[length_v];
    s.maturity_J = p.deb_E_Hb;
    return s;
}

// From birth to puberty at constant food (foraging all the time, without stomach), at T_ref.
DebState grown_to_puberty(const EnergyBudget *b)
{
    const Parameters &p = b->parameters;
    const DebState birth = born_from_egg(b);
    const double assimilation_per_l2 = p.deb_p_Am * b->constant_food_f;
    const double reference_C = p.deb_T_ref - celsius_to_kelvin(0.0);
    auto rhs = [&](double, const std::vector<double> *y, std::vector<double> *dydt)
    {
        // at T_ref; romoli: no food in the climax
        const Allocation a = allocation(b, (*y)[maturity_v], reference_C);
        const double assimilation = a.climax ? 0.0 : assimilation_per_l2 * (*y)[length_v] * (*y)[length_v];
        const Rates r = derivatives(b, WithBatch(y).y, assimilation, 1, 1.0, &a);
        dydt->assign(r.d, r.d + integrated_variables);
    };
    auto immature = [&](const std::vector<double> *y) { return p.deb_E_Hp - (*y)[maturity_v]; };
    SolverOptions options;
    options.relative_tolerance.assign(integrated_variables, 1.0e-10);
    options.absolute_tolerance = {
        1.0e-10 * b->egg_reserve_J, 1.0e-12, 1.0e-10 * p.deb_E_Hp, 1.0, 1.0e-20, 1.0e-16, 1.0e-12};
    options.initial_step = 1.0e-3;
    options.maximum_step = 5.0;
    options.minimum_step = 1.0e-12;
    OdeIntegrator juvenile = make_ode_integrator(
        rhs, immature, {birth.reserve_J, birth.length_cm, birth.maturity_J, 0.0, 0.0, 0.0, 1.0}, 0.0, options);
    if (advance_to(&juvenile, 1.0e6) != IntegrationOutcome::event)
    {
        throw std::runtime_error("DEB: puberty is never reached at the food of deb_f and deb_X");
    }
    const std::vector<double> &y = juvenile.state;
    DebState s;
    s.reserve_J = y[reserve_v];
    s.length_cm = y[length_v];
    s.maturity_J = p.deb_E_Hp;
    s.ageing_acceleration = y[ageing_v];
    s.hazard_per_d = y[hazard_v];
    s.survival = y[survival_v];
    return s;
}

} // namespace

EnergyBudget make_energy_budget(const Parameters *given)
{
    EnergyBudget b;
    b.parameters = zoomed(given);
    b.mass_balance = make_mass_balance(&b.parameters);
    const Parameters &p = b.parameters; // zoomed (deb_zoom)
    check_positive(p.deb_p_Am, "deb_p_Am");
    check_positive(p.deb_v, "deb_v");
    check_positive(p.deb_p_M, "deb_p_M");
    check_positive(p.deb_E_G, "deb_E_G");
    check_positive(p.deb_E_Hb, "deb_E_Hb");
    check_positive(p.deb_del_M, "deb_del_M");
    check_fraction(p.deb_kap, "deb_kap");
    check_fraction(p.deb_kap_X, "deb_kap_X");
    if (!(p.deb_kap_R > 0.0 && p.deb_kap_R <= 1.0))
    {
        throw std::invalid_argument("deb_kap_R must be in (0, 1]");
    }
    if (!(p.deb_E_Hp > p.deb_E_Hb))
    {
        throw std::invalid_argument("deb_E_Hp must exceed deb_E_Hb");
    }
    // f above 1: food better than the reference f = 1 of the parameters (as the f of an
    // Add-my-Pet data set, e.g. f = 1.29 in Romoli et al. 2025)
    if (!(p.deb_f >= 0.0 && std::isfinite(p.deb_f)))
        throw std::invalid_argument("deb_f must be at least 0 and finite");
    if (!(p.deb_X >= 0.0))
        throw std::invalid_argument("deb_X (food density) must be at least 0 (inf = unlimited)");
    if (!(p.deb_K > 0.0))
        throw std::invalid_argument("deb_K (half-saturation coefficient) must be positive");
    b.constant_food_f = functional_response(&p, p.deb_X);
    if (p.deb_clutch_size < 1.0)
        throw std::invalid_argument("deb_clutch_size must be at least 1");
    if (p.deb_reproduction != "clutches" && p.deb_reproduction != "continuous")
    {
        throw std::invalid_argument("deb_reproduction must be clutches or continuous");
    }
    if (p.deb_c_T != "tempcorr" && p.deb_c_T != "tempcorr_old")
    {
        throw std::invalid_argument("deb_c_T must be tempcorr or tempcorr_old");
    }
    b.tempcorr_old = p.deb_c_T == "tempcorr_old";
    if (p.deb_ageing_death != "none" && p.deb_ageing_death != "median")
    {
        throw std::invalid_argument("deb_ageing_death must be none or median");
    }
    b.ageing_death = p.deb_ageing_death == "median" ? AgeingDeath::median : AgeingDeath::none;
    b.reproduction = make_reproduction_rules(&p);
    if (p.deb_model != "std" && p.deb_model != "romoli")
        throw std::invalid_argument("deb_model must be std or romoli");
    b.model = p.deb_model == "romoli" ? DebModel::romoli : DebModel::standard;
    if (b.model == DebModel::romoli)
    {
        if (!(p.deb_E_Hb < p.deb_E_Hc && p.deb_E_Hc < p.deb_E_Hj && p.deb_E_Hj < p.deb_E_Hp))
        {
            throw std::invalid_argument("deb = romoli needs deb_E_Hb < deb_E_Hc < deb_E_Hj < deb_E_Hp");
        }
        if (!(p.deb_kap_V > 0.0 && p.deb_kap_V <= 1.0))
            throw std::invalid_argument("deb_kap_V must be in (0, 1]");
        if (!std::isfinite(p.deb_b_N))
            throw std::invalid_argument("deb_b_N must be finite");
    }
    // compound parameters: [E_m] = {p_Am} / v, g = [E_G] / (kappa [E_m]),
    // L_m = kappa {p_Am} / [p_M], L_T = {p_T} / [p_M]
    b.reserve_density_max = p.deb_p_Am / p.deb_v;
    b.investment_ratio = p.deb_E_G / (p.deb_kap * b.reserve_density_max);
    b.length_max = p.deb_kap * p.deb_p_Am / p.deb_p_M;
    b.length_heating = p.deb_p_T / p.deb_p_M;
    b.standard = {p.deb_kap, b.investment_ratio, b.length_max, false};

    b.egg_reserve_J = p.deb_E_0;
    if (b.egg_reserve_J <= 0.0)
    {
        // E_0 such that the reserve density at birth is that of the mother, e_b = f (the
        // maternal effect of DEB theory, Kooijman 2010 section 2.6.2): Brent's method from a
        // bracket whose lower end, E_H^b / (1 - kappa), is too little to reach birth
        const double target = std::max(b.constant_food_f, 1.0e-3);
        auto excess = [&](double egg) { return reserve_density_at_birth(&b, egg) - target; };
        double lower = p.deb_E_Hb / (1.0 - p.deb_kap), upper = 2.0 * lower;
        double f_lower = excess(lower), f_upper = excess(upper);
        for (int i = 0; i < 60 && f_upper < 0.0; ++i)
        {
            lower = upper;
            f_lower = f_upper;
            upper *= 2.0;
            f_upper = excess(upper);
        }
        if (f_upper < 0.0)
            throw std::runtime_error("DEB: no egg reserve E_0 reaches birth with these parameters");
        b.egg_reserve_J = brent_root(excess, lower, f_lower, upper, f_upper, 1.0e-10 * upper);
    }
    return b;
}

double temperature_correction(const EnergyBudget *b, double temperature_C)
{
    const Parameters &p = b->parameters;
    const double t = celsius_to_kelvin(temperature_C);
    const double reference = p.deb_T_ref, low = p.deb_T_L, high = p.deb_T_H;
    // the decline terms exp(T_AL / T - T_AL / T_L) and exp(T_AH / T_H - T_AH / T)
    auto below = [&](double temperature)
    { return p.deb_T_AL > 0.0 ? std::exp(p.deb_T_AL / temperature - p.deb_T_AL / low) : 0.0; };
    auto above = [&](double temperature)
    { return p.deb_T_AH > 0.0 ? std::exp(p.deb_T_AH / high - p.deb_T_AH / temperature) : 0.0; };
    const double arrhenius = std::exp(p.deb_T_A / reference - p.deb_T_A / t);
    if (b->tempcorr_old)
    {
        // Eqs. 1.2 and 1.3 as printed, with s' = 1 / s of Eq. 1.3 (energy_budget.h):
        //   c_T = exp(T_A / T_ref - T_A / T) s'(T_ref) / s'(T),  s' = 1 + below + above
        return arrhenius * (1.0 + below(reference) + above(reference)) / (1.0 + below(t) + above(t));
    }
    // tempcorr: (1 + below(T_ref)) / (1 + below(T)) at or under T_ref, the same with `above`
    // over it
    return t <= reference ? arrhenius * (1.0 + below(reference)) / (1.0 + below(t))
                          : arrhenius * (1.0 + above(reference)) / (1.0 + above(t));
}

int life_stage_index(const EnergyBudget *b, const DebState *s)
{
    if (s->maturity_J < b->parameters.deb_E_Hb)
        return 0;
    return s->maturity_J < b->parameters.deb_E_Hp ? 1 : 2;
}

bool in_climax(const EnergyBudget *b, const DebState *s)
{
    const Parameters &p = b->parameters;
    return b->model == DebModel::romoli && s->maturity_J >= p.deb_E_Hc && s->maturity_J < p.deb_E_Hj;
}

DebStep advance(const EnergyBudget *b, DebState *s, double tau, bool foraging, double correction, double food_f,
                double temperature_C)
{
    const Parameters &p = b->parameters;
    DebStep total;
    if (!(tau > 0.0))
        return total;
    s->buffer_exhausted = false;
    const double reserve_start = s->reserve_J + s->reproduction_J + s->batch_J;
    const double structure_start = s->length_cm * s->length_cm * s->length_cm;
    const int steps = std::max(1, static_cast<int>(std::ceil(tau / step_max_d - 1.0e-9)));
    const double h = tau / steps;
    for (int k = 0; k < steps; ++k)
    {
        const int stage_now = life_stage_index(b, s);
        const Allocation a = allocation(b, s->maturity_J, temperature_C);
        double eaten = 0.0; // no food for the embryo, nor in the climax (romoli)
        const double assimilation =
            stage_now == 0 || a.climax ? 0.0 : assimilation_and_stomach(b, s, h, foraging, food_f, &eaten);
        double y[number_of_variables] = {s->reserve_J,           s->length_cm,    s->maturity_J, s->reproduction_J,
                                         s->ageing_acceleration, s->hazard_per_d, s->survival,   s->batch_J};
        // the batch fills in an adult in the breeding season, not pregnant (reproduction.h)
        const BatchFilling filling{has_batch(b) && s->in_season && stage_now == 2 && !s->pregnant, s->lambda, h};
        // a pregnancy goes on: the young develop over the step at the mother's temperature
        if (s->pregnant)
            develop_young(b, s, h);
        // classical Runge-Kutta step, p_A constant over the step
        double stage_y[number_of_variables];
        const Rates k1 = derivatives(b, y, assimilation, stage_now, correction, &a, &filling);
        for (int i = 0; i < number_of_variables; ++i)
            stage_y[i] = y[i] + 0.5 * h * k1.d[i];
        const Rates k2 = derivatives(b, stage_y, assimilation, stage_now, correction, &a, &filling);
        for (int i = 0; i < number_of_variables; ++i)
            stage_y[i] = y[i] + 0.5 * h * k2.d[i];
        const Rates k3 = derivatives(b, stage_y, assimilation, stage_now, correction, &a, &filling);
        for (int i = 0; i < number_of_variables; ++i)
            stage_y[i] = y[i] + h * k3.d[i];
        const Rates k4 = derivatives(b, stage_y, assimilation, stage_now, correction, &a, &filling);
        for (int i = 0; i < number_of_variables; ++i)
        {
            y[i] += h / 6.0 * (k1.d[i] + 2.0 * k2.d[i] + 2.0 * k3.d[i] + k4.d[i]);
        }
        double power[number_of_powers];
        for (int i = 0; i < number_of_powers; ++i)
        {
            power[i] = h / 6.0 * (k1.power[i] + 2.0 * k2.power[i] + 2.0 * k3.power[i] + k4.power[i]);
        }
        s->reserve_J = std::max(y[reserve_v], 0.0);
        s->length_cm = std::max(y[length_v], 0.0);
        s->maturity_J = y[maturity_v];
        s->reproduction_J = std::max(y[reproduction_v], 0.0);
        s->ageing_acceleration = std::max(y[ageing_v], 0.0);
        s->hazard_per_d = std::max(y[hazard_v], 0.0);
        s->survival = std::min(std::max(y[survival_v], 0.0), 1.0);
        s->batch_J = std::max(y[batch_v], 0.0);
        if (k1.buffer_exhausted)
            s->buffer_exhausted = true;
        // lambda over the real time of the step, tau / c; a pregnancy begins when a litter is ready
        change_lambda(&b->reproduction, s, h / std::max(correction, 1.0e-12));
        start_pregnancy_if_ready(&b->reproduction, s, b->egg_reserve_J, life_stage_index(b, s) == 2);
        // puberty within the step: the maturation beyond E_H^p goes to the buffer (kappa_R)
        if (stage_now == 1 && s->maturity_J > p.deb_E_Hp)
        {
            s->reproduction_J += p.deb_kap_R * (s->maturity_J - p.deb_E_Hp);
            s->maturity_J = p.deb_E_Hp;
        }
        total.assimilation_J += assimilation * h;
        total.food_eaten_J += eaten;
        total.mobilisation_J += power[mobilisation_p];
        total.somatic_maintenance_J += power[somatic_p];
        total.maturity_maintenance_J += power[maturity_maintenance_p];
        total.growth_J += power[growth_p];
        total.allocation_J += power[allocation_p];
    }
    if (life_stage_index(b, s) >= 1 && s->length_cm > 0.0 &&
        s->reserve_J < 0.1 * b->reserve_density_max * s->length_cm * s->length_cm * s->length_cm)
    {
        s->starved = true; // e < 0.1
    }
    total.reserve_change_J = s->reserve_J + s->reproduction_J + s->batch_J - reserve_start;
    total.structure_change_cm3 = s->length_cm * s->length_cm * s->length_cm - structure_start;
    total.mass =
        mass_fluxes(&b->mass_balance, total.assimilation_J, total.reserve_change_J, total.structure_change_cm3);
    return total;
}

DebStep rates_at(const EnergyBudget *b, const DebState *s, bool foraging, double food_f, double temperature_C)
{
    const Parameters &p = b->parameters;
    const int stage_now = life_stage_index(b, s);
    const Allocation a = allocation(b, s->maturity_J, temperature_C);
    const double l2 = s->length_cm * s->length_cm;
    double assimilation = 0.0, eaten = 0.0;
    if (stage_now >= 1 && !a.climax)
    {
        if (!p.deb_gut)
        {
            assimilation = (foraging ? p.deb_p_Am * food_f * l2 : 0.0);
            eaten = assimilation / p.deb_kap_X;
        }
        else
        {
            const double ingestion = (foraging ? p.deb_p_Xm * food_f * l2 : 0.0);
            const double processing = p.deb_p_Am * l2 / p.deb_kap_X;
            const double capacity = p.deb_E_sm * l2 * s->length_cm;
            const bool has_food = s->stomach_J > 0.0 || ingestion >= processing;
            assimilation = p.deb_kap_X * (has_food ? processing : ingestion);
            eaten = s->stomach_J >= capacity ? std::min(ingestion, processing) : ingestion;
        }
    }
    // (the batch's filling moves energy between the buffers: none of it changes the rates)
    const double y[number_of_variables] = {s->reserve_J,           s->length_cm,    s->maturity_J, s->reproduction_J,
                                           s->ageing_acceleration, s->hazard_per_d, s->survival,   s->batch_J};
    const Rates r = derivatives(b, y, assimilation, stage_now, 1.0, &a);
    DebStep step;
    step.assimilation_J = assimilation;
    step.food_eaten_J = eaten;
    step.mobilisation_J = r.power[mobilisation_p];
    step.somatic_maintenance_J = r.power[somatic_p];
    step.maturity_maintenance_J = r.power[maturity_maintenance_p];
    step.growth_J = r.power[growth_p];
    step.allocation_J = r.power[allocation_p];
    step.reserve_change_J = r.d[reserve_v] + r.d[reproduction_v] + r.d[batch_v];
    step.structure_change_cm3 = 3.0 * l2 * r.d[length_v];
    step.mass = mass_fluxes(&b->mass_balance, step.assimilation_J, step.reserve_change_J, step.structure_change_cm3);
    return step;
}

bool spawn(const EnergyBudget *b, DebState *s)
{
    return spawn(&b->reproduction, s, b->egg_reserve_J, life_stage_index(b, s) == 2);
}

DebMasses masses(const EnergyBudget *b, const DebState *s)
{
    const Parameters &p = b->parameters;
    const MassBalance &m = b->mass_balance;
    DebMasses w;
    // structure at the density of the body (g/cm3), reserve at that of water (Add-my-Pet)
    w.structure_g = p.body_density_kg_m3 / 1000.0 * s->length_cm * s->length_cm * s->length_cm;
    // reserve and buffer: E / mu_E w_E / d_E; stomach: E_s / mu_X w_X / d_X
    w.reserve_g = s->reserve_J / p.deb_mu_E * m.molar_mass_reserve / p.deb_d_E;
    w.reproduction_g = (s->reproduction_J + s->batch_J) / p.deb_mu_E * m.molar_mass_reserve / p.deb_d_E;
    w.stomach_g = s->stomach_J / p.deb_mu_X * m.molar_mass_food / p.deb_d_X;
    w.total_g = w.structure_g + w.reserve_g + w.reproduction_g + w.stomach_g;
    return w;
}

DebState initial_state(const EnergyBudget *b)
{
    const Parameters &p = b->parameters;
    DebState s;
    s.lambda = b->reproduction.lambda;
    if (p.deb_start == "egg")
    {
        s.reserve_J = b->egg_reserve_J;
        return s;
    }
    if (p.deb_start == "birth")
    {
        s = born_from_egg(b);
    }
    else if (p.deb_start == "puberty")
    {
        s = grown_to_puberty(b);
    }
    else if (p.deb_start == "given")
    {
        check_positive(p.deb_structure_initial_cm3, "deb_structure_initial_cm3");
        s.length_cm = std::cbrt(p.deb_structure_initial_cm3);
        s.reserve_J = p.deb_reserve_scaled_initial * b->reserve_density_max * p.deb_structure_initial_cm3;
        s.maturity_J = p.deb_maturity_initial_J;
        s.reproduction_J = p.deb_reproduction_initial_J;
    }
    else
    {
        throw std::invalid_argument("deb_start must be egg, birth, puberty or given");
    }
    s.stomach_J = p.deb_stomach_initial_J;
    s.lambda = b->reproduction.lambda;
    return s;
}

} // namespace ectophys
