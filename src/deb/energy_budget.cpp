#include "energy_budget.h"
#include "../base/types.h"
#include "../base/errors.h"

#include <math.h>

#include "../base/arena.h"
#include "../numerics/ode_solver.h"
#include "../numerics/root_finding.h"
#include "../physics/constants.h"

enum Variable : u32
{
    Variable_reserve,
    Variable_length,
    Variable_maturity,
    Variable_reproduction,
    Variable_ageing,
    Variable_hazard,
    Variable_survival,
    Variable_batch,
    Variable_count
};
enum Power : u32
{
    Power_mobilisation,
    Power_somatic,
    Power_maturity_maintenance,
    Power_growth,
    Power_allocation,
    Power_count
};

// the start states are integrated without the batch buffer (empty there)
const u32 integrated_variables = Variable_batch;
struct WithBatch
{
    f64 y[Variable_count];
};
static WithBatch with_batch(const f64 *integrated)
{
    WithBatch w = {};
    memcpy(w.y, integrated, integrated_variables * sizeof(f64));
    return w;
}

// physiological days; the fastest rate, v / L, is of the order of days even for a hatchling
const f64 step_max_d = 1.0 / 24.0;

static void check_positive(f64 value, const char *name)
{
    if (!(value > 0.0))
    {
        fail("%s must be positive", name);
        return;
    }
}

static void check_fraction(f64 value, const char *name)
{
    if (!(value > 0.0 && value < 1.0))
    {
        fail("%s must be between 0 and 1", name);
        return;
    }
}

// DEB covariation rules (Kooijman 2010, section 8.2), zoom factor z: {p_Am}, {p_Xm} times z;
// maturity levels times z^3; a given E_0 times z^4; intensive parameters unchanged
static Parameters zoomed(const Parameters *given)
{
    if (given->deb_zoom == 1.0)
        return *given;
    if (!(given->deb_zoom > 0.0) || !isfinite(given->deb_zoom))
    {
        fail("deb_zoom must be positive");
        return {};
    }
    Parameters p = *given;
    const f64 z = given->deb_zoom, z3 = z * z * z;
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
    f64 d[Variable_count];
    f64 power[Power_count];
    bool buffer_exhausted; // the batch drew the buffer's gain alone
};

static Allocation allocation(const EnergyBudget *b, f64 maturity_J, f64 temperature_C)
{
    const Parameters *p = &b->parameters;
    if (b->model == DebModel_std || maturity_J < p->deb_E_Hb || maturity_J >= p->deb_E_Hj)
        return b->standard;
    // romoli, from birth (Gosner 25) to the end of the climax (46)
    Allocation a = b->standard;
    a.climax = maturity_J >= p->deb_E_Hc;
    if (p->deb_b_N != 0.0)
    {
        // Romoli et al. 2025, Eq. 6: kappa(T) = 1 / (1 + (1 - kappa) / kappa exp(-b_N (T_ref - T) / T_ref))
        const f64 t = celsius_to_kelvin(temperature_C);
        a.kappa = 1.0 / (1.0 + (1.0 - p->deb_kap) / p->deb_kap * exp(-p->deb_b_N * (p->deb_T_ref - t) / p->deb_T_ref));
        a.investment_ratio = p->deb_E_G / (a.kappa * b->reserve_density_max);
        a.length_max = a.kappa * p->deb_p_Am / p->deb_p_M;
    }
    return a;
}

static Rates derivatives(const EnergyBudget *b, const f64 *y, f64 assimilation_J_d, s32 stage, f64 correction,
                         const Allocation *a, const BatchFilling *filling)
{
    const BatchFilling no_filling = no_batch_filling;
    if (!filling)
        filling = &no_filling;
    const Parameters *p = &b->parameters;
    const f64 em = b->reserve_density_max, g = a->investment_ratio, lm = a->length_max, lt = b->length_heating;
    const f64 v = p->deb_v, kappa = a->kappa;
    const f64 reserve = maximum(y[Variable_reserve], 0.0), length = maximum(y[Variable_length], 0.0);
    const f64 l2 = length * length, l3 = l2 * length;
    Rates r = {};
    // Eq. 2.12 times L^3 (energy_budget.h): p_C = L^2 E [E_m] v (g + (L + L_T) / L_m) / (E + g [E_m] L^3)
    const f64 denominator = reserve + g * em * l3;
    const f64 mobilisation_per_l2 = denominator > 0.0 ? reserve * em * v * (g + (length + lt) / lm) / denominator : 0.0;
    const f64 mobilisation = mobilisation_per_l2 * l2;
    // Eqs. 2.17, 2.19: p_S = [p_M] L^3 + {p_T} L^2;  p_J = k_J min(E_H, E_H^p)
    const f64 somatic = p->deb_p_M * l3 + p->deb_p_T * l2;
    const bool adult = stage == 2;
    const f64 maturity_maintenance = p->deb_k_J * (adult ? p->deb_E_Hp : maximum(y[Variable_maturity], 0.0));
    const f64 growth = kappa * mobilisation - somatic;
    const f64 allocation = (1.0 - kappa) * mobilisation - maturity_maintenance;
    r.d[Variable_reserve] = assimilation_J_d - mobilisation;
    f64 from_buffer = 0.0, burnt = 0.0; // paid from E_R or by burning structure
    if (a->climax)
    {
        // romoli climax (Romoli et al. Eqs. 1-4), p_G = kappa p_C - p_S:
        //   p_L = (E p_G / [E_G] + V p_C) / (E + [E_G] kappa_V V)
        //   dE/dt = -p_C + kappa_V [E_G] p_L,  dV/dt = p_G / [E_G] - p_L
        const f64 recycled =
            (reserve * growth / p->deb_E_G + l3 * mobilisation) / (reserve + p->deb_E_G * p->deb_kap_V * l3);
        r.d[Variable_reserve] += p->deb_kap_V * p->deb_E_G * recycled;
        r.d[Variable_length] = length > 0.0 ? (growth / p->deb_E_G - recycled) / (3.0 * l2) : 0.0;
        if (growth > 0.0)
            r.power[Power_growth] = growth;
    }
    else if (growth >= 0.0)
    {
        // Eq. 2.21 as the kappa rule: dL/dt = (kappa p_C - p_S) / (3 [E_G] L^2)
        r.d[Variable_length] = (kappa * mobilisation_per_l2 - p->deb_p_M * length - p->deb_p_T) / (3.0 * p->deb_E_G);
        r.power[Power_growth] = growth;
    }
    else if (adult && (y[Variable_reproduction] > 0.0 || y[Variable_batch] > 0.0))
    {
        from_buffer = -growth;
    }
    else
    {
        burnt = -growth;
    }
    if (adult)
    {
        // deficits paid from the reproduction buffer, then from the batch buffer
        const bool buffer = y[Variable_reproduction] > 0.0, batch = y[Variable_batch] > 0.0;
        f64 *paying = &(buffer || !batch ? r.d[Variable_reproduction] : r.d[Variable_batch]);
        if (allocation < 0.0 && !buffer && !batch)
        {
            burnt -= allocation;
        }
        else if (allocation < 0.0)
        {
            *paying += allocation;
        }
        else
        {
            // dE_R/dt = kappa_R p_R; (1 - kappa_R) p_R is dissipated
            r.d[Variable_reproduction] = p->deb_kap_R * allocation;
        }
        *paying -= from_buffer;
        if (filling->on)
        {
            const BatchInputs inputs = {kappa,
                                        em,
                                        v,
                                        g,
                                        p->deb_p_M / p->deb_E_G,
                                        p->deb_k_J * p->deb_E_Hp,
                                        length,
                                        y[Variable_reproduction],
                                        allocation,
                                        filling->lambda,
                                        filling->step_d};
            const BatchDraw draw = batch_draw(&b->reproduction, &inputs);
            r.d[Variable_reproduction] -= draw.rate_J_d;
            r.d[Variable_batch] += draw.rate_J_d;
            r.buffer_exhausted = draw.buffer_exhausted;
        }
    }
    else
    {
        r.d[Variable_maturity] = allocation; // negative: rejuvenation
    }
    if (burnt > 0.0 && length > 0.0)
    {
        // an adult can grow and burn structure in the same step
        r.d[Variable_length] += -burnt / (b->mass_balance.structure_energy_J_cm3 * 3.0 * l2);
    }
    // Eq. 6.2 in physiological time (energy_budget.h), r = 3 (dL/dt) / L
    if (stage >= 1 && length > 0.0)
    {
        const f64 c = maximum(correction, 1.0e-12);
        const f64 specific_growth = 3.0 * r.d[Variable_length] / length;
        const f64 e = reserve / (em * l3);
        const f64 q = y[Variable_ageing], h = y[Variable_hazard];
        const f64 lm_ageing = b->length_max;
        r.d[Variable_ageing] = (q * (l3 / (lm_ageing * lm_ageing * lm_ageing)) * p->deb_s_G + p->deb_h_a * c * c) * e *
                                   (v / length - specific_growth) -
                               specific_growth * q;
        r.d[Variable_hazard] = q / c - specific_growth * h;
        r.d[Variable_survival] = -h * y[Variable_survival] / c;
    }
    r.power[Power_mobilisation] = mobilisation;
    r.power[Power_somatic] = somatic;
    r.power[Power_maturity_maintenance] = maturity_maintenance;
    r.power[Power_allocation] = allocation;
    return r;
}

// Mean p_A (J/d) over tau physiological days; updates the stomach.
static f64 assimilation_and_stomach(const EnergyBudget *b, DebState *s, f64 tau, bool foraging, f64 food_f,
                                    f64 *eaten_J)
{
    const Parameters *p = &b->parameters;
    const f64 l2 = s->length_cm * s->length_cm;
    if (!p->deb_gut)
    {
        // Eq. 2.3: p_A = {p_Am} f L^2
        const f64 assimilation = (foraging ? p->deb_p_Am * food_f * l2 : 0.0);
        *eaten_J = assimilation / p->deb_kap_X * tau;
        return assimilation;
    }
    // ingestion I, processing D, capacity [E_sm] L^3: the content changes at I - D until full
    // (eats only what is processed) or empty (processes what is eaten)
    const f64 ingestion = (foraging ? p->deb_p_Xm * food_f * l2 : 0.0);
    const f64 processing = p->deb_p_Am * l2 / p->deb_kap_X;
    const f64 capacity = p->deb_E_sm * l2 * s->length_cm;
    const f64 content = minimum(maximum(s->stomach_J, 0.0), capacity);
    const f64 net = ingestion - processing;
    f64 processed;
    if (net >= 0.0)
    {
        processed = processing * tau;
        const f64 to_full = net > 0.0 ? (capacity - content) / net : tau;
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
        const f64 to_empty = content / -net;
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
    return p->deb_kap_X * processed / tau;
}

// The embryo of a pregnancy over tau physiological days of the mother (classical Runge-Kutta).
static void develop_young(const EnergyBudget *b, DebState *s, f64 tau)
{
    const s32 steps = maximum(1, (s32)(ceil(tau / step_max_d - 1.0e-9)));
    const f64 h = tau / steps;
    for (s32 k = 0; k < steps; ++k)
    {
        f64 y[Variable_count] = {s->young_reserve_J, s->young_length_cm, s->young_maturity_J, 0.0, 0.0, 0.0, 1.0, 0.0};
        f64 stage_y[Variable_count];
        const Rates k1 = derivatives(b, y, 0.0, 0, 1.0, &b->standard, 0);
        for (u32 i = 0; i < Variable_count; ++i)
            stage_y[i] = y[i] + 0.5 * h * k1.d[i];
        const Rates k2 = derivatives(b, stage_y, 0.0, 0, 1.0, &b->standard, 0);
        for (u32 i = 0; i < Variable_count; ++i)
            stage_y[i] = y[i] + 0.5 * h * k2.d[i];
        const Rates k3 = derivatives(b, stage_y, 0.0, 0, 1.0, &b->standard, 0);
        for (u32 i = 0; i < Variable_count; ++i)
            stage_y[i] = y[i] + h * k3.d[i];
        const Rates k4 = derivatives(b, stage_y, 0.0, 0, 1.0, &b->standard, 0);
        for (u32 i = 0; i < Variable_count; ++i)
            y[i] += h / 6.0 * (k1.d[i] + 2.0 * k2.d[i] + 2.0 * k3.d[i] + k4.d[i]);
        s->young_reserve_J = maximum(y[Variable_reserve], 0.0);
        s->young_length_cm = maximum(y[Variable_length], 0.0);
        s->young_maturity_J = y[Variable_maturity];
    }
}

// the embryo, at T_ref without food (data: the EnergyBudget)
static void embryo_rates(void *data, f64, const f64 *y, f64 *dydt)
{
    const EnergyBudget *b = (const EnergyBudget *)data;
    const Rates r = derivatives(b, with_batch(y).y, 0.0, 0, 1.0, &b->standard, 0);
    memcpy(dydt, r.d, integrated_variables * sizeof(f64));
}
static f64 unborn(void *data, const f64 *y)
{
    const EnergyBudget *b = (const EnergyBudget *)data;
    return b->parameters.deb_E_Hb - y[Variable_maturity];
}

// Integrates an egg of reserve E_0 to birth (Dormand-Prince); returns e at birth, 0 if never born.
static f64 reserve_density_at_birth_in(const EnergyBudget *b, f64 egg_reserve_J, Arena *arena)
{
    const Parameters *p = &b->parameters;
    SolverOptions options = default_solver_options();
    for (u32 i = 0; i < integrated_variables; ++i)
        options.relative_tolerance[i] = 1.0e-10;
    {
        const f64 tolerance[integrated_variables] = {
            1.0e-10 * egg_reserve_J, 1.0e-12, 1.0e-10 * p->deb_E_Hb, 1.0, 1.0, 1.0, 1.0};
        memcpy(options.absolute_tolerance, tolerance, sizeof(tolerance));
    }
    options.initial_step = 1.0e-3;
    options.maximum_step = 5.0;
    options.minimum_step = 1.0e-12;
    const f64 egg[integrated_variables] = {egg_reserve_J, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0};
    OdeIntegrator embryo =
        make_ode_integrator(embryo_rates, unborn, (void *)b, egg, integrated_variables, 0.0, &options, arena);
    if (advance_to(&embryo, 1.0e5) != IntegrationOutcome_event)
        return 0.0;
    if (failed())
        return {};
    const f64 *y = embryo.state;
    return y[Variable_reserve] /
           (b->reserve_density_max * y[Variable_length] * y[Variable_length] * y[Variable_length]);
}
static f64 reserve_density_at_birth(const EnergyBudget *b, f64 egg_reserve_J)
{
    Arena arena = {};
    const f64 e = reserve_density_at_birth_in(b, egg_reserve_J, &arena);
    free_arena(&arena);
    return e;
}

static DebState born_from_egg_in(const EnergyBudget *b, Arena *arena)
{
    const Parameters *p = &b->parameters;
    SolverOptions options = default_solver_options();
    for (u32 i = 0; i < integrated_variables; ++i)
        options.relative_tolerance[i] = 1.0e-10;
    {
        const f64 tolerance[integrated_variables] = {
            1.0e-10 * b->egg_reserve_J, 1.0e-12, 1.0e-10 * p->deb_E_Hb, 1.0, 1.0, 1.0, 1.0};
        memcpy(options.absolute_tolerance, tolerance, sizeof(tolerance));
    }
    options.initial_step = 1.0e-3;
    options.maximum_step = 5.0;
    options.minimum_step = 1.0e-12;
    const f64 egg[integrated_variables] = {b->egg_reserve_J, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0};
    OdeIntegrator embryo =
        make_ode_integrator(embryo_rates, unborn, (void *)b, egg, integrated_variables, 0.0, &options, arena);
    if (advance_to(&embryo, 1.0e5) != IntegrationOutcome_event)
    {
        fail("DEB: the egg never reaches birth (deb_E_0 too small)");
        return {};
    }
    if (failed())
        return {};
    const f64 *y = embryo.state;
    DebState s = default_deb_state();
    s.reserve_J = y[Variable_reserve];
    s.length_cm = y[Variable_length];
    s.maturity_J = p->deb_E_Hb;
    return s;
}
static DebState born_from_egg(const EnergyBudget *b)
{
    Arena arena = {};
    const DebState s = born_from_egg_in(b, &arena);
    free_arena(&arena);
    return s;
}

struct Juvenile
{
    const EnergyBudget *b;
    f64 assimilation_per_l2, reference_C;
};
static void juvenile_rates(void *data, f64, const f64 *y, f64 *dydt)
{
    const Juvenile *j = (const Juvenile *)data;
    // romoli: no food in the climax
    const Allocation a = allocation(j->b, y[Variable_maturity], j->reference_C);
    const f64 assimilation = a.climax ? 0.0 : j->assimilation_per_l2 * y[Variable_length] * y[Variable_length];
    const Rates r = derivatives(j->b, with_batch(y).y, assimilation, 1, 1.0, &a, 0);
    memcpy(dydt, r.d, integrated_variables * sizeof(f64));
}
static f64 immature(void *data, const f64 *y)
{
    const Juvenile *j = (const Juvenile *)data;
    return j->b->parameters.deb_E_Hp - y[Variable_maturity];
}

// Birth to puberty at constant food, foraging all the time, at T_ref.
static DebState grown_to_puberty_in(const EnergyBudget *b, Arena *arena)
{
    const Parameters *p = &b->parameters;
    const DebState birth = born_from_egg(b);
    if (failed())
        return {};
    const f64 assimilation_per_l2 = p->deb_p_Am * b->constant_food_f;
    const f64 reference_C = p->deb_T_ref - celsius_to_kelvin(0.0);
    Juvenile juvenile_data = {b, assimilation_per_l2, reference_C};
    SolverOptions options = default_solver_options();
    for (u32 i = 0; i < integrated_variables; ++i)
        options.relative_tolerance[i] = 1.0e-10;
    {
        const f64 tolerance[integrated_variables] = {
            1.0e-10 * b->egg_reserve_J, 1.0e-12, 1.0e-10 * p->deb_E_Hp, 1.0, 1.0e-20, 1.0e-16, 1.0e-12};
        memcpy(options.absolute_tolerance, tolerance, sizeof(tolerance));
    }
    options.initial_step = 1.0e-3;
    options.maximum_step = 5.0;
    options.minimum_step = 1.0e-12;
    const f64 born[integrated_variables] = {birth.reserve_J, birth.length_cm, birth.maturity_J, 0.0, 0.0, 0.0, 1.0};
    OdeIntegrator juvenile =
        make_ode_integrator(juvenile_rates, immature, &juvenile_data, born, integrated_variables, 0.0, &options, arena);
    if (advance_to(&juvenile, 1.0e6) != IntegrationOutcome_event)
    {
        fail("DEB: puberty is never reached at the food of deb_f and deb_X");
        return {};
    }
    if (failed())
        return {};
    const f64 *y = juvenile.state;
    DebState s = default_deb_state();
    s.reserve_J = y[Variable_reserve];
    s.length_cm = y[Variable_length];
    s.maturity_J = p->deb_E_Hp;
    s.ageing_acceleration = y[Variable_ageing];
    s.hazard_per_d = y[Variable_hazard];
    s.survival = y[Variable_survival];
    return s;
}
static DebState grown_to_puberty(const EnergyBudget *b)
{
    Arena arena = {};
    const DebState s = grown_to_puberty_in(b, &arena);
    free_arena(&arena);
    return s;
}

// e at birth from an egg of reserve E_0, minus the target
struct EggExcess
{
    const EnergyBudget *b;
    f64 target;
};

static f64 egg_excess(void *data, f64 egg_reserve_J)
{
    const EggExcess *e = (const EggExcess *)data;
    return reserve_density_at_birth(e->b, egg_reserve_J) - e->target;
}

static EnergyBudget make_energy_budget(const Parameters *given)
{
    EnergyBudget b = {};
    b.parameters = zoomed(given);
    b.mass_balance = make_mass_balance(&b.parameters);
    const Parameters *p = &b.parameters;
    check_positive(p->deb_p_Am, "deb_p_Am");
    check_positive(p->deb_v, "deb_v");
    check_positive(p->deb_p_M, "deb_p_M");
    check_positive(p->deb_E_G, "deb_E_G");
    check_positive(p->deb_E_Hb, "deb_E_Hb");
    check_positive(p->deb_del_M, "deb_del_M");
    check_fraction(p->deb_kap, "deb_kap");
    check_fraction(p->deb_kap_X, "deb_kap_X");
    if (!(p->deb_kap_R > 0.0 && p->deb_kap_R <= 1.0))
    {
        fail("deb_kap_R must be in (0, 1]");
        return {};
    }
    if (!(p->deb_E_Hp > p->deb_E_Hb))
    {
        fail("deb_E_Hp must exceed deb_E_Hb");
        return {};
    }
    // f > 1 is allowed (e.g. f = 1.29 in Romoli et al. 2025)
    if (!(p->deb_f >= 0.0 && isfinite(p->deb_f)))
    {
        fail("deb_f must be at least 0 and finite");
        return {};
    }
    if (!(p->deb_X >= 0.0))
    {
        fail("deb_X (food density) must be at least 0 (inf = unlimited)");
        return {};
    }
    if (!(p->deb_K > 0.0))
    {
        fail("deb_K (half-saturation coefficient) must be positive");
        return {};
    }
    b.constant_food_f = functional_response(p, p->deb_X);
    if (p->deb_clutch_size < 1.0)
    {
        fail("deb_clutch_size must be at least 1");
        return {};
    }
    choose("deb_reproduction", p->deb_reproduction, deb_release_names, DebRelease_count, "");
    if (failed())
        return {};
    b.tempcorr_old = choose("deb_c_T", p->deb_c_T, temperature_correction_names, TemperatureCorrection_count, "") ==
                     TemperatureCorrection_tempcorr_old;
    if (failed())
        return {};
    b.ageing_death =
        (AgeingDeath)choose("deb_ageing_death", p->deb_ageing_death, ageing_death_names, AgeingDeath_count, "");
    if (failed())
        return {};
    b.reproduction = make_reproduction_rules(p);
    b.model = (DebModel)choose("deb_model", p->deb_model, deb_model_names, DebModel_count, "");
    if (failed())
        return {};
    if (b.model == DebModel_romoli)
    {
        if (!(p->deb_E_Hb < p->deb_E_Hc && p->deb_E_Hc < p->deb_E_Hj && p->deb_E_Hj < p->deb_E_Hp))
        {
            fail("deb = romoli needs deb_E_Hb < deb_E_Hc < deb_E_Hj < deb_E_Hp");
            return {};
        }
        if (!(p->deb_kap_V > 0.0 && p->deb_kap_V <= 1.0))
        {
            fail("deb_kap_V must be in (0, 1]");
            return {};
        }
        if (!isfinite(p->deb_b_N))
        {
            fail("deb_b_N must be finite");
            return {};
        }
    }
    b.reserve_density_max = p->deb_p_Am / p->deb_v;
    b.investment_ratio = p->deb_E_G / (p->deb_kap * b.reserve_density_max);
    b.length_max = p->deb_kap * p->deb_p_Am / p->deb_p_M;
    b.length_heating = p->deb_p_T / p->deb_p_M;
    b.standard = {p->deb_kap, b.investment_ratio, b.length_max, false};

    // the egg search integrates the embryo: parameters must be valid first
    if (failed())
        return {};
    b.egg_reserve_J = p->deb_E_0;
    if (b.egg_reserve_J <= 0.0)
    {
        // E_0 giving e_b = f (maternal effect, Kooijman 2010 section 2.6.2), by Brent from a bracket
        // whose lower end, E_H^b / (1 - kappa), cannot reach birth
        const f64 target = maximum(b.constant_food_f, 1.0e-3);
        EggExcess excess = {&b, target};
        f64 lower = p->deb_E_Hb / (1.0 - p->deb_kap), upper = 2.0 * lower;
        f64 f_lower = egg_excess(&excess, lower), f_upper = egg_excess(&excess, upper);
        for (s32 i = 0; i < 60 && f_upper < 0.0; ++i)
        {
            lower = upper;
            f_lower = f_upper;
            upper *= 2.0;
            f_upper = egg_excess(&excess, upper);
        }
        if (!(f_upper >= 0.0) || isnan(f_lower)) // no bracket, or a NaN (never a bracket)
        {
            fail("DEB: no egg reserve E_0 reaches birth with these parameters");
            return {};
        }
        b.egg_reserve_J = brent_root(egg_excess, &excess, lower, f_lower, upper, f_upper, 1.0e-10 * upper);
    }
    else if (!(reserve_density_at_birth(&b, b.egg_reserve_J) > 0.0))
    {
        fail("DEB: an egg of deb_E_0 = %g J never reaches birth", p->deb_E_0);
        return {};
    }
    return b;
}

// T_L and T_H terms of c_T, exp(T_AL / T - T_AL / T_L) and exp(T_AH / T_H - T_AH / T); 0 without them
static f64 decline_below(const Parameters *p, f64 temperature)
{
    return p->deb_T_AL > 0.0 ? exp(p->deb_T_AL / temperature - p->deb_T_AL / p->deb_T_L) : 0.0;
}
static f64 decline_above(const Parameters *p, f64 temperature)
{
    return p->deb_T_AH > 0.0 ? exp(p->deb_T_AH / p->deb_T_H - p->deb_T_AH / temperature) : 0.0;
}

static f64 temperature_correction(const EnergyBudget *b, f64 temperature_C)
{
    const Parameters *p = &b->parameters;
    const f64 t = celsius_to_kelvin(temperature_C);
    const f64 reference = p->deb_T_ref;
    const f64 arrhenius = exp(p->deb_T_A / reference - p->deb_T_A / t);
    if (b->tempcorr_old)
    {
        // Eqs. 1.2-1.3: c_T = exp(T_A / T_ref - T_A / T) s'(T_ref) / s'(T),  s' = 1 + below + above
        return arrhenius * (1.0 + decline_below(p, reference) + decline_above(p, reference)) /
               (1.0 + decline_below(p, t) + decline_above(p, t));
    }
    // tempcorr: only the below term at or under T_ref, only the above term over it
    return t <= reference ? arrhenius * (1.0 + decline_below(p, reference)) / (1.0 + decline_below(p, t))
                          : arrhenius * (1.0 + decline_above(p, reference)) / (1.0 + decline_above(p, t));
}

// the maturity that sets the stage and phase: E_H may fall (maturity maintenance above the
// allocation), but birth, metamorphosis and puberty are not undone
static f64 stage_maturity(const DebState *s)
{
    return maximum(s->maturity_J, s->maturity_reached_J);
}

static s32 life_stage_index(const EnergyBudget *b, const DebState *s)
{
    const f64 maturity = stage_maturity(s);
    if (maturity < b->parameters.deb_E_Hb)
        return 0;
    return maturity < b->parameters.deb_E_Hp ? 1 : 2;
}

static DebStep advance(const EnergyBudget *b, DebState *s, f64 tau, bool foraging, f64 correction, f64 food_f,
                       f64 temperature_C)
{
    const Parameters *p = &b->parameters;
    DebStep total = {};
    if (!(tau > 0.0))
        return total;
    s->buffer_exhausted = false;
    // the litter is still the mother's
    const f64 reserve_start = s->reserve_J + s->reproduction_J + s->batch_J + s->litter_J;
    const f64 structure_start = s->length_cm * s->length_cm * s->length_cm;
    const s32 steps = maximum(1, (s32)(ceil(tau / step_max_d - 1.0e-9)));
    const f64 h = tau / steps;
    for (s32 k = 0; k < steps; ++k)
    {
        s->maturity_reached_J = maximum(s->maturity_reached_J, s->maturity_J);
        const s32 stage_now = life_stage_index(b, s);
        const Allocation a = allocation(b, stage_maturity(s), temperature_C);
        f64 eaten = 0.0;
        const f64 assimilation =
            stage_now == 0 || a.climax ? 0.0 : assimilation_and_stomach(b, s, h, foraging, food_f, &eaten);
        f64 y[Variable_count] = {s->reserve_J,           s->length_cm,    s->maturity_J, s->reproduction_J,
                                 s->ageing_acceleration, s->hazard_per_d, s->survival,   s->batch_J};
        const BatchFilling filling = {has_batch(b) && s->in_season && stage_now == 2 && !s->pregnant, s->lambda, h};
        if (s->pregnant)
            develop_young(b, s, h);
        // classical Runge-Kutta, p_A constant over the step
        f64 stage_y[Variable_count];
        const Rates k1 = derivatives(b, y, assimilation, stage_now, correction, &a, &filling);
        for (u32 i = 0; i < Variable_count; ++i)
            stage_y[i] = y[i] + 0.5 * h * k1.d[i];
        const Rates k2 = derivatives(b, stage_y, assimilation, stage_now, correction, &a, &filling);
        for (u32 i = 0; i < Variable_count; ++i)
            stage_y[i] = y[i] + 0.5 * h * k2.d[i];
        const Rates k3 = derivatives(b, stage_y, assimilation, stage_now, correction, &a, &filling);
        for (u32 i = 0; i < Variable_count; ++i)
            stage_y[i] = y[i] + h * k3.d[i];
        const Rates k4 = derivatives(b, stage_y, assimilation, stage_now, correction, &a, &filling);
        for (u32 i = 0; i < Variable_count; ++i)
        {
            y[i] += h / 6.0 * (k1.d[i] + 2.0 * k2.d[i] + 2.0 * k3.d[i] + k4.d[i]);
        }
        f64 power[Power_count];
        for (u32 i = 0; i < Power_count; ++i)
        {
            power[i] = h / 6.0 * (k1.power[i] + 2.0 * k2.power[i] + 2.0 * k3.power[i] + k4.power[i]);
        }
        s->reserve_J = maximum(y[Variable_reserve], 0.0);
        s->length_cm = maximum(y[Variable_length], 0.0);
        s->maturity_J = y[Variable_maturity];
        s->reproduction_J = maximum(y[Variable_reproduction], 0.0);
        s->ageing_acceleration = maximum(y[Variable_ageing], 0.0);
        s->hazard_per_d = maximum(y[Variable_hazard], 0.0);
        s->survival = minimum(maximum(y[Variable_survival], 0.0), 1.0);
        s->batch_J = maximum(y[Variable_batch], 0.0);
        if (k1.buffer_exhausted)
            s->buffer_exhausted = true;
        // lambda over real time, tau / c
        change_lambda(&b->reproduction, s, h / maximum(correction, 1.0e-12));
        start_pregnancy_if_ready(&b->reproduction, s, b->egg_reserve_J, life_stage_index(b, s) == 2);
        // puberty within the step: maturation beyond E_H^p goes to the buffer (kappa_R)
        if (stage_now == 1 && s->maturity_J > p->deb_E_Hp)
        {
            s->reproduction_J += p->deb_kap_R * (s->maturity_J - p->deb_E_Hp);
            s->maturity_J = p->deb_E_Hp;
        }
        s->maturity_reached_J = maximum(s->maturity_reached_J, s->maturity_J);
        total.assimilation_J += assimilation * h;
        total.food_eaten_J += eaten;
        total.mobilisation_J += power[Power_mobilisation];
        total.somatic_maintenance_J += power[Power_somatic];
        total.maturity_maintenance_J += power[Power_maturity_maintenance];
        total.growth_J += power[Power_growth];
        total.allocation_J += power[Power_allocation];
    }
    if (life_stage_index(b, s) >= 1 && s->length_cm > 0.0 &&
        s->reserve_J < 0.1 * b->reserve_density_max * s->length_cm * s->length_cm * s->length_cm)
    {
        s->starved = true;
    }
    total.reserve_change_J = s->reserve_J + s->reproduction_J + s->batch_J + s->litter_J - reserve_start;
    total.structure_change_cm3 = s->length_cm * s->length_cm * s->length_cm - structure_start;
    total.mass =
        mass_fluxes(&b->mass_balance, total.assimilation_J, total.reserve_change_J, total.structure_change_cm3);
    return total;
}

static DebStep rates_at(const EnergyBudget *b, const DebState *s, bool foraging, f64 food_f, f64 temperature_C)
{
    const Parameters *p = &b->parameters;
    const s32 stage_now = life_stage_index(b, s);
    const Allocation a = allocation(b, stage_maturity(s), temperature_C);
    const f64 l2 = s->length_cm * s->length_cm;
    f64 assimilation = 0.0, eaten = 0.0;
    if (stage_now >= 1 && !a.climax)
    {
        if (!p->deb_gut)
        {
            assimilation = (foraging ? p->deb_p_Am * food_f * l2 : 0.0);
            eaten = assimilation / p->deb_kap_X;
        }
        else
        {
            const f64 ingestion = (foraging ? p->deb_p_Xm * food_f * l2 : 0.0);
            const f64 processing = p->deb_p_Am * l2 / p->deb_kap_X;
            const f64 capacity = p->deb_E_sm * l2 * s->length_cm;
            const bool has_food = s->stomach_J > 0.0 || ingestion >= processing;
            assimilation = p->deb_kap_X * (has_food ? processing : ingestion);
            eaten = s->stomach_J >= capacity ? minimum(ingestion, processing) : ingestion;
        }
    }
    // the batch filling only moves energy between buffers: the rates do not change
    const f64 y[Variable_count] = {s->reserve_J,           s->length_cm,    s->maturity_J, s->reproduction_J,
                                   s->ageing_acceleration, s->hazard_per_d, s->survival,   s->batch_J};
    const Rates r = derivatives(b, y, assimilation, stage_now, 1.0, &a, 0);
    DebStep step = {};
    step.assimilation_J = assimilation;
    step.food_eaten_J = eaten;
    step.mobilisation_J = r.power[Power_mobilisation];
    step.somatic_maintenance_J = r.power[Power_somatic];
    step.maturity_maintenance_J = r.power[Power_maturity_maintenance];
    step.growth_J = r.power[Power_growth];
    step.allocation_J = r.power[Power_allocation];
    step.reserve_change_J = r.d[Variable_reserve] + r.d[Variable_reproduction] + r.d[Variable_batch];
    step.structure_change_cm3 = 3.0 * l2 * r.d[Variable_length];
    step.mass = mass_fluxes(&b->mass_balance, step.assimilation_J, step.reserve_change_J, step.structure_change_cm3);
    return step;
}

static bool spawn(const EnergyBudget *b, DebState *s)
{
    return spawn(&b->reproduction, s, b->egg_reserve_J, life_stage_index(b, s) == 2);
}

static DebMasses masses(const EnergyBudget *b, const DebState *s)
{
    const Parameters *p = &b->parameters;
    const MassBalance *m = &b->mass_balance;
    DebMasses w = {};
    // structure at body density, reserve at water density (Add-my-Pet)
    w.structure_g = p->body_density_kg_m3 / 1000.0 * s->length_cm * s->length_cm * s->length_cm;
    // reserve and buffers: E / mu_E w_E / d_E; stomach: E_s / mu_X w_X / d_X
    w.reserve_g = s->reserve_J / p->deb_mu_E * m->molar_mass_reserve / p->deb_d_E;
    w.reproduction_g =
        (s->reproduction_J + s->batch_J + s->litter_J) / p->deb_mu_E * m->molar_mass_reserve / p->deb_d_E;
    w.stomach_g = s->stomach_J / p->deb_mu_X * m->molar_mass_food / p->deb_d_X;
    w.total_g = w.structure_g + w.reserve_g + w.reproduction_g + w.stomach_g;
    return w;
}

static DebState initial_state(const EnergyBudget *b)
{
    const Parameters *p = &b->parameters;
    DebState s = default_deb_state();
    s.lambda = b->reproduction.lambda;
    const DebStart start = (DebStart)choose("deb_start", p->deb_start, deb_start_names, DebStart_count, "");
    if (failed())
        return {};
    if (start == DebStart_egg)
    {
        s.reserve_J = b->egg_reserve_J;
        return s;
    }
    if (start == DebStart_birth)
    {
        s = born_from_egg(b);
    }
    else if (start == DebStart_puberty)
    {
        s = grown_to_puberty(b);
    }
    else
    {
        check_positive(p->deb_structure_initial_cm3, "deb_structure_initial_cm3");
        s.length_cm = cbrt(p->deb_structure_initial_cm3);
        s.reserve_J = p->deb_reserve_scaled_initial * b->reserve_density_max * p->deb_structure_initial_cm3;
        s.maturity_J = p->deb_maturity_initial_J;
        s.reproduction_J = p->deb_reproduction_initial_J;
    }
    s.stomach_J = p->deb_stomach_initial_J;
    s.lambda = b->reproduction.lambda;
    return s;
}
