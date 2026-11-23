// Dynamic energy budget: the standard DEB model (Kooijman 2010) with optional stomach and ageing,
// and romoli, with anuran metamorphosis (Romoli et al. 2025). Rates at T_ref, per physiological day
// (d tau = c_T dt). Science in docs/processes.md.

#ifndef ECTOPHYS_DEB_ENERGY_BUDGET_H
#define ECTOPHYS_DEB_ENERGY_BUDGET_H

struct DebState
{
    f64 reserve_J;           // E
    f64 length_cm;           // L, structural length
    f64 maturity_J;          // E_H
    f64 maturity_reached_J;  // highest E_H so far: a stage passed is not left
    f64 reproduction_J;      // E_R
    f64 stomach_J;           // E_s
    f64 ageing_acceleration; // q (1/d2)
    f64 hazard_per_d;        // h (1/d)
    f64 survival;            // S
    f64 eggs_laid;
    f64 clutches_laid;
    f64 clutches_at_season_open;
    f64 reproduction_released_J; // deb_reproduction continuous
    bool starved;                // e fell below 0.1
    bool satiated;               // not foraging until the stomach holds less than del_s0 of its capacity
    // reproduction.h. season_opened_day: the day a calendar start opened the season, else 0.
    // batch_J is E_B; young_*: one young's E, L, E_H
    bool in_season, season_initialised;
    s32 season_opened_day;
    f64 temperature_mean_C;
    f64 batch_J;
    f64 season_fraction; // lambda, fraction of the year in the breeding season (deb_lambda)
    bool buffer_exhausted;
    bool pregnant;
    f64 litter_J;
    f64 litter_young;
    f64 young_reserve_J, young_length_cm, young_maturity_J;
};

static DebState default_deb_state()
{
    DebState state = {}; // season set at its first update, its fraction by set_up_budget
    state.survival = 1.0;
    return state;
}

// J over a step (advance_energy_budget), or J per physiological day (deb_flows_per_day).
struct DebFlows
{
    f64 assimilation_J;         // p_A
    f64 food_eaten_J;           // into the stomach, or processed without one
    f64 mobilisation_J;         // p_C
    f64 somatic_maintenance_J;  // p_S
    f64 maturity_maintenance_J; // p_J
    f64 growth_J;               // [E_G] dV when growing
    f64 allocation_J;           // (1 - kappa) p_C - p_J, to maturation or the buffer
    f64 recycling_J;            // romoli climax: kappa_V [E_G] p_L, structure into reserve
    f64 reserve_change_J;       // d(E + E_R + E_B), plus the litter's over a step
    f64 structure_change_cm3;   // dV
    MassFluxes mass;
};

// Wet masses (g); reproduction_g includes the batch buffer and a carried litter
struct DebMasses
{
    f64 structure_g, reserve_g, reproduction_g, stomach_g, total_g;
};

// f = deb_f X / (X + z K) (Holling type II); K is zoomed like {p_Am} (Kooijman 2010, section 8.2:
// K = {J_XAm} / {F_m})
static f64 functional_response(const Parameters *pars, f64 food_density)
{
    return isinf(food_density) ? pars->deb_f
                               : pars->deb_f * food_density / (food_density + pars->deb_zoom * pars->deb_K);
}

struct BatchFilling
{
    bool on;
    f64 season_fraction; // read only when on
};

const BatchFilling no_batch_filling = {};

// kappa, g and L_m over a step (romoli: kappa(T) from birth to the end of the climax)
struct AllocationRule
{
    f64 kappa, investment_ratio, length_max_cm;
    bool climax;
};

struct EnergyBudget
{
    Parameters parameters; // zoomed (deb_zoom)
    f64 constant_food_f;   // f at deb_X: for the start states and the egg reserve
    MassBalance mass_balance;
    f64 reserve_density_max; // [E_m]
    f64 length_heating_cm;   // L_T
    f64 egg_reserve_J;       // E_0
    bool tempcorr_old;
    AgeingDeath ageing_death;
    DebStart start;
    DebModel model; // never none: a budget exists
    Feeding feeding;
    AllocationRule standard; // kappa, g and L_m of the parameters
    ReproductionRules reproduction;
};
// romoli: kappa(T), and the climax, which does not feed
static AllocationRule make_allocation_rule(const EnergyBudget *budget, f64 maturity_J, f64 temperature_C);

static f64 temperature_correction(const EnergyBudget *budget, f64 temperature_C);
// Rates per physiological day.
static DebFlows deb_flows_per_day(const EnergyBudget *budget, const DebState *state, bool foraging, f64 food_f,
                                  f64 temperature_C);
// The breeding season over the step's hours, the budget over tau_d physiological days, then a clutch
// laid (viviparous: the young born) if can_spawn (the caller tests place and temperature).
static DebFlows advance_budget_step(const EnergyBudget *budget, DebState *state, f64 day_of_year, f64 temperature_C,
                                    f64 hours, f64 tau_d, bool foraging, f64 correction, f64 food_f, bool can_spawn);
// A clutch, a birth or the males' release (reproduction.h). Returns whether it happened.
static bool spawn(const EnergyBudget *budget, DebState *state);
// By maturity; Stage (animal/life_cycle.h) adds the larva
enum BudgetPhase : u32
{
    BudgetPhase_embryo,
    BudgetPhase_juvenile,
    BudgetPhase_adult,
    BudgetPhase_count
};
// Born, and not in a metamorphic climax (romoli).
static bool feeds(BudgetPhase stage, const AllocationRule *rule)
{
    return stage >= BudgetPhase_juvenile && !rule->climax;
}
// E_H may fall (p_J above the allocation), but birth, metamorphosis and puberty are not undone
static f64 stage_maturity(const DebState *state)
{
    return maximum(state->maturity_J, state->maturity_reached_J);
}
static BudgetPhase budget_phase(const EnergyBudget *budget, const DebState *state);
static DebMasses deb_masses(const EnergyBudget *budget, const DebState *state);

static bool has_batch(const EnergyBudget *budget)
{
    return budget->reproduction.batch == BatchRule_pecquerie;
}
static bool is_viviparous(const EnergyBudget *budget)
{
    return budget->reproduction.mode == ReproductionMode_viviparous;
}
static bool reproduces_continuously(const EnergyBudget *budget)
{
    return budget->reproduction.continuous;
}
// "starvation", "ageing", or 0 (the run goes on, or there is no budget).
static const char *budget_stop_reason(const EnergyBudget *budget, const DebState *state)
{
    if (!budget)
    {
        return 0;
    }
    // median: dies at S < 0.5, the median life span (DEBtool get_t50_s; Kooijman 2010, section 6.1)
    const bool aged = budget->ageing_death == AgeingDeath_median && state->survival < 0.5;
    return state->starved ? "starvation" : aged ? "ageing" : 0;
}
// A satiated animal (stomach, between meals) does not forage.
static bool is_satiated(const EnergyBudget *budget, const DebState *state)
{
    return budget && budget->feeding != Feeding_direct && state->satiated;
}
// A viviparous embryo develops at its mother's body temperature.
static bool carried_by_mother(const EnergyBudget *budget, const DebState *state)
{
    return is_viviparous(budget) && budget_phase(budget, state) == BudgetPhase_embryo;
}

// Returns energy_budget, or 0 without the DEB model or when its parameters fail. Sets the start state
// (the default one without a budget).
static EnergyBudget *set_up_budget(const Parameters *unzoomed, EnergyBudget *energy_budget, DebState *state);
// The budget's wet mass, or for a carried embryo the mother's (pars->standard_mass_g).
static f64 body_standard_mass_g(const Parameters *pars, const EnergyBudget *budget, const DebState *state);
// An egg (oviparous embryo) stays at its usual place.
static bool egg_stays_put(const EnergyBudget *budget, const DebState *state);
static void add_deb_flows(DebFlows *sum, const DebFlows *add);
// e = E / ([E_m] L^3)
static f64 scaled_reserve_density(const EnergyBudget *budget, f64 reserve_J, f64 length_cm);

// E / mu w / d rho_w: energy of reserve or food as wet mass at water density.
static f64 wet_mass_g(f64 energy_J, f64 potential_J_mol, f64 molar_mass, f64 dry_fraction);

#endif
