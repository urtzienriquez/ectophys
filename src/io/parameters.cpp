#include "parameters.h"

#include <fstream>
#include <functional>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>

namespace ectophys
{

namespace
{

std::string trim(const char *text_text)
{
    const std::string text = text_text;
    const size_t first = text.find_first_not_of(" \t\r\n");
    if (first == std::string::npos)
        return "";
    const size_t last = text.find_last_not_of(" \t\r\n");
    return text.substr(first, last - first + 1);
}

double to_number(const char *key_text, const char *value_text)
{
    const std::string key = key_text;
    const std::string value = value_text;
    try
    {
        size_t used = 0;
        const double number = std::stod(value, &used);
        if (trim(value.substr(used).c_str()).empty())
            return number;
    }
    catch (...)
    {
    }
    throw std::invalid_argument("parameter " + key + ": not a number: " + value);
}

bool to_bool(const char *key_text, const char *value_text)
{
    const std::string key = key_text;
    const std::string value = value_text;
    if (value == "true" || value == "TRUE" || value == "1" || value == "yes")
        return true;
    if (value == "false" || value == "FALSE" || value == "0" || value == "no")
        return false;
    throw std::invalid_argument("parameter " + key + ": not true/false: " + value);
}

std::vector<double> to_numbers(const char *key_text, const char *value_text)
{
    const std::string key = key_text;
    const std::string value = value_text;
    std::vector<double> numbers;
    std::stringstream stream(value);
    std::string item;
    while (std::getline(stream, item, ','))
        numbers.push_back(to_number(key.c_str(), trim(item.c_str()).c_str()));
    return numbers;
}

// a list of names: comma-separated, each trimmed; empty items dropped (so "" is no names)
std::vector<std::string> to_texts(const char *value_text)
{
    const std::string value = value_text;
    std::vector<std::string> texts;
    std::stringstream stream(value);
    std::string item;
    while (std::getline(stream, item, ','))
    {
        item = trim(item.c_str());
        if (!item.empty())
            texts.push_back(item);
    }
    return texts;
}

std::string join_texts(const std::vector<std::string> *texts)
{
    std::string out;
    for (size_t i = 0; i < texts->size(); ++i)
        out += (i ? ", " : "") + (*texts)[i];
    return out;
}

std::string join(const std::vector<double> *values)
{
    std::ostringstream out;
    out.precision(10);
    for (size_t i = 0; i < values->size(); ++i)
        out << (i ? ", " : "") << (*values)[i];
    return out.str();
}

struct Entry
{
    std::string name;
    std::string type; // number, numbers, flag, text or texts (a list of names)
    std::string group;
    std::string description;
    std::function<void(Parameters *, const char *, const char *)> set;
    std::function<std::string(const Parameters *)> get;
};

std::string number_text(double value)
{
    std::ostringstream out;
    out.precision(10);
    out << value;
    return out.str();
}

#define NUMBER(name, group, text)                                                                                      \
    Entry                                                                                                              \
    {                                                                                                                  \
        #name, "number", group, text, [](Parameters *p, const char *k, const char *v)                                  \
        { p->name = to_number(k, v); }, [](const Parameters *p) { return number_text(p->name); }                       \
    }
#define FLAG(name, group, text)                                                                                        \
    Entry                                                                                                              \
    {                                                                                                                  \
        #name, "flag", group, text, [](Parameters *p, const char *k, const char *v)                                    \
        { p->name = to_bool(k, v); }, [](const Parameters *p) { return std::string(p->name ? "true" : "false"); }      \
    }
#define TEXT(name, group, text)                                                                                        \
    Entry                                                                                                              \
    {                                                                                                                  \
        #name, "text", group, text, [](Parameters *p, const char *, const char *v) { p->name = v; },                   \
            [](const Parameters *p) { return p->name; }                                                                \
    }
#define NUMBERS(name, group, text)                                                                                     \
    Entry                                                                                                              \
    {                                                                                                                  \
        #name, "numbers", group, text, [](Parameters *p, const char *k, const char *v)                                 \
        { p->name = to_numbers(k, v); }, [](const Parameters *p) { return join(&p->name); }                            \
    }
#define TEXTS(name, group, text)                                                                                       \
    Entry                                                                                                              \
    {                                                                                                                  \
        #name, "texts", group, text, [](Parameters *p, const char *, const char *v)                                    \
        { p->name = to_texts(v); }, [](const Parameters *p) { return join_texts(&p->name); }                           \
    }

// Every parameter, in a documented order. The defaults are Tracy's (1976) leopard frog.
const std::vector<Entry> *entries()
{
    static const std::vector<Entry> list = {
        // run control
        TEXT(mode, "run",
             "how the body temperature is found: transient (integrated through time), steady_state (the steady state "
             "of every row or hour) or given (read from temperature_core_C)"),
        NUMBER(output_interval_s, "run", "output interval (s); 0 = at the environment times"),
        NUMBER(temperature_initial_C, "run", "initial core temperature (C); -999 = air temperature at the start"),
        NUMBER(hydration_initial, "run",
               "initial body mass / standard mass (at most 1: a transient run sets a body above full hydration to it)"),
        TEXT(on_lethal_dehydration, "run",
             "stop, or rehydrate (reset to full hydration, count the event and continue)"),
        TEXT(on_dry_pond, "run",
             "an animal in the water when the pond dries (water_depth_cm 0): stop the run, or surface (on the dry bed "
             "until the water returns)"),
        TEXT(solver, "run",
             "the ODE integrator of transient runs: automatic (each of the other two by the stiffness of the moment), "
             "dormand_prince (explicit Runge-Kutta 5(4), whose steps stay below about 3 time constants of the body) or "
             "rosenbrock (Rodas4, implicit and stable at any step: fast when the body has short time constants, small, "
             "wet, in water or with a shell)"),
        NUMBER(solver_tolerance, "run", "relative tolerance of the temperatures in the ODE integrator"),
        NUMBER(solver_tolerance_C, "run", "absolute tolerance of the temperatures in the ODE integrator (C)"),
        NUMBER(solver_tolerance_water, "run",
               "relative tolerance of the body mass, the water totals and the physiological time in the ODE "
               "integrator, and absolute as a fraction of the standard mass"),
        NUMBER(solver_step_max_s, "run", "maximum integration step (s)"),
        // size, shape and posture
        NUMBER(standard_mass_g, "body", "standard (fully hydrated) mass W (g)"),
        TEXT(shape, "body",
             "how the areas are computed: allometric (power functions of the mass, the coefficients below; defaults "
             "Tracy's leopard frog), cylinder or ellipsoid (geometric solids)"),
        NUMBER(body_density_kg_m3, "body", "body density (kg/m3)"),
        NUMBER(shape_ratio_b, "body", "cylinder length/diameter ratio, L = 2 R b; ellipsoid b/a"),
        NUMBER(shape_ratio_c, "body", "ellipsoid c/a"),
        NUMBER(area_contact_fraction, "body", "cylinder and ellipsoid: contact area / total area"),
        TEXT(orientation, "body",
             "orientation to the sun, which sets the silhouette (all shapes but allometric with silhouette = zenith): "
             "normal_to_sun, parallel_to_sun or average"),
        TEXTS(body_states, "body",
              "body states the animal can take, each a name and fields: exposed, contact, silhouette (factors on the "
              "usual body), solar_absorptivity, skin_resistance_s_m, skin_wet_fraction (values while taken), when "
              "(hot, cold, dry joined by +: the needs behaviour tries it for), e.g. water_conserving exposed=0.764 "
              "when=dry; usual and pressed (contact=1.2) are built in"),
        TEXT(body_state, "body", "the usual body state: usual or one of body_states"),
        NUMBER(convection_length_m, "body", "convection length (m); 0 = that of the shape"),
        NUMBER(area_total_coefficient, "body",
               "allometric: A_s + A_v = coefficient W^exponent cm2 (default Tracy Eq. 9)"),
        NUMBER(area_total_exponent, "body", "allometric: exponent of the total area"),
        NUMBER(area_contact_coefficient, "body",
               "allometric: contact area A_v = coefficient W^exponent cm2 (default Tracy Eq. 8)"),
        NUMBER(area_contact_exponent, "body", "allometric: exponent of the contact area"),
        NUMBER(snout_vent_coefficient, "body",
               "allometric: snout-vent length, the convection length with convection = tracy_frog, L_sv = coefficient "
               "W^exponent cm (default Tracy Eq. 10)"),
        NUMBER(snout_vent_exponent, "body", "allometric: exponent of the snout-vent length"),
        NUMBERS(silhouette_polynomial, "body",
                "allometric with silhouette = zenith or normal_parallel: silhouette percent of total area, c0..c4 of a "
                "polynomial in zenith angle (Tracy Eq. 11)"),
        TEXT(silhouette, "body",
             "allometric: zenith (Eq. 11 at the zenith angle), normal_parallel (Eq. 11 at 0 deg normal to the sun, at "
             "90 deg parallel, their mean on average) or allometric (the normal and parallel silhouettes as power "
             "functions of the mass)"),
        NUMBER(silhouette_normal_coefficient, "body",
               "allometric with silhouette = allometric: silhouette normal to the sun = coefficient W^exponent cm2"),
        NUMBER(silhouette_normal_exponent, "body",
               "allometric with silhouette = allometric: exponent of the normal silhouette"),
        NUMBER(silhouette_parallel_coefficient, "body",
               "allometric with silhouette = allometric: silhouette parallel to the sun = coefficient W^exponent cm2"),
        NUMBER(silhouette_parallel_exponent, "body",
               "allometric with silhouette = allometric: exponent of the parallel silhouette"),
        TEXT(shape_solid, "body",
             "allometric: the solid the body is taken as in internal conduction (uniform_heat_generation) and free "
             "convection: sphere or cylinder (of length 4 R)"),
        // internal conduction and heat storage
        TEXT(conduction, "conduction",
             "tracy_hemisphere (Eqs. 6, 7) or uniform_heat_generation (Bird, Stewart and Lightfoot 1960)"),
        NUMBER(tissue_conductivity_W_m_K, "conduction", "tissue thermal conductivity k_t (W/(m K))"),
        NUMBER(conduction_correction, "conduction", "tracy_hemisphere: Tracy's surface to volume correction J"),
        NUMBER(area_core_coefficient, "conduction",
               "tracy_hemisphere: A_c = coefficient W^exponent cm2 (fitted to Tracy's Table 3)"),
        NUMBER(area_core_exponent, "conduction", "tracy_hemisphere: exponent of A_c"),
        NUMBER(substrate_conductivity_W_m_K, "conduction",
               "uniform_heat_generation: substrate thermal conductivity (W/(m K)); environment column overrides; in "
               "water from a microclimate, that of the water at its temperature (water_properties)"),
        NUMBER(substrate_depth_m, "conduction", "uniform_heat_generation: depth of substrate conduction (m)"),
        NUMBER(substrate_soil_node, "conduction",
               "with a NicheMapR micro output and no behaviour: the soil node of the substrate at the surface (1 = the "
               "surface)"),
        NUMBER(solar_diffuse_fraction, "radiation",
               "with a NicheMapR micro output: the fraction of the global solar radiation that is diffuse"),
        NUMBER(latitude_deg, "deb",
               "latitude of the site (degrees, negative south; -999 = not given): the hemisphere of the breeding "
               "season (deb_breeding_start); from a NicheMapR micro output"),
        NUMBER(specific_heat_J_kg_K, "conduction", "specific heat of the body (J/(kg K))"),
        // thermal layers, blood flow and appendages
        TEXT(thermal_layers, "layers",
             "core (one node, a skin of no heat capacity) or core_shell (a shell node with its own heat capacity "
             "between the core and the skin; Tracy 1982 Fig. 4)"),
        NUMBER(shell_mass_fraction, "layers", "core_shell: the shell's part of the body mass"),
        NUMBER(shell_position, "layers",
               "core_shell: the shell node's place on the conduction path from the core (0) to the skin (1)"),
        NUMBER(blood_flow_heating_g_kg_s, "layers",
               "blood flow core - shell (core_shell) or core - skin (core) while the outer node is warmer than the "
               "core, per kg body mass (g/(kg s)); 0 = none"),
        NUMBER(blood_flow_cooling_g_kg_s, "layers", "the same while the outer node is cooler than the core (g/(kg s))"),
        NUMBER(blood_specific_heat_J_kg_K, "layers", "specific heat of blood (J/(kg K))"),
        TEXT(skin_regions, "layers",
             "one (the exposed skin at one temperature) or by_medium (at the water surface, the skin in the air and "
             "the submerged skin as two surfaces, each with its share of the core-to-skin conductance and blood flow)"),
        TEXT(appendages, "layers",
             "none or limbs (a node of its own, exchanging heat with the environment and with the core; Tracy 1982 "
             "Fig. 6)"),
        NUMBER(appendage_area_fraction, "layers", "limbs: their part of the total area"),
        NUMBER(appendage_mass_fraction, "layers", "limbs: their part of the body mass"),
        NUMBER(appendage_diameter_m, "layers", "limbs: diameter of a limb, the convection length (m)"),
        NUMBER(appendage_tissue_conductance_W_K, "layers",
               "limbs: tissue conductance between the core and the limbs (W/K)"),
        NUMBER(blood_flow_appendage_heating_g_kg_s, "layers",
               "limbs: blood flow core - limbs while the limbs are warmer than the core, per kg body mass (g/(kg s))"),
        NUMBER(blood_flow_appendage_cooling_g_kg_s, "layers",
               "limbs: the same while the limbs are cooler than the core (g/(kg s))"),
        // radiation
        NUMBER(solar_absorptivity, "radiation", "solar absorptivity"),
        NUMBER(longwave_absorptivity, "radiation", "thermal (long-wave) absorptivity"),
        NUMBER(longwave_emissivity, "radiation", "thermal emissivity"),
        NUMBER(view_factor, "radiation", "view factor F of the exposed skin to the environment"),
        NUMBER(ground_emissivity, "radiation",
               "emissivity of the ground where its long-wave radiation is computed from the substrate temperature (1 = "
               "black body; Tracy 1982 D7: 1 - ground reflectivity)"),
        TEXT(sky_radiation, "radiation",
             "the clear sky where the environment gives none: brunt (Brunt 1932) or brutsaert (Brutsaert 1975)"),
        // convection
        TEXT(convection, "convection", "tracy_frog (Eqs. 14, 15) or mixed (free and forced by shape)"),
        NUMBER(convection_enhancement, "convection", "multiplier of the forced-convection coefficients"),
        TEXT(turbulence, "convection",
             "none or kowalski_mitchell (forced convection times 1.64 - 0.134 ln(z/L) at the animal's height z; Tracy "
             "1982 Eq. 5)"),
        NUMBER(height_above_ground_m, "convection", "kowalski_mitchell: height z of the animal above the ground (m)"),
        FLAG(convection_floor, "convection", "tracy_frog: free convection as a lower bound (still air)"),
        NUMBER(reynolds_transition, "convection", "tracy_frog: Reynolds number between the two correlations"),
        NUMBER(sherwood_a_low, "convection", "tracy_frog: Sh = a Re^b, a for low Re"),
        NUMBER(sherwood_b_low, "convection", "tracy_frog: b for low Re"),
        NUMBER(sherwood_a_high, "convection", "tracy_frog: a for high Re"),
        NUMBER(sherwood_b_high, "convection", "tracy_frog: b for high Re"),
        NUMBER(nusselt_c_low, "convection", "tracy_frog: Nu = c Re^d, c for low Re"),
        NUMBER(nusselt_d_low, "convection", "tracy_frog: d for low Re"),
        NUMBER(nusselt_c_high, "convection", "tracy_frog: c for high Re"),
        NUMBER(nusselt_d_high, "convection", "tracy_frog: d for high Re"),
        // evaporation
        NUMBER(skin_wet_fraction, "evaporation", "fraction of the exposed skin evaporating as free water"),
        NUMBER(skin_resistance_s_m, "evaporation",
               "skin resistance to vapour, in series with the boundary layer (s/m)"),
        TEXT(skin_humidity, "evaporation", "water_potential (Kelvin equation) or saturated (Tracy)"),
        TEXT(skin_below_zero, "evaporation",
             "skin below 0 C: skin_temperature (vapour over ice) or at_zero_C (as if at 0 C)"),
        NUMBER(eyes_area_fraction, "evaporation", "eye area / total area"),
        NUMBER(eyes_open_min_C, "evaporation", "eyes open (evaporate) above this core temperature (C)"),
        NUMBER(eyes_open_max_C, "evaporation", "eyes open below this core temperature (C)"),
        // metabolism and respiration
        TEXT(metabolism, "metabolism",
             "metabolic heat: auto (that of the energy budget when deb runs, else allometric), allometric (Andrews and "
             "Pough 1985, the parameters below), deb (that of the energy budget) or none"),
        NUMBER(metabolic_coefficient, "metabolism",
               "oxygen consumption of 1 g at 0 C (ml/h); O2 = coefficient x mass_g^mass_exponent x "
               "10^(temperature_coefficient x T) (Andrews and Pough 1985)"),
        NUMBER(metabolic_mass_exponent, "metabolism", "exponent of body mass in the oxygen consumption"),
        NUMBER(metabolic_temperature_coefficient, "metabolism",
               "temperature coefficient of the oxygen consumption (log10 per C)"),
        FLAG(respiration, "metabolism", "include respiratory water and heat loss"),
        NUMBER(oxygen_extraction_percent, "metabolism", "oxygen extraction efficiency (%)"),
        NUMBER(respiratory_quotient, "metabolism", "respiratory quotient"),
        NUMBER(exhaled_temperature_fraction, "metabolism",
               "exhaled air saturated at T_a + f (T_c - T_a): 1 at the core temperature, below 1 cooled by the nasal "
               "passages"),
        // water
        TEXT(water_potential, "water", "polynomial (Tracy Eq. 19) or specific_hydration (ln of hydration)"),
        NUMBERS(water_potential_polynomial, "water",
                "polynomial: suction (bar) = c0 + c1 h + c2 h^2 + c3 h^3, h = hydration (%)"),
        NUMBER(water_potential_full_J_kg, "water", "specific_hydration: water potential at full hydration (J/kg)"),
        NUMBER(specific_hydration_per_J_kg, "water", "specific_hydration: s, d(psi) = d(m) / (s m) (1/(J/kg))"),
        NUMBER(uptake_conductance_warm, "water",
               "skin hydraulic conductance K_frog at warm core temperature (kg/(m2 s J/kg)); 0 = no liquid uptake"),
        NUMBER(uptake_conductance_cold, "water", "K_frog at cold core temperature"),
        NUMBER(uptake_warm_C, "water", "core temperature (C) at and above which the warm K_frog applies"),
        NUMBER(uptake_cold_C, "water", "core temperature (C) at and below which the cold K_frog applies"),
        TEXT(uptake_radius, "water", "disk (pi r0^2 = A_v, reproduces Tracy) or printed (Eq. 2 as printed)"),
        TEXT(soil_hydraulics, "water", "campbell (Campbell 1985) or skin_limited"),
        NUMBER(soil_air_entry_J_kg, "water", "campbell: air-entry potential (J/kg)"),
        NUMBER(soil_campbell_b, "water", "campbell: b"),
        NUMBER(soil_saturated_conductivity_kg_s_m3, "water", "campbell: saturated conductivity (kg s/m3)"),
        NUMBER(soil_bulk_density_Mg_m3, "water", "campbell: bulk density (Mg/m3)"),
        NUMBER(soil_mineral_density_Mg_m3, "water", "campbell: mineral density (Mg/m3)"),
        FLAG(urination, "water", "void excess water once fully hydrated (Tracy)"),
        NUMBER(hydration_lethal, "water", "lethal body mass / standard mass"),
        // behaviour
        TEXT(microhabitat, "place",
             "the usual place, where the animal is without a reason to move: surface, water, retreat_open_<d>cm or "
             "retreat_shade_<d>cm"),
        NUMBER(shade_percent, "place", "the usual shade at the surface (%)"),
        NUMBER(water_depth_fraction, "place",
               "the usual depth in water, as a fraction of the pond depth: 0 at the surface (partly emerged, "
               "submerged_fraction), 1 at the bottom"),
        TEXTS(active_places, "behaviour",
              "places the animal can be in when active, in the order tried: surface and/or water (target_range rules)"),
        NUMBERS(water_depth_range, "behaviour",
                "in water: the shallowest and the deepest depth fractions the animal reaches (0 surface, 1 bottom); "
                "equal = no thermoregulation in water"),
        // behaviour switches: the names of the needs the animal regulates
        Entry{"regulation", "texts", "behaviour",
              "what the animal regulates by choosing its place every hour (needs a microclimate): temperature (its "
              "body temperature in the target range) and/or water (its hydration above the voluntary minimum); none "
              "given = no behaviour",
              [](Parameters *p, const char *k_text, const char *v_text)
              {
                  const std::string k = k_text;
                  const std::string v = v_text;
                  p->thermoregulation = p->hydroregulation = false;
                  for (const std::string &need : to_texts(v.c_str()))
                  {
                      if (need == "temperature")
                      {
                          p->thermoregulation = true;
                      }
                      else if (need == "water")
                      {
                          p->hydroregulation = true;
                      }
                      else
                      {
                          throw std::invalid_argument(k + ": " + need + " is not one of temperature and/or water");
                      }
                  }
              },
              [](const Parameters *p)
              {
                  std::vector<std::string> needs;
                  if (p->thermoregulation)
                      needs.push_back("temperature");
                  if (p->hydroregulation)
                      needs.push_back("water");
                  return join_texts(&needs);
              }},
        NUMBER(temperature_preferred_C, "behaviour", "preferred body temperature T_pref (C)"),
        NUMBER(temperature_voluntary_min_C, "behaviour", "voluntary minimum body temperature (C)"),
        NUMBER(temperature_voluntary_max_C, "behaviour", "voluntary maximum body temperature (C)"),
        NUMBER(temperature_precision, "behaviour",
               "precision p of the target range: 1 = as close to T_pref as possible, 0 = move only at the voluntary "
               "limits"),
        NUMBER(hydration_voluntary_min, "behaviour", "voluntary minimum body mass / standard mass"),
        NUMBER(hydration_resume, "behaviour",
               "after falling below the minimum, regulate until this body mass / standard mass"),
        TEXT(regulation_priority, "behaviour", "need satisfied first when not both can be: hydration or temperature"),
        TEXT(wet_ground, "drinking",
             "the ground at the surface: none (the soil water potential of the environment) or water_available (in the "
             "hours with water available at the surface by drinking_water, a > 0, the soil water potential is 0: rain, "
             "dew or puddles the skin takes up)"),
        TEXT(drinking, "drinking",
             "none, rate (a flux of water into the body, Eq. 1, at drinking_rate times the water available, where "
             "there is water to drink) or refill (at the start of an hour where there is water, the deficit drunk at "
             "once, times the water available; after NicheMapR)"),
        NUMBER(drinking_rate, "drinking",
               "rate: maximum drinking rate, as a fraction of the standard mass per hour (times the water available; "
               "falls to 0 over the last 1% of hydration)"),
        NUMBER(drinking_hydration_start, "drinking",
               "thirst: the animal drinks when its hydration is below this, until full (with its body temperature at "
               "or above CT_min)"),
        TEXTS(drinking_water, "drinking",
              "when there is water to drink at the surface (any of): always; rain (while the rain of the last "
              "drinking_rain_hours hours is at least drinking_rain_mm); dew (from an hour with dew until "
              "drinking_dew_hours after; the DEW of a micro output, or the ground at or below the dew point of the "
              "air); hours (the hours of the day drinking_hours); given (drinking_water_available). In the water "
              "always, in retreats never"),
        NUMBER(drinking_rain_mm, "drinking",
               "rain: the rain of the last drinking_rain_hours hours that leaves water to drink (mm; any rain above 0 "
               "at 0)"),
        NUMBER(drinking_rain_hours, "drinking",
               "rain: the hours over which the rain is summed, and so how long its water lasts (h)"),
        NUMBER(drinking_dew_hours, "drinking", "dew: the hours the dew lasts after the last hour with dew (h)"),
        NUMBERS(drinking_hours, "drinking",
                "hours: the hours of the day (0-23) with water to drink, e.g. 5, 6, 7, 8 (dew at dawn)"),
        NUMBER(drinking_water_available, "drinking",
               "given: the water available at the surface, 0-1 (one value, or one per hour from R or the column of an "
               "environment table); -1 = none"),
        TEXTS(refuges, "behaviour",
              "refuges the animal can use, in the order it tries them: soil (the retreats) and water (needs the water "
              "temperature in the microclimate); none given = no refuges"),
        NUMBERS(retreat_depths_cm, "behaviour",
                "soil depths of the retreats the animal can use (cm), each a soil node of the microclimate (DEP of the "
                "micro output); empty (the default) = every node below the surface; no retreats: refuges without soil"),
        TEXTS(retreat_ground, "behaviour",
              "the ground over the retreats: open and/or shaded, in the order tried at each depth"),
        NUMBER(
            submerged_fraction, "behaviour",
            "in water at the surface: fraction of the total area under water (the rest is in air); deeper, all of it"),
        TEXT(water_profile, "pond",
             "water temperature between the pond surface and bottom: linear (in the depth) or mixed (uniform at the "
             "mean when the surface water is denser, as a pond overturns)"),
        NUMBERS(temperature_water_surface_C, "pond",
                "the water temperature at the surface of the pond, one per hour (C; with a NicheMapR micro output, "
                "e.g. from pond_from_soil()); none = no pond"),
        NUMBERS(temperature_water_bottom_C, "pond",
                "the water temperature at the bottom of the pond, one per hour (C)"),
        NUMBERS(temperature_water_profile_C, "pond",
                "the water temperature at evenly spaced depth fractions (0 surface to 1 bottom), an hour x point "
                "matrix, as a pond model gives it (aquaclim's run_aqua()); the temperature at a depth is then linear "
                "between its points"),
        NUMBERS(water_depth_cm, "pond", "the depth of the pond, one per hour (cm; 0 = dry); none = always water"),
        NUMBER(water_speed_m_s, "pond", "in water: speed of the water past the animal (m/s)"),
        TEXT(water_light, "pond",
             "the sunlight on the submerged body: none (none reaches it) or attenuated (the light at the depth of the "
             "body, exp(-K_d z), K_d = water_light_attenuation_per_m; at the surface the submerged part has the full "
             "sunlight)"),
        NUMBER(water_light_attenuation_per_m, "pond",
               "water_light = attenuated: the attenuation coefficient of the light in the water, K_d (1/m; clear water "
               "small, turbid or coloured water large); -999 = not given"),
        TEXT(water_properties, "pond",
             "the properties of liquid water in the heat exchange with the water: polynomials or reference (Kell 1975 "
             "density and expansion, Kestin et al. 1978 viscosity, Ramires et al. 1995 conductivity, Jamieson et al. "
             "1969 specific heat)"),
        TEXT(behaviour_active, "behaviour",
             "rules in the active periods, which say whether the animal stays at the surface (and how) or shelters: "
             "target_range (predicted options kept in a target range) or thresholds (thresholds on the steady state, "
             "NicheMapR's thermoregulation)"),
        TEXT(
            behaviour_shelter, "behaviour",
            "which refuge when the animal shelters: first_in_range (the first refuge in the target range and above the "
            "hydration target), wettest (the highest soil water potential, the water 0, between CT_min and CT_max) or "
            "thresholds (the shallowest soil between CT_min and CT_max - (CT_max - VT_max)/2, NicheMapR's; no water)"),
        TEXTS(active_periods, "behaviour",
              "periods in which the animal can be at the surface: day, twilight and/or night (threshold rules: "
              "twilight alone, at every hour); none given = never"),
        NUMBER(temperature_basking_min_C, "behaviour",
               "threshold rules: T_B_min, below it the animal leaves the surface (C)"),
        NUMBER(temperature_emergence_min_C, "behaviour",
               "threshold rules: T_RB_min, an animal in a colder burrow stays there (C)"),
        NUMBER(temperature_critical_min_C, "behaviour",
               "critical minimum CT_min (C): threshold rules, lower limit of the burrow soil; wettest shelter, lower "
               "limit of the refuges"),
        NUMBER(temperature_critical_max_C, "behaviour",
               "critical maximum CT_max (C): threshold rules, burrow soil below CT_max - (CT_max - VT_max)/2; wettest "
               "shelter, upper limit of the refuges"),
        NUMBER(shade_step_percent, "behaviour", "threshold rules: steps in which shade is added (%)"),
        // dynamic energy budget (the parameters of the model: deb_ + the symbol of Add-my-Pet)
        Entry{"deb", "text", "deb",
              "the energy budget (growth, reproduction, metabolic heat and body mass): none, std (the standard DEB "
              "model) or romoli (the standard model with the metamorphosis climax, in which the tadpole does not feed "
              "and recycles structure into reserve at constant reserve density, and kappa(T) from birth to the end of "
              "the climax; Romoli et al. 2025)",
              [](Parameters *p, const char *k_text, const char *v_text)
              {
                  const std::string k = k_text;
                  const std::string v = v_text;
                  if (v != "none" && v != "std" && v != "romoli")
                  {
                      throw std::invalid_argument(k + " must be none, std or romoli: " + v);
                  }
                  p->deb = v != "none";
                  p->deb_model = v == "none" ? "std" : v;
              },
              [](const Parameters *p) { return p->deb ? p->deb_model : std::string("none"); }},
        Entry{"feeding", "text", "deb",
              "how food is assimilated: direct (while foraging) or stomach (food passes through a stomach, so the "
              "animal assimilates while not foraging; NicheMapR's gut model)",
              [](Parameters *p, const char *k_text, const char *v_text)
              {
                  const std::string k = k_text;
                  const std::string v = v_text;
                  if (v != "direct" && v != "stomach")
                      throw std::invalid_argument(k + " must be direct or stomach: " + v);
                  p->deb_gut = v == "stomach";
              },
              [](const Parameters *p) { return std::string(p->deb_gut ? "stomach" : "direct"); }},
        TEXT(deb_start, "deb", "initial state: egg, birth, puberty (reached at constant food f) or given"),
        NUMBER(deb_reserve_scaled_initial, "deb", "given start: scaled reserve density e"),
        NUMBER(deb_structure_initial_cm3, "deb", "given start: structural volume V (cm3)"),
        NUMBER(deb_maturity_initial_J, "deb", "given start: maturity E_H (J)"),
        NUMBER(deb_reproduction_initial_J, "deb", "given start: reproduction buffer E_R (J)"),
        NUMBER(deb_stomach_initial_J, "deb", "initial food energy in the stomach E_s (J)"),
        NUMBER(deb_f, "deb",
               "f: scaled functional response (usually 0-1; above 1, food better than the reference f = 1 of the "
               "parameters, as the f of an Add-my-Pet data set), a multiplier of X / (X + K): the animal assimilates "
               "(with a stomach, eats) at f = deb_f X / (X + K)"),
        NUMBER(deb_X, "deb",
               "X: food density where the animal forages (in the units of deb_K; inf = unlimited, f = deb_f), for the "
               "places not given below; hourly from R"),
        NUMBER(deb_X_surface, "deb", "X at the surface; -1 = deb_X"),
        NUMBER(deb_X_retreat, "deb", "X in the retreats; -1 = deb_X"),
        NUMBER(deb_X_water, "deb", "X in the water; -1 = deb_X"),
        NUMBER(deb_K, "deb",
               "K: half-saturation coefficient of the functional response X / (X + K), in the units of deb_X"),
        NUMBER(deb_p_Am, "deb", "{p_Am}: maximum surface-specific assimilation rate (J/(cm2 d))"),
        NUMBER(deb_v, "deb", "v: energy conductance (cm/d)"),
        NUMBER(deb_kap, "deb", "kap: allocation fraction to soma"),
        NUMBER(deb_kap_R, "deb",
               "kap_R: reproduction efficiency (the buffer keeps kap_R of the allocation, the rest is dissipated)"),
        NUMBER(deb_kap_X, "deb", "kap_X: digestion efficiency of food to reserve"),
        NUMBER(deb_kap_P, "deb", "kap_P: faecation efficiency of food to faeces"),
        NUMBER(deb_p_M, "deb", "[p_M]: volume-specific somatic maintenance (J/(cm3 d))"),
        NUMBER(deb_p_T, "deb", "{p_T}: surface-specific somatic maintenance (J/(cm2 d))"),
        NUMBER(deb_k_J, "deb", "k_J: maturity maintenance rate coefficient (1/d)"),
        NUMBER(deb_E_G, "deb", "[E_G]: specific cost for structure (J/cm3)"),
        NUMBER(deb_E_Hb, "deb", "E_Hb: maturity at birth (J)"),
        NUMBER(deb_E_Hp, "deb", "E_Hp: maturity at puberty (J)"),
        NUMBER(deb_E_Hj, "deb",
               "E_Hj: maturity at metamorphosis (J), for the stage larva of a life cycle (birth to E_Hj); 0 = none; "
               "romoli: the end of the climax (Gosner stage 46)"),
        NUMBER(deb_E_Hc, "deb",
               "romoli: E_H^GS42, maturity at the start of the metamorphosis climax (Gosner stage 42), J"),
        NUMBER(deb_kap_V, "deb",
               "romoli: kap_V, efficiency of the conversion of tadpole structure to reserve during the climax"),
        NUMBER(
            deb_b_N, "deb",
            "romoli: b_N, strength of the temperature effect on kappa from birth to the end of the climax (0 = none)"),
        NUMBER(deb_h_a, "deb", "h_a: Weibull ageing acceleration (1/d2)"),
        NUMBER(deb_s_G, "deb", "s_G: Gompertz stress coefficient"),
        NUMBER(deb_E_0, "deb", "E_0: initial reserve of an egg (J); 0 = computed so that e at birth is f"),
        NUMBER(deb_zoom, "deb",
               "zoom factor of the covariation rules: a bigger (above 1) or smaller version of the species, {p_Am} and "
               "{p_Xm} times it, the maturity thresholds times its cube, a given E_0 times its fourth power; 1 = as "
               "the parameters give it"),
        NUMBER(deb_z_m, "deb",
               "z_m: zoom factor of the males (cm; Add-my-Pet), not used by the model: a male is the animal with "
               "deb_p_Am = deb_z_m deb_p_M / deb_kap, built by amp_parameters(sex = male) in R; 0 = not given"),
        NUMBER(deb_del_M, "deb", "del_M: shape coefficient, physical length = L / del_M"),
        NUMBER(deb_T_ref, "deb", "T_ref: reference temperature of the rates (K)"),
        NUMBER(deb_T_A, "deb", "T_A: Arrhenius temperature (K)"),
        NUMBER(deb_T_L, "deb", "T_L: lower boundary of the thermal tolerance range (K)"),
        NUMBER(deb_T_H, "deb", "T_H: upper boundary of the thermal tolerance range (K)"),
        NUMBER(deb_T_AL, "deb", "T_AL: Arrhenius temperature for the decline below T_L (K); 0 = none"),
        NUMBER(deb_T_AH, "deb", "T_AH: Arrhenius temperature for the decline above T_H (K); 0 = none"),
        TEXT(deb_ageing_death, "deb",
             "death from ageing: none (the survival probability S is an output only) or median (the animal dies when S "
             "falls below 0.5, the median life span, as DEBtool's get_t50 defines it; the run stops with stop_reason "
             "ageing)"),
        TEXT(deb_c_T, "deb",
             "temperature correction factor c_T: tempcorr (DEBtool since 2019, used for Add-my-Pet: the decline below "
             "T_L only under T_ref, above T_H only over it) or tempcorr_old (DEBtool's former function: both declines "
             "at every temperature)"),
        NUMBER(deb_d_V, "deb", "d_V: specific density of structure (g dry/cm3)"),
        NUMBER(deb_d_E, "deb", "d_E: specific density of reserve and reproduction buffer (g dry/cm3)"),
        NUMBER(deb_d_X, "deb", "d_X: specific density of food (g dry/cm3); the rest of the food is water"),
        NUMBER(deb_mu_X, "deb", "mu_X: chemical potential of food (J/C-mol)"),
        NUMBER(deb_mu_E, "deb", "mu_E: chemical potential of reserve (J/C-mol)"),
        NUMBER(deb_mu_V, "deb", "mu_V: chemical potential of structure (J/C-mol)"),
        NUMBER(deb_mu_P, "deb", "mu_P: chemical potential of faeces (J/C-mol)"),
        NUMBERS(deb_n_X, "deb", "n_X: chemical indices of C, H, O and N of food"),
        NUMBERS(deb_n_E, "deb", "n_E: chemical indices of C, H, O and N of reserve"),
        NUMBERS(deb_n_V, "deb", "n_V: chemical indices of C, H, O and N of structure"),
        NUMBERS(deb_n_P, "deb", "n_P: chemical indices of C, H, O and N of faeces"),
        NUMBERS(deb_n_N, "deb",
                "n_N: chemical indices of C, H, O and N of the nitrogenous waste: ammonia 0,3,0,1; urea 1,4,1,2; uric "
                "acid 1,0.8,0.6,0.8 (default)"),
        NUMBER(
            deb_h_N, "deb",
            "h_N: molar enthalpy of the nitrogenous waste (J/C-mol); 0 = that of ammonia, urea or uric acid, from n_N"),
        FLAG(deb_hydrogen_from_potential, "deb",
             "set the H index of food, reserve, structure and faeces from their chemical potentials (as NicheMapR's "
             "DEB functions with stoich_mode 0)"),
        NUMBER(deb_p_Xm, "deb", "gut: {p_Xm}, maximum surface-specific ingestion rate (J/(cm2 d))"),
        NUMBER(deb_E_sm, "deb", "gut: [E_sm], maximum stomach energy per structural volume (J/cm3)"),
        NUMBER(deb_stomach_satiation, "deb",
               "gut: stomach fullness at and above which the animal does not forage (threshold rules: and goes to its "
               "burrow unless its body temperature has reached T_pref and T_RB_min)"),
        NUMBER(deb_clutch_size, "deb", "eggs per clutch"),
        TEXT(deb_breeding_start, "deb",
             "what opens the breeding season: always, day (deb_breeding_start_day), summer_solstice, autumn_equinox, "
             "winter_solstice, spring_equinox (their usual days, by the hemisphere of latitude_deg) or warm (the mean "
             "body temperature reaches deb_breeding_start_C); clutches are laid, pregnancies begin and batches are "
             "prepared only in it"),
        TEXT(deb_breeding_end, "deb",
             "what closes the breeding season: never, day (deb_breeding_end_day), summer_solstice, autumn_equinox, "
             "winter_solstice, spring_equinox, cool (the mean body temperature falls below deb_breeding_end_C) or "
             "buffer_empty (the batch has emptied the reproduction buffer; the last, smaller batch is laid)"),
        NUMBER(deb_breeding_start_day, "deb", "deb_breeding_start = day: the day of the year (1-366)"),
        NUMBER(deb_breeding_end_day, "deb", "deb_breeding_end = day: the day of the year (1-366)"),
        NUMBER(deb_breeding_start_C, "deb",
               "deb_breeding_start = warm: the mean body temperature (C; -999 = not given)"),
        NUMBER(deb_breeding_end_C, "deb", "deb_breeding_end = cool: the mean body temperature (C; -999 = not given)"),
        NUMBER(deb_breeding_temperature_days, "deb",
               "the time scale of the mean body temperature of the warm and cool cues (d; exponential mean)"),
        TEXT(deb_batch, "deb",
             "the batch buffer: none (clutches from the reproduction buffer) or pecquerie (Pecquerie et al. 2009: in "
             "the season a batch is prepared from the buffer at their rate, and clutches come from the batch)"),
        TEXT(deb_batch_size, "deb",
             "when a batch is complete: clutch (deb_clutch_size eggs of E_0) or structure (deb_batch_J_cm3 per "
             "structural volume)"),
        NUMBER(deb_batch_J_cm3, "deb",
               "[E_B]: the energy of a batch per structural volume (J/cm3), with deb_batch_size = structure"),
        NUMBER(deb_lambda, "deb",
               "lambda: the largest fraction of the year in which the animal breeds, in the batch's preparation rate "
               "(0 = the length of a calendar season)"),
        TEXT(deb_lambda_change, "deb",
             "how lambda changes: none, or pregnancy (it falls by the fraction of the year spent pregnant, and is 0.1 "
             "when below 0; NicheMapR's rule)"),
        TEXT(deb_reproduction_mode, "deb",
             "oviparous (clutches laid as eggs) or viviparous (a litter ready in the season starts a pregnancy; the "
             "young develop at the mother's body temperature and are born at deb_young_birth_maturity_J where and when "
             "she can spawn)"),
        NUMBER(deb_young_birth_maturity_J, "deb", "viviparous: the maturity of the young at birth (J; 0 = deb_E_Hb)"),
        TEXT(deb_reproduction, "deb",
             "how the reproduction buffer is emptied where and when the animal can spawn (spawning_places, its "
             "voluntary temperatures): clutches (of deb_clutch_size eggs, when the buffer holds one; females) or "
             "continuous (all of it every hour, counted as reproductive output, reproduction_released_J, not eggs; "
             "males)"),
        TEXTS(foraging_places, "behaviour",
              "where the animal can forage (within its voluntary temperatures and hydration, not satiated): surface, "
              "retreat (e.g. amphibians feeding underground) and/or water; none given = nowhere"),
        TEXTS(spawning_places, "behaviour",
              "where the animal lays a clutch (when its buffer holds one and its body temperature is in the voluntary "
              "range): surface, retreat and/or water (e.g. water for pond-breeding amphibians)"),
        NUMBER(deb_faeces_water, "deb", "water fraction of the wet faeces"),
        NUMBER(deb_urine_water, "deb", "water fraction of the urine (nitrogenous waste plus water)")};
    return &list;
}

#undef NUMBER
#undef FLAG
#undef TEXT
#undef NUMBERS
#undef TEXTS

const Entry *find_entry(const char *key_text)
{
    const std::string key = key_text;
    for (const Entry &entry : *entries())
    {
        if (entry.name == key)
            return &entry;
    }
    return nullptr;
}

} // namespace

void set_parameter(Parameters *parameters, const char *key_text, const char *value_text)
{
    const std::string key = key_text;
    const std::string value = value_text;
    const Entry *entry = find_entry(key.c_str());
    if (entry == nullptr)
        throw std::invalid_argument("unknown parameter: " + key);
    entry->set(parameters, key.c_str(), value.c_str());
}

void read_parameter_file(const char *path_text, Parameters *parameters, const char *kind)
{
    const std::string path = path_text;
    std::ifstream file(path);
    if (!file)
        throw std::runtime_error("cannot open parameter file: " + path);
    std::string line;
    int line_number = 0;
    while (std::getline(file, line))
    {
        ++line_number;
        const size_t comment = line.find('#');
        if (comment != std::string::npos)
            line = line.substr(0, comment);
        line = trim(line.c_str());
        if (line.empty())
            continue;
        const size_t equals = line.find('=');
        if (equals == std::string::npos)
        {
            throw std::runtime_error(path + ":" + std::to_string(line_number) + ": expected key = value");
        }
        const std::string key = trim(line.substr(0, equals).c_str());
        if (kind && std::string(parameter_kind(key.c_str())) != kind)
        {
            const auto what = [](const char *k_text)
            {
                const std::string k = k_text;
                return k == "parameters" ? "a parameter of the animal"
                       : k == "settings" ? "a setting of the run"
                                         : "a condition of the environment";
            };
            throw std::runtime_error(path + ":" + std::to_string(line_number) + ": " + key + " is " +
                                     what(parameter_kind(key.c_str())) + ", not " + what(kind));
        }
        set_parameter(parameters, key.c_str(), trim(line.substr(equals + 1).c_str()).c_str());
    }
}

std::string describe_parameters(const Parameters *parameters)
{
    std::ostringstream out;
    for (const Entry &entry : *entries())
    {
        out << entry.name << " = " << entry.get(parameters) << "\n";
    }
    return out.str();
}

const char *parameter_kind(const char *name_text)
{
    const std::string name = name_text;
    // the modeller's choices: how the run is solved, which processes are simulated, the
    // physics formulations not fitted to an animal, the starting state, and what to do at
    // lethal dehydration or when the pond dries (the usual place is a trait of the animal)
    static const std::set<std::string> settings = {"mode",
                                                   "output_interval_s",
                                                   "solver",
                                                   "solver_tolerance",
                                                   "solver_tolerance_C",
                                                   "solver_tolerance_water",
                                                   "solver_step_max_s",
                                                   "temperature_initial_C",
                                                   "hydration_initial",
                                                   "on_lethal_dehydration",
                                                   "on_dry_pond",
                                                   "regulation",
                                                   "shade_step_percent",
                                                   "metabolism",
                                                   "respiration",
                                                   "skin_humidity",
                                                   "skin_below_zero",
                                                   "uptake_radius",
                                                   "soil_hydraulics",
                                                   "convection_floor",
                                                   "drinking",
                                                   "water_light",
                                                   "water_properties",
                                                   "wet_ground",
                                                   "deb",
                                                   "feeding",
                                                   "deb_start",
                                                   "deb_reserve_scaled_initial",
                                                   "deb_structure_initial_cm3",
                                                   "deb_maturity_initial_J",
                                                   "deb_reproduction_initial_J",
                                                   "deb_stomach_initial_J",
                                                   "deb_c_T",
                                                   "deb_ageing_death",
                                                   "deb_hydrogen_from_potential",
                                                   "sky_radiation"};
    // conditions of the environment that a microclimate does not give
    static const std::set<std::string> environment = {"soil_air_entry_J_kg",
                                                      "soil_campbell_b",
                                                      "soil_saturated_conductivity_kg_s_m3",
                                                      "soil_bulk_density_Mg_m3",
                                                      "soil_mineral_density_Mg_m3",
                                                      "substrate_conductivity_W_m_K",
                                                      "substrate_depth_m",
                                                      "substrate_soil_node",
                                                      "solar_diffuse_fraction",
                                                      "water_profile",
                                                      "temperature_water_surface_C",
                                                      "temperature_water_bottom_C",
                                                      "water_depth_cm",
                                                      "water_speed_m_s",
                                                      "temperature_water_profile_C",
                                                      "water_light_attenuation_per_m",
                                                      "convection_enhancement",
                                                      "turbulence",
                                                      "ground_emissivity",
                                                      "deb_f",
                                                      "deb_X",
                                                      "deb_X_surface",
                                                      "deb_X_retreat",
                                                      "deb_X_water",
                                                      "drinking_water",
                                                      "drinking_rain_mm",
                                                      "drinking_rain_hours",
                                                      "drinking_dew_hours",
                                                      "drinking_hours",
                                                      "drinking_water_available",
                                                      "latitude_deg"};
    if (settings.count(name))
        return "settings";
    if (environment.count(name))
        return "environment";
    return "parameters"; // the modelled animal
}

std::string first_difference(const Parameters *a, const Parameters *b, bool (*compared)(const char *name))
{
    for (const Entry &entry : *entries())
    {
        if (compared(entry.name.c_str()) && entry.get(a) != entry.get(b))
            return entry.name;
    }
    return "";
}

std::string parameter_table(const Parameters *parameters)
{
    std::ostringstream out;
    out << "name\tkind\ttype\tgroup\tdefault\tdescription\n";
    for (const Entry &entry : *entries())
    {
        out << entry.name << "\t" << parameter_kind(entry.name.c_str()) << "\t" << entry.type << "\t" << entry.group
            << "\t" << entry.get(parameters) << "\t" << entry.description << "\n";
    }
    return out.str();
}

} // namespace ectophys
