// The model's choices of formulation, resolved once from the text parameters when a
// model is built. The modules dispatch on these enums instead of comparing strings at
// every evaluation.
//
// To add a formulation to an option family: add a value to its enum here, map its name
// in options.cpp, and handle it in the dispatch function of its module.

#ifndef ECTOPHYS_CORE_OPTIONS_H
#define ECTOPHYS_CORE_OPTIONS_H

#include <cstddef>
#include <limits>
#include <string>
#include <vector>

#include "../io/parameters.h"
#include "../numerics/ode_solver.h"

namespace ectophys
{

enum class Shape
{
    allometric,
    cylinder,
    ellipsoid
};
enum class ShapeSolid
{
    sphere,
    cylinder
}; // the allometric body in internal conduction and free convection
enum class Conduction
{
    tracy_hemisphere,
    uniform_heat_generation
};
enum class Convection
{
    tracy_frog,
    mixed
};
enum class ThermalLayers
{
    core,
    core_shell
}; // the nodes of the body (thermal_layers)
enum class Appendages
{
    none,
    limbs
}; // appendages as a node of their own
enum class SkinRegions
{
    one,
    by_medium
}; // the skin as one surface or by medium (air, water)
enum class Turbulence
{
    none,
    kowalski_mitchell
}; // natural turbulence in forced convection
enum class SkyRadiation
{
    brunt,
    brutsaert
}; // the clear sky where none is given
enum class Orientation
{
    normal_to_sun,
    parallel_to_sun,
    average
};
enum class Silhouette
{
    zenith,
    normal_parallel,
    allometric
};
enum class SkinHumidity
{
    saturated,
    water_potential
};
enum class SkinBelowZero
{
    skin_temperature,
    at_zero_C
};
enum class WaterPotential
{
    polynomial,
    specific_hydration
};
enum class SoilHydraulicsModel
{
    campbell,
    skin_limited
};
enum class UptakeRadius
{
    disk,
    printed
};
enum class RegulationPriority
{
    hydration,
    temperature
};
enum class RetreatGround
{
    open,
    shaded
};
enum class Metabolism
{
    allometric,
    deb,
    none
};
enum class BehaviourActive
{
    target_range,
    thresholds
};
enum class BehaviourShelter
{
    first_in_range,
    wettest,
    thresholds
};
enum class Refuge
{
    soil,
    water
};
enum class ActivePeriod
{
    day,
    twilight,
    night
};
enum class PlaceKind
{
    surface,
    retreat,
    water
}; // foraging_places, spawning_places
enum class ActivePlace
{
    surface,
    water
};
enum class WaterProfile
{
    linear,
    mixed
};
enum class WaterLight
{
    none,
    attenuated
}; // the sunlight on the submerged body
enum class WaterProperties
{
    polynomials,
    reference
}; // of liquid water, in h_w
enum class OnDryPond
{
    stop,
    surface
};
enum class Drinking
{
    none,
    rate,
    refill
};
enum class WetGround
{
    none,
    water_available
}; // the ground at the surface where there is water
enum class DrinkingWater
{
    always,
    rain,
    dew,
    hours,
    given
}; // drinking_water

// A body state (the parameter body_states): a named change of the body, a posture or a
// physiological state, that the animal can take. It is written as a name and fields,
//   "water_conserving exposed=0.764 when=dry"
// The geometry fields are factors on the usual body (body/geometry.cpp):
//   exposed     A_s' = exposed A_s; not given: the skin not in contact, A_s' = A - A_v'
//   contact     A_v' = contact A_v
//   silhouette  the silhouettes x silhouette; not given: x the visible area (A_s' + A_v')
//               over that of the usual body
// The physiological fields replace a parameter while the state is taken (not given: the
// parameter): solar_absorptivity (colour change), skin_resistance_s_m and
// skin_wet_fraction (a cocoon, mucus, a drying skin).
// when: the unmet needs for which behaviour tries it (target-range rules), any of hot,
// cold and dry, joined by +; not given: never tried, only taken as the usual state.
// The orientation to the sun is separate, and combines with any body state.
struct BodyState
{
    std::string name;
    double exposed = std::numeric_limits<double>::quiet_NaN();
    double contact = 1.0;
    double silhouette = std::numeric_limits<double>::quiet_NaN();
    double solar_absorptivity = std::numeric_limits<double>::quiet_NaN();
    double skin_resistance_s_m = std::numeric_limits<double>::quiet_NaN();
    double skin_wet_fraction = std::numeric_limits<double>::quiet_NaN();
    bool when_hot = false, when_cold = false, when_dry = false;
    // whether it changes nothing (the usual body and physiology)
    bool unchanged() const;
};

struct ModelOptions
{
    Shape shape;
    ShapeSolid shape_solid;
    Conduction conduction;
    Convection convection;
    ThermalLayers thermal_layers;
    Appendages appendages;
    SkinRegions skin_regions;
    Turbulence turbulence;
    SkyRadiation sky_radiation;
    Orientation orientation;
    Silhouette silhouette;
    SkinHumidity skin_humidity;
    SkinBelowZero skin_below_zero;
    WaterPotential water_potential;
    SoilHydraulicsModel soil_hydraulics;
    UptakeRadius uptake_radius;
    RegulationPriority regulation_priority;
    std::vector<RetreatGround> retreat_ground; // in the order tried at each depth
    Metabolism metabolism;
    BehaviourActive behaviour_active;
    BehaviourShelter behaviour_shelter;
    std::vector<Refuge> refuges; // in the order the animal tries them
    std::vector<ActivePeriod> active_periods;
    std::vector<PlaceKind> foraging_places;
    std::vector<PlaceKind> spawning_places;
    std::vector<ActivePlace> active_places; // in the order tried
    WaterProfile water_profile;
    WaterLight water_light;
    WaterProperties water_properties;
    OnDryPond on_dry_pond;
    Drinking drinking;
    WetGround wet_ground;
    IntegrationMethod solver;                  // of transient runs
    std::vector<DrinkingWater> drinking_water; // water is available when any holds
    // the body states: [0] "usual" (no change), those of body_states in their order, and
    // "pressed" (contact x 1.2, of NicheMapR's thermoregulation, for the threshold rules) unless body_states
    // defines it; the usual state of the animal (body_state) and the index of "pressed"
    std::vector<BodyState> body_states;
    size_t body_state;
    size_t pressed_state;
};

// Whether a list of options holds a value.
template <class Enum> bool has(const std::vector<Enum> *list, Enum value)
{
    for (Enum item : *list)
    {
        if (item == value)
            return true;
    }
    return false;
}

// Throws std::invalid_argument naming the parameter and its allowed values when a text
// parameter has an unknown value, or when two choices do not go together (metabolism and
// deb).
ModelOptions resolve_options(const Parameters *parameters);

// A body state from its text, e.g. "water_conserving exposed=0.764 when=dry"; throws
// std::invalid_argument naming the field that is wrong.
BodyState parse_body_state(const char *text_text);

// Whether the orientation to the sun changes the silhouette (all shapes but allometric
// with silhouette = zenith).
inline bool orientation_matters(const ModelOptions *o)
{
    return o->shape != Shape::allometric || o->silhouette != Silhouette::zenith;
}

} // namespace ectophys

#endif
