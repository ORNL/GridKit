/**
 * @file AerodynamicsData.hpp
 * @brief Modeling data for Aerodynamics.
 */
#pragma once
#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Wind
    {
      enum class AerodynamicsParameters : size_t
      {
        radius,      ///< \f$R\f$ Rotor radius
        rho,         ///< \f$\rho\f$ Air density
        omega_rated, ///< \f$\Omega^\mathrm{rated}\f$ Rated turbine angular speed
        turbines,    ///< \f$N\f$ Number of turbines
        cutin,       ///< \f$v^\mathrm{in}\f$ Cut-in wind speed
        cutout,      ///< \f$v^\mathrm{out}\f$ Cut-out wind speed
      };

      enum class AerodynamicsBuses : size_t
      {
      };

      enum class AerodynamicsSignalInputs : size_t
      {
        windspeed, ///< Wind speed
        tspeed,    ///< Turbine speed deviation
        pitch,     ///< Blade pitch angle
      };

      enum class AerodynamicsSignalOutputs : size_t
      {
        pmech, ///< Mechanical power on system base
      };

      enum class AerodynamicsMonitorableVariables : size_t
      {
        windspeed, ///< Wind speed
        pmech,     ///< Mechanical power on system base
      };

      enum class AerodynamicsInitialValues : size_t
      {
        windspeed, ///< Wind speed
        tspeed,    ///< Turbine speed deviation
        pitch,     ///< Blade pitch angle
        pmech,     ///< Mechanical power on system base
      };

      template <typename real_type, typename index_type>
      using AerodynamicsData = ComponentData<real_type, index_type, AerodynamicsParameters, AerodynamicsBuses, AerodynamicsSignalInputs, AerodynamicsSignalOutputs, AerodynamicsMonitorableVariables, AerodynamicsInitialValues>;

      using AerodynamicsManifest = ComponentManifest<AerodynamicsParameters,
                                                     AerodynamicsBuses,
                                                     AerodynamicsSignalInputs,
                                                     AerodynamicsSignalOutputs,
                                                     AerodynamicsMonitorableVariables,
                                                     AerodynamicsInitialValues>;

      inline constexpr AerodynamicsManifest AERODYNAMICS_MANIFEST{
          .class_name     = "Aerodynamics",
          .description    = "Aerodynamics computes wind turbine mechanical power from wind speed, turbine speed, and blade pitch.",
          .parameters     = {{
              {AerodynamicsParameters::radius, "m", "R", "Rotor radius"},
              {AerodynamicsParameters::rho, "kg/m³", "\\rho", "Air density"},
              {AerodynamicsParameters::omega_rated, "rad/s", "\\Omega^\\mathrm{rated}", "Rated turbine angular speed"},
              {AerodynamicsParameters::turbines, "-", "N", "Number of turbines"},
              {AerodynamicsParameters::cutin, "m/s", "v^\\mathrm{in}", "Cut-in wind speed"},
              {AerodynamicsParameters::cutout, "m/s", "v^\\mathrm{out}", "Cut-out wind speed"},
          }},
          .buses          = {},
          .inputs         = {{
              {AerodynamicsSignalInputs::windspeed, "Wind speed"},
              {AerodynamicsSignalInputs::tspeed, "Turbine speed deviation"},
              {AerodynamicsSignalInputs::pitch, "Blade pitch angle"},
          }},
          .outputs        = {{
              {AerodynamicsSignalOutputs::pmech, "Mechanical power on system base"},
          }},
          .monitors       = {{
              {AerodynamicsMonitorableVariables::windspeed, "m/s", "Wind speed"},
              {AerodynamicsMonitorableVariables::pmech, "p.u.", "Mechanical power on system base"},
          }},
          .initial_values = {{
              {AerodynamicsInitialValues::windspeed, "m/s", "Wind speed"},
              {AerodynamicsInitialValues::tspeed, "p.u.", "Turbine speed deviation"},
              {AerodynamicsInitialValues::pitch, "deg", "Blade pitch angle"},
              {AerodynamicsInitialValues::pmech, "p.u.", "Mechanical power on system base"},
          }},
      };
      static_assert(AERODYNAMICS_MANIFEST.complete());
    } // namespace Wind
  } // namespace PhasorDynamics
} // namespace GridKit
