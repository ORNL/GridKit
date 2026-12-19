/**
 * @file WtgaraData.hpp
 * @brief Modeling data for WTGARA.
 */
#pragma once
#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Wind
    {
      enum class WtgaraParameters : size_t
      {
        mva, ///< \f$S^\mathrm{base}\f$ Turbine power base
        Ka,  ///< \f$K_\mathrm{a}\f$ Aerodynamic gain
      };

      enum class WtgaraBuses : size_t
      {
      };

      enum class WtgaraSignalInputs : size_t
      {
        pitch, ///< Blade pitch angle
      };

      enum class WtgaraSignalOutputs : size_t
      {
        pmech, ///< Mechanical power on system base
      };

      enum class WtgaraMonitorableVariables : size_t
      {
        pmech, ///< Mechanical power
      };

      enum class WtgaraInitialValues : size_t
      {
        pitch, ///< Blade pitch angle
        pmech, ///< Mechanical power on system base
      };

      template <typename real_type, typename index_type>
      using WtgaraData = ComponentData<real_type, index_type, WtgaraParameters, WtgaraBuses, WtgaraSignalInputs, WtgaraSignalOutputs, WtgaraMonitorableVariables, WtgaraInitialValues>;

      using WtgaraManifest = ComponentManifest<WtgaraParameters,
                                               WtgaraBuses,
                                               WtgaraSignalInputs,
                                               WtgaraSignalOutputs,
                                               WtgaraMonitorableVariables,
                                               WtgaraInitialValues>;

      inline constexpr WtgaraManifest WTGARA_MANIFEST{
          .class_name     = "Wtgara",
          .description    = "WTGARA computes Type 3 wind turbine mechanical power from blade pitch.",
          .parameters     = {{
              {WtgaraParameters::mva, "MVA", "S^\\mathrm{base}", "Turbine power base"},
              {WtgaraParameters::Ka, "p.u./deg²", "K_\\mathrm{a}", "Aerodynamic gain"},
          }},
          .buses          = {},
          .inputs         = {{
              {WtgaraSignalInputs::pitch, "Blade pitch angle"},
          }},
          .outputs        = {{
              {WtgaraSignalOutputs::pmech, "Mechanical power on system base"},
          }},
          .monitors       = {{
              {WtgaraMonitorableVariables::pmech, "p.u.", "Mechanical power"},
          }},
          .initial_values = {{
              {WtgaraInitialValues::pitch, "deg", "Blade pitch angle"},
              {WtgaraInitialValues::pmech, "p.u.", "Mechanical power on system base"},
          }},
      };
      static_assert(WTGARA_MANIFEST.complete());
    } // namespace Wind
  } // namespace PhasorDynamics
} // namespace GridKit
