/**
 * @file PmuData.hpp
 * @brief Modeling data for the PMU.
 */
#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Measurement
    {
      enum class PmuParameters : size_t
      {
        T, ///< \f$T\f$ Tracking time constant
      };

      enum class PmuBuses : size_t
      {
        bus, ///< Measured bus
      };

      enum class PmuSignalInputs : size_t
      {
      };

      enum class PmuSignalOutputs : size_t
      {
        freq, ///< Absolute frequency
      };

      enum class PmuMonitorableVariables : size_t
      {
        freq, ///< Absolute frequency
      };

      enum class PmuInitialValues : size_t
      {
        freq, ///< Absolute frequency
      };

      template <typename real_type, typename index_type>
      using PmuData = ComponentData<real_type, index_type, PmuParameters, PmuBuses, PmuSignalInputs, PmuSignalOutputs, PmuMonitorableVariables, PmuInitialValues>;

      using PmuManifest = ComponentManifest<PmuParameters, PmuBuses, PmuSignalInputs, PmuSignalOutputs, PmuMonitorableVariables, PmuInitialValues>;

      inline constexpr PmuManifest PMU_MANIFEST{
          .class_name     = "Pmu",
          .description    = "PMU measures absolute bus frequency from the voltage phasor.",
          .parameters     = {{
              {PmuParameters::T, "s", "T", "Tracking time constant"},
          }},
          .buses          = {{
              {PmuBuses::bus, "Measured bus"},
          }},
          .inputs         = {},
          .outputs        = {{
              {PmuSignalOutputs::freq, "Absolute frequency"},
          }},
          .monitors       = {{
              {PmuMonitorableVariables::freq, "p.u.", "Absolute frequency"},
          }},
          .initial_values = {{
              {PmuInitialValues::freq, "p.u.", "Absolute frequency"},
          }},
      };
      static_assert(PMU_MANIFEST.complete());
    } // namespace Measurement
  } // namespace PhasorDynamics
} // namespace GridKit
