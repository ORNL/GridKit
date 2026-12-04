/**
 * @file GasCompressorData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for gas compressors.
 */
#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Gas
    {
      /// Parameters for a gas compressor
      enum class GasCompressorParameters : size_t
      {
      };

      /// Buses for a gas compressor
      enum class GasCompressorBuses : size_t
      {
        bus1, ///< \f$p_1\f$ Required Known suction pressure [Pa]
        bus2, ///< \f$p_2\f$ Required Known discharge pressure [Pa]
      };

      /// Signal inputs supported for a gas compressor
      enum class GasCompressorSignalInputs : size_t
      {
      };

      /// Signal outputs supported for a gas compressor
      enum class GasCompressorSignalOutputs : size_t
      {
      };

      /// Variables able to be monitored for a gas compressor
      enum class GasCompressorMonitorableVariables : size_t
      {
        q, ///< \f$q\f$ Mass flow from bus 1 to bus 2 [kg/s]
      };

      /// Initial values for a gas compressor
      enum class GasCompressorInitialValues : size_t
      {
        q, ///< Initial mass flow from bus 1 to bus 2 [kg/s]; defaults to zero
      };

      /**
       * @brief Contains modeling data for a GasCompressor
       *
       * @tparam real_type  Real parameter data type
       * @tparam index_type Integer parameter data type
       */
      template <typename real_type, typename index_type>
      using GasCompressorData =
          ComponentData<real_type,
                        index_type,
                        GasCompressorParameters,
                        GasCompressorBuses,
                        GasCompressorSignalInputs,
                        GasCompressorSignalOutputs,
                        GasCompressorMonitorableVariables,
                        GasCompressorInitialValues>;

      /// Type of the manifest of the GasCompressor data
      using GasCompressorManifest = ComponentManifest<GasCompressorParameters,
                                                      GasCompressorBuses,
                                                      GasCompressorSignalInputs,
                                                      GasCompressorSignalOutputs,
                                                      GasCompressorMonitorableVariables,
                                                      GasCompressorInitialValues>;

      /// Units, symbols and descriptions of the GasCompressor data
      inline constexpr GasCompressorManifest GAS_COMPRESSOR_MANIFEST{
          .class_name     = "GasCompressor",
          .description    = "Ratio-controlled gas compressor between two gas buses",
          .parameters     = {},
          .buses          = {{
              {GasCompressorBuses::bus1, "Required suction bus"},
              {GasCompressorBuses::bus2, "Required discharge bus"},
          }},
          .inputs         = {},
          .outputs        = {},
          .monitors       = {{
              {GasCompressorMonitorableVariables::q, "kg/s", "Mass flow from bus 1 to bus 2"},
          }},
          .initial_values = {{
              {GasCompressorInitialValues::q, "kg/s", "Initial mass flow from bus 1 to bus 2, defaults to zero"},
          }},
      };

      static_assert(GAS_COMPRESSOR_MANIFEST.complete());
    } // namespace Gas
  } // namespace PhasorDynamics
} // namespace GridKit
