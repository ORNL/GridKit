/**
 * @file FrequencySensorData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the frequency sensor.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Measurement
    {
      /// Parameter keys for the frequency sensor.
      enum class FrequencySensorParameters : size_t
      {
        T,    ///< \f$T\f$ Angle tracking time constant
        Vmin, ///< \f$V_\mathrm{min}\f$ Minimum measurable voltage
      };

      /// Buses for the frequency sensor.
      enum class FrequencySensorBuses : size_t
      {
        bus, ///< Measured bus ID
      };

      /// Signal inputs for the frequency sensor.
      enum class FrequencySensorSignalInputs : size_t
      {
      };

      /// Signal outputs for the frequency sensor.
      enum class FrequencySensorSignalOutputs : size_t
      {
        freq, ///< Optional absolute bus frequency signal ID
      };

      /// Variables available through the monitor interface.
      enum class FrequencySensorMonitorableVariables : size_t
      {
        freq, ///< Absolute bus frequency
      };

      /// Initial values for the frequency sensor.
      enum class FrequencySensorInitialValues : size_t
      {
        freq, ///< Absolute bus frequency
      };

      /**
       * @brief Model data for FrequencySensor: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see FrequencySensor
       */
      template <typename real_type, typename index_type>
      using FrequencySensorData =
          ComponentData<real_type,
                        index_type,
                        FrequencySensorParameters,
                        FrequencySensorBuses,
                        FrequencySensorSignalInputs,
                        FrequencySensorSignalOutputs,
                        FrequencySensorMonitorableVariables,
                        FrequencySensorInitialValues>;

      /// Type of the manifest of the FrequencySensor data
      using FrequencySensorManifest = ComponentManifest<FrequencySensorParameters,
                                                        FrequencySensorBuses,
                                                        FrequencySensorSignalInputs,
                                                        FrequencySensorSignalOutputs,
                                                        FrequencySensorMonitorableVariables,
                                                        FrequencySensorInitialValues>;

      /// Units, symbols and descriptions of the FrequencySensor data
      inline constexpr FrequencySensorManifest FREQUENCY_SENSOR_MANIFEST{
          .class_name     = "FrequencySensor",
          .description    = "Estimates absolute bus frequency from the voltage phasor using a first-order angle tracker",
          .parameters     = {{
              {FrequencySensorParameters::T, "s", "T", "Angle tracking time constant"},
              {FrequencySensorParameters::Vmin, "p.u.", "V_\\mathrm{min}", "Minimum measurable voltage"},
          }},
          .buses          = {{
              {FrequencySensorBuses::bus, "Measured bus"},
          }},
          .inputs         = {},
          .outputs        = {{
              {FrequencySensorSignalOutputs::freq, "Absolute bus frequency"},
          }},
          .monitors       = {{
              {FrequencySensorMonitorableVariables::freq, "p.u.", "Absolute bus frequency"},
          }},
          .initial_values = {{
              {FrequencySensorInitialValues::freq, "p.u.", "Absolute bus frequency"},
          }},
      };

      static_assert(FREQUENCY_SENSOR_MANIFEST.complete());
    } // namespace Measurement
  } // namespace PhasorDynamics
} // namespace GridKit
