/**
 * @file GasLoadData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for gas turbine loads.
 */
#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Gas
    {
      /// Parameters for a gas load
      enum class GasLoadParameters : size_t
      {
        H, ///< \f$H\f$ Turbine heat rate per MWh of shaft work [MMBtu/MWh]
      };

      /// Buses for a gas load
      enum class GasLoadBuses : size_t
      {
        bus, ///< Required gas-bus terminal
      };

      /// Signal inputs supported for a gas load
      enum class GasLoadSignalInputs : size_t
      {
        pmech, ///< Mechanical power on system base [p.u.]
        qfuel, ///< Turbine fuel mass flow [kg/s]
      };

      /// Signal outputs supported for a gas load
      enum class GasLoadSignalOutputs : size_t
      {
        pgas, ///< Absolute gas-bus pressure [Pa]
      };

      /// Variables able to be monitored for a gas load
      enum class GasLoadMonitorableVariables : size_t
      {
        q, ///< Terminal mass flow entering the bus [kg/s]
      };

      /// Initial values for a gas load
      enum class GasLoadInitialValues : size_t
      {
      };

      /**
       * @brief Contains modeling data for a GasLoad
       *
       * @tparam real_type  Real parameter data type
       * @tparam index_type Integer parameter data type
       */
      template <typename real_type, typename index_type>
      using GasLoadData =
          ComponentData<real_type,
                        index_type,
                        GasLoadParameters,
                        GasLoadBuses,
                        GasLoadSignalInputs,
                        GasLoadSignalOutputs,
                        GasLoadMonitorableVariables,
                        GasLoadInitialValues>;

      /// Type of the manifest of the GasLoad data
      using GasLoadManifest = ComponentManifest<GasLoadParameters,
                                                GasLoadBuses,
                                                GasLoadSignalInputs,
                                                GasLoadSignalOutputs,
                                                GasLoadMonitorableVariables,
                                                GasLoadInitialValues>;

      /// Units, symbols and descriptions of the GasLoad data
      inline constexpr GasLoadManifest GAS_LOAD_MANIFEST{
          .class_name     = "GasLoad",
          .description    = "Turbine fuel withdrawal from a gas bus",
          .parameters     = {{
              {GasLoadParameters::H, "MMBtu/MWh", "H", "Turbine heat rate per MWh of shaft work"},
          }},
          .buses          = {{
              {GasLoadBuses::bus, "Required gas-bus terminal"},
          }},
          .inputs         = {{
              {GasLoadSignalInputs::pmech, "Mechanical power on system base"},
              {GasLoadSignalInputs::qfuel, "Turbine fuel mass flow [kg/s]"},
          }},
          .outputs        = {{
              {GasLoadSignalOutputs::pgas, "Absolute gas-bus pressure [Pa]"},
          }},
          .monitors       = {{
              {GasLoadMonitorableVariables::q, "kg/s", "Terminal mass flow entering the bus"},
          }},
          .initial_values = {},
      };

      static_assert(GAS_LOAD_MANIFEST.complete());
    } // namespace Gas
  } // namespace PhasorDynamics
} // namespace GridKit
