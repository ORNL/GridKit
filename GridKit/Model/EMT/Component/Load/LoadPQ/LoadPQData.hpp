/**
 * @file LoadPQData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for EMT constant-power loads.
 */

#pragma once

#include <cstddef>
#include <tuple>

#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Buses of a `LoadPQ`
    enum class LoadPQBuses : size_t
    {
      bus, ///< Bus of the load, phases a, b and c
    };

    /// Parameters of a `LoadPQ`
    enum class LoadPQParameters : size_t
    {
      P,    ///< Active power of the three phases [W]
      Q,    ///< Reactive power of the three phases, positive for lagging current [var]
      Vmin, ///< Line-to-line RMS voltage below which the impedance is constant [V]
      Tv,   ///< Voltage measurement time constant [s]
    };

    /// Monitorable variables of a `LoadPQ`
    enum class LoadPQMonitorableVariables : size_t
    {
      i,   ///< Current into the bus [A]
      vms, ///< Measured square of the line-to-line RMS voltage [V^2]
    };

    /// Initial values of a `LoadPQ`
    enum class LoadPQInitialValues : size_t
    {
      i, ///< Current into the bus
    };

    /// Data of a `LoadPQ`
    template <typename RealT, typename IdxT>
    struct LoadPQData
    {
      using Parameters    = LoadPQParameters;
      using InitialValues = LoadPQInitialValues;

      static constexpr size_t PHASES{3};

      RealT P{ZERO<RealT>};
      RealT Q{ZERO<RealT>};
      RealT Vmin{ZERO<RealT>};
      RealT Tv{ZERO<RealT>};

      std::map<InitialValues, InitialValue<RealT>> initial_values;

      void validateInitialValues(const decltype(initial_values)& values) const
      {
        requireInitialValue(values, InitialValues::i, PHASES);
      }

      static constexpr std::tuple PARAMETERS{Parameter{Parameters::P, &LoadPQData::P},
                                             Parameter{Parameters::Q, &LoadPQData::Q},
                                             Parameter{Parameters::Vmin, &LoadPQData::Vmin},
                                             Parameter{Parameters::Tv, &LoadPQData::Tv}};
    };

    /// Type of the manifest of a `LoadPQ`
    using LoadPQManifest = ComponentManifest<LoadPQParameters, LoadPQBuses, Utilities::EmptyEnum, Utilities::EmptyEnum, LoadPQMonitorableVariables, LoadPQInitialValues>;

    /// Units, symbols and descriptions of a `LoadPQ`
    inline constexpr LoadPQManifest LOADPQ_MANIFEST{
        .class_name     = "LoadPQ",
        .description    = "Three-phase constant-power load",
        .parameters     = {{
            {LoadPQParameters::P, "W", "P", "Active power of the three phases"},
            {LoadPQParameters::Q, "var", "Q", "Reactive power of the three phases, positive for lagging current"},
            {LoadPQParameters::Vmin, "V", "V^{\\min}", "Line-to-line RMS voltage below which the impedance is constant"},
            {LoadPQParameters::Tv, "s", "T_v", "Voltage measurement time constant"},
        }},
        .buses          = {{
            {LoadPQBuses::bus, "Bus of the load, phases a, b and c"},
        }},
        .inputs         = {},
        .outputs        = {},
        .monitors       = {{
            {LoadPQMonitorableVariables::i, "A", "Current into the bus"},
            {LoadPQMonitorableVariables::vms, "V^2", "Measured square of the line-to-line RMS voltage"},
        }},
        .initial_values = {{
            {LoadPQInitialValues::i, "A", "Current into the bus"},
        }},
    };

    static_assert(LOADPQ_MANIFEST.complete());
  } // namespace EMT
} // namespace GridKit
