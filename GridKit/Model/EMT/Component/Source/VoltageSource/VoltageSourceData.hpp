/**
 * @file VoltageSourceData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for EMT voltage sources.
 */

#pragma once

#include <cstddef>
#include <tuple>
#include <vector>

#include <GridKit/Model/EMT/ComponentData.hpp>
#include <GridKit/Model/EMT/Operators/Rational/VectorFit/VectorFitData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Buses of a `VoltageSource`
    enum class VoltageSourceBuses : size_t
    {
      bus, ///< Bus of the source
    };

    /// Parameters of a `VoltageSource`
    enum class VoltageSourceParameters : size_t
    {
      N,     ///< Number of phases
      E,     ///< RMS source voltages [V]
      phi,   ///< Source phase offsets [rad]
      omega, ///< Source angular frequency [rad/s]
      Y,     ///< Terminal admittance matrix with one row and column per phase
    };

    /// Monitorable variables of a `VoltageSource`
    enum class VoltageSourceMonitorableVariables : size_t
    {
      u, ///< Branch voltage e - v [V]
      i, ///< Current injection into the bus [A]
    };

    /// Initial values of a `VoltageSource`
    enum class VoltageSourceInitialValues : size_t
    {
      i, ///< Current injection into the bus
    };

    /// Data of a `VoltageSource`
    template <typename RealT, typename IdxT>
    struct VoltageSourceData
    {
      using Parameters    = VoltageSourceParameters;
      using InitialValues = VoltageSourceInitialValues;

      IdxT                       N{0};
      std::vector<RealT>         E;
      std::vector<RealT>         phi;
      RealT                      omega{ZERO<RealT>};
      VectorFitData<RealT, IdxT> Y;

      std::map<InitialValues, InitialValue<RealT>> initial_values;

      void validateInitialValues(const decltype(initial_values)& values) const
      {
        requireInitialValue(values, InitialValues::i, N);
      }

      static constexpr std::tuple PARAMETERS{Parameter{Parameters::N, &VoltageSourceData::N},
                                             Parameter{Parameters::E, &VoltageSourceData::E},
                                             Parameter{Parameters::phi, &VoltageSourceData::phi},
                                             Parameter{Parameters::omega, &VoltageSourceData::omega},
                                             Parameter{Parameters::Y, &VoltageSourceData::Y}};
    };

    /// Type of the manifest of a `VoltageSource`
    using VoltageSourceManifest = ComponentManifest<VoltageSourceParameters, VoltageSourceBuses, Utilities::EmptyEnum, Utilities::EmptyEnum, VoltageSourceMonitorableVariables, VoltageSourceInitialValues>;

    /// Units, symbols and descriptions of a `VoltageSource`
    inline constexpr VoltageSourceManifest VOLTAGESOURCE_MANIFEST{
        .class_name     = "VoltageSource",
        .description    = "Polyphase sinusoidal source behind its terminal admittance",
        .parameters     = {{
            {VoltageSourceParameters::N, "-", "N", "Number of phases"},
            {VoltageSourceParameters::E, "V", "\\mathbf{E}", "RMS source voltages"},
            {VoltageSourceParameters::phi, "rad", "\\boldsymbol{\\phi}", "Source phase offsets"},
            {VoltageSourceParameters::omega, "rad/s", "\\omega", "Source angular frequency"},
            {VoltageSourceParameters::Y, "S", "\\mathbf{y}", "Terminal admittance matrix with one row and column per phase"},
        }},
        .buses          = {{
            {VoltageSourceBuses::bus, "Bus of the source"},
        }},
        .inputs         = {},
        .outputs        = {},
        .monitors       = {{
            {VoltageSourceMonitorableVariables::u, "V", "Branch voltage e - v"},
            {VoltageSourceMonitorableVariables::i, "A", "Current injection into the bus"},
        }},
        .initial_values = {{
            {VoltageSourceInitialValues::i, "A", "Current injection into the bus"},
        }},
    };

    static_assert(VOLTAGESOURCE_MANIFEST.complete());
  } // namespace EMT
} // namespace GridKit
