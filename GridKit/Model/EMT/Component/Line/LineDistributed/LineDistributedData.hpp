/**
 * @file LineDistributedData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for EMT distributed lines.
 */

#pragma once

#include <cstddef>
#include <tuple>

#include <GridKit/Model/EMT/ComponentData.hpp>
#include <GridKit/Model/EMT/Operators/Rational/VectorFit/VectorFitData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Buses of a `LineDistributed`
    enum class LineDistributedBuses : size_t
    {
      bus1, ///< Bus at terminal 1
      bus2, ///< Bus at terminal 2
    };

    /// Parameters of a `LineDistributed`
    enum class LineDistributedParameters : size_t
    {
      N,          ///< Number of phases
      K,          ///< Number of conductors
      conductors, ///< Phase of each conductor, from 1
      Yc,         ///< Characteristic admittance per conductor pair [S]
      H,          ///< Modes of the current propagation
    };

    /// Monitorable variables of a `LineDistributed`
    enum class LineDistributedMonitorableVariables : size_t
    {
      i_ref1, ///< Reflected current at terminal 1 [A]
      i_ref2, ///< Reflected current at terminal 2 [A]
      i_inc1, ///< Incident current at terminal 1 [A]
      i_inc2, ///< Incident current at terminal 2 [A]
    };

    /// Initial values of a `LineDistributed`
    enum class LineDistributedInitialValues : size_t
    {
      i_ref1, ///< Reflected current at terminal 1
      i_ref2, ///< Reflected current at terminal 2
    };

    /// Parameters of one mode of the current propagation
    enum class PropagationModeParameters : size_t
    {
      tau, ///< Travel time [s]
      H,   ///< Transfer function between conductors, without the travel time
    };

    /// One mode of the current propagation, a transfer function with one travel time
    template <typename RealT, typename IdxT>
    struct PropagationModeData
    {
      using Parameters = PropagationModeParameters;

      RealT                      tau{ZERO<RealT>};
      VectorFitData<RealT, IdxT> H;

      static constexpr std::tuple PARAMETERS{Parameter{Parameters::tau, &PropagationModeData::tau},
                                             Parameter{Parameters::H, &PropagationModeData::H}};
    };

    /// Data of a `LineDistributed`
    template <typename RealT, typename IdxT>
    struct LineDistributedData
    {
      using Parameters    = LineDistributedParameters;
      using InitialValues = LineDistributedInitialValues;

      IdxT                                          N{0};
      IdxT                                          K{0};
      std::vector<IdxT>                             conductors;
      VectorFitData<RealT, IdxT>                    Yc;
      std::vector<PropagationModeData<RealT, IdxT>> H;

      std::map<InitialValues, InitialValue<RealT>> initial_values;

      void validateInitialValues(const decltype(initial_values)& values) const
      {
        requireInitialValue(values, InitialValues::i_ref1, K);
        requireInitialValue(values, InitialValues::i_ref2, K);
      }

      static constexpr std::tuple PARAMETERS{Parameter{Parameters::N, &LineDistributedData::N},
                                             Parameter{Parameters::K, &LineDistributedData::K},
                                             Parameter{Parameters::conductors, &LineDistributedData::conductors},
                                             Parameter{Parameters::Yc, &LineDistributedData::Yc},
                                             Parameter{Parameters::H, &LineDistributedData::H}};
    };

    /// Type of the manifest of a `LineDistributed`
    using LineDistributedManifest = ComponentManifest<LineDistributedParameters, LineDistributedBuses, Utilities::EmptyEnum, Utilities::EmptyEnum, LineDistributedMonitorableVariables, LineDistributedInitialValues>;

    /// Units, symbols and descriptions of a `LineDistributed`
    inline constexpr LineDistributedManifest LINEDISTRIBUTED_MANIFEST{
        .class_name     = "LineDistributed",
        .description    = "Polyphase distributed line",
        .parameters     = {{
            {LineDistributedParameters::N, "-", "N", "Number of phases"},
            {LineDistributedParameters::K, "-", "K", "Number of conductors"},
            {LineDistributedParameters::conductors, "-", "\\mathbf{c}", "Phase of each conductor, from 1"},
            {LineDistributedParameters::Yc, "S", "\\mathbf{Y}^{\\mathrm{c}}", "Characteristic admittance per conductor pair"},
            {LineDistributedParameters::H, "-", "\\mathbf{H}", "Modes of the current propagation"},
        }},
        .buses          = {{
            {LineDistributedBuses::bus1, "Bus at terminal 1"},
            {LineDistributedBuses::bus2, "Bus at terminal 2"},
        }},
        .inputs         = {},
        .outputs        = {},
        .monitors       = {{
            {LineDistributedMonitorableVariables::i_ref1, "A", "Reflected current at terminal 1"},
            {LineDistributedMonitorableVariables::i_ref2, "A", "Reflected current at terminal 2"},
            {LineDistributedMonitorableVariables::i_inc1, "A", "Incident current at terminal 1"},
            {LineDistributedMonitorableVariables::i_inc2, "A", "Incident current at terminal 2"},
        }},
        .initial_values = {{
            {LineDistributedInitialValues::i_ref1, "A", "Reflected current at terminal 1"},
            {LineDistributedInitialValues::i_ref2, "A", "Reflected current at terminal 2"},
        }},
    };

    static_assert(LINEDISTRIBUTED_MANIFEST.complete());
  } // namespace EMT
} // namespace GridKit
