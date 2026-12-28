/**
 * @file LineDistributedData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for EMT distributed lines.
 */

#pragma once

#include <cstddef>

#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Parameters of a `LineDistributed`
    enum class LineDistributedParameters : size_t
    {
      num_phases,     ///< Number of phases
      num_conductors, ///< Number of conductors
      conductors,     ///< Phase of each conductor, from 1
      Yc,             ///< Characteristic admittance, one row and column per conductor
      tau,            ///< Travel time of each mode [s]
      H,              ///< Current propagation of each mode without its travel time, one row and column per conductor
    };

    /// Buses of a `LineDistributed`
    enum class LineDistributedBuses : size_t
    {
      bus1, ///< Bus at terminal 1
      bus2, ///< Bus at terminal 2
    };

    /// Signal inputs of a `LineDistributed`
    enum class LineDistributedSignalInputs : size_t
    {
    };

    /// Signal outputs of a `LineDistributed`
    enum class LineDistributedSignalOutputs : size_t
    {
    };

    /// Monitorable variables of a `LineDistributed`
    enum class LineDistributedMonitorableVariables : size_t
    {
      i_ref1, ///< Reflected current of each conductor at terminal 1 [A]
      i_ref2, ///< Reflected current of each conductor at terminal 2 [A]
      i_inc1, ///< Incident current of each conductor at terminal 1 [A]
      i_inc2, ///< Incident current of each conductor at terminal 2 [A]
    };

    /// Initial values of a `LineDistributed`
    enum class LineDistributedInitialValues : size_t
    {
      i_ref1, ///< Reflected current of each conductor at terminal 1
      i_ref2, ///< Reflected current of each conductor at terminal 2
    };

    /// Contains modeling data for a `LineDistributed`
    template <typename real_type, typename index_type>
    using LineDistributedData =
        ComponentData<real_type,
                      index_type,
                      LineDistributedParameters,
                      LineDistributedBuses,
                      LineDistributedSignalInputs,
                      LineDistributedSignalOutputs,
                      LineDistributedMonitorableVariables,
                      LineDistributedInitialValues>;

    /// Type of the manifest of a `LineDistributed`
    using LineDistributedManifest = ComponentManifest<LineDistributedParameters,
                                                      LineDistributedBuses,
                                                      LineDistributedSignalInputs,
                                                      LineDistributedSignalOutputs,
                                                      LineDistributedMonitorableVariables,
                                                      LineDistributedInitialValues>;

    /// Units, symbols and descriptions of a `LineDistributed`
    inline constexpr LineDistributedManifest LINEDISTRIBUTED_MANIFEST{
        .class_name     = "LineDistributed",
        .description    = "Polyphase distributed line",
        .parameters     = {{
            {LineDistributedParameters::num_phases, "-", "N", "Number of phases"},
            {LineDistributedParameters::num_conductors, "-", "K", "Number of conductors"},
            {LineDistributedParameters::conductors, "-", "\\mathbf{c}", "Phase of each conductor, from 1"},
            {LineDistributedParameters::Yc, "S", "\\mathbf{Y}^{\\mathrm{c}}", "Characteristic admittance, one row and column per conductor"},
            {LineDistributedParameters::tau, "s", "\\tau_m", "Travel time of each mode"},
            {LineDistributedParameters::H, "-", "\\mathbf{H}_m", "Current propagation of each mode without its travel time, one row and column per conductor"},
        }},
        .buses          = {{
            {LineDistributedBuses::bus1, "Bus at terminal 1"},
            {LineDistributedBuses::bus2, "Bus at terminal 2"},
        }},
        .inputs         = {},
        .outputs        = {},
        .monitors       = {{
            {LineDistributedMonitorableVariables::i_ref1, "A", "Reflected current of each conductor at terminal 1"},
            {LineDistributedMonitorableVariables::i_ref2, "A", "Reflected current of each conductor at terminal 2"},
            {LineDistributedMonitorableVariables::i_inc1, "A", "Incident current of each conductor at terminal 1"},
            {LineDistributedMonitorableVariables::i_inc2, "A", "Incident current of each conductor at terminal 2"},
        }},
        .initial_values = {{
            {LineDistributedInitialValues::i_ref1, "A", "Reflected current of each conductor at terminal 1"},
            {LineDistributedInitialValues::i_ref2, "A", "Reflected current of each conductor at terminal 2"},
        }},
    };

    static_assert(LINEDISTRIBUTED_MANIFEST.complete());
  } // namespace EMT
} // namespace GridKit
