/**
 * @file TransformerData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for EMT transformers.
 */

#pragma once

#include <cstddef>

#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Parameters of a `Transformer`
    enum class TransformerParameters : size_t
    {
      S,     ///< Rated three-phase apparent power [VA]
      V1,    ///< Rated line-to-line RMS voltage of winding 1 [V]
      V2,    ///< Rated line-to-line RMS voltage of winding 2 [V]
      f,     ///< Rated frequency [Hz]
      P1,    ///< Connection map of terminal 1, 3 by 3
      P2,    ///< Connection map of terminal 2, 3 by 3
      tap,   ///< Off-nominal ratio on winding 1 [p.u.]
      R,     ///< Short-circuit resistance [p.u.]
      X,     ///< Short-circuit reactance [p.u.]
      I0,    ///< No-load current at rated voltage [p.u.]
      P0,    ///< No-load loss at rated voltage [W]
      knee,  ///< Knee flux linkage [p.u.]
      Lsat,  ///< Saturated magnetizing inductance [p.u.]
      split, ///< Winding 1 share of the magnetizing branch
    };

    /// Buses of a `Transformer`
    enum class TransformerBuses : size_t
    {
      bus1, ///< Bus at terminal 1, phases a, b and c
      bus2, ///< Bus at terminal 2, phases a, b and c
    };

    /// Signal inputs of a `Transformer`
    enum class TransformerSignalInputs : size_t
    {
    };

    /// Signal outputs of a `Transformer`
    enum class TransformerSignalOutputs : size_t
    {
    };

    /// Monitorable variables of a `Transformer`, by phase
    enum class TransformerMonitorableVariables : size_t
    {
      i12,  ///< Series current from node 1 to node 2 on the transformer base [p.u.]
      psi1, ///< Magnetizing flux linkage of node 1 [p.u.]
      psi2, ///< Magnetizing flux linkage of node 2 [p.u.]
      e1,   ///< Voltage of node 1 [p.u.]
      e2,   ///< Voltage of node 2 [p.u.]
      im1,  ///< Magnetizing current of node 1 on the system base [p.u.]
      im2,  ///< Magnetizing current of node 2 on the system base [p.u.]
      iw1,  ///< Current of winding 1 on the system base [p.u.]
      iw2,  ///< Current of winding 2 on the system base [p.u.]
    };

    /// Initial values of a `Transformer`
    enum class TransformerInitialValues : size_t
    {
      i12, ///< Series current from node 1 to node 2 on the transformer base
    };

    /// Contains modeling data for a `Transformer`
    template <typename real_type, typename index_type>
    using TransformerData =
        ComponentData<real_type,
                      index_type,
                      TransformerParameters,
                      TransformerBuses,
                      TransformerSignalInputs,
                      TransformerSignalOutputs,
                      TransformerMonitorableVariables,
                      TransformerInitialValues>;

    /// Type of the manifest of a `Transformer`
    using TransformerManifest = ComponentManifest<TransformerParameters,
                                                  TransformerBuses,
                                                  TransformerSignalInputs,
                                                  TransformerSignalOutputs,
                                                  TransformerMonitorableVariables,
                                                  TransformerInitialValues>;

    /// Units, symbols and descriptions of a `Transformer`
    inline constexpr TransformerManifest TRANSFORMER_MANIFEST{
        .class_name     = "Transformer",
        .description    = "Three-phase bank of two-winding transformers with a saturable pi core",
        .parameters     = {{
            {TransformerParameters::S, "VA", "S_\\mathrm{b}", "Rated three-phase apparent power"},
            {TransformerParameters::V1, "V", "V_1", "Rated line-to-line RMS voltage of winding 1"},
            {TransformerParameters::V2, "V", "V_2", "Rated line-to-line RMS voltage of winding 2"},
            {TransformerParameters::f, "Hz", "f_\\mathrm{b}", "Rated frequency"},
            {TransformerParameters::P1, "-", "\\mathbf{P}_1", "Connection map of terminal 1"},
            {TransformerParameters::P2, "-", "\\mathbf{P}_2", "Connection map of terminal 2"},
            {TransformerParameters::tap, "p.u.", "\\tau", "Off-nominal ratio on winding 1"},
            {TransformerParameters::R, "p.u.", "R", "Short-circuit resistance"},
            {TransformerParameters::X, "p.u.", "X", "Short-circuit reactance"},
            {TransformerParameters::I0, "p.u.", "I_0", "No-load current at rated voltage"},
            {TransformerParameters::P0, "W", "P_0", "No-load loss at rated voltage"},
            {TransformerParameters::knee, "p.u.", "\\psi_\\mathrm{K}", "Knee flux linkage"},
            {TransformerParameters::Lsat, "p.u.", "L_\\mathrm{sat}", "Saturated magnetizing inductance"},
            {TransformerParameters::split, "-", "\\beta", "Winding 1 share of the magnetizing branch"},
        }},
        .buses          = {{
            {TransformerBuses::bus1, "Bus at terminal 1, phases a, b and c"},
            {TransformerBuses::bus2, "Bus at terminal 2, phases a, b and c"},
        }},
        .inputs         = {},
        .outputs        = {},
        .monitors       = {{
            {TransformerMonitorableVariables::i12, "p.u.", "Series current from node 1 to node 2 on the transformer base"},
            {TransformerMonitorableVariables::psi1, "p.u.", "Magnetizing flux linkage of node 1"},
            {TransformerMonitorableVariables::psi2, "p.u.", "Magnetizing flux linkage of node 2"},
            {TransformerMonitorableVariables::e1, "p.u.", "Voltage of node 1"},
            {TransformerMonitorableVariables::e2, "p.u.", "Voltage of node 2"},
            {TransformerMonitorableVariables::im1, "p.u.", "Magnetizing current of node 1 on the system base"},
            {TransformerMonitorableVariables::im2, "p.u.", "Magnetizing current of node 2 on the system base"},
            {TransformerMonitorableVariables::iw1, "p.u.", "Current of winding 1 on the system base"},
            {TransformerMonitorableVariables::iw2, "p.u.", "Current of winding 2 on the system base"},
        }},
        .initial_values = {{
            {TransformerInitialValues::i12, "p.u.", "Series current from node 1 to node 2 on the transformer base"},
        }},
    };

    static_assert(TRANSFORMER_MANIFEST.complete() && TRANSFORMER_MANIFEST.signalsComplete());
  } // namespace EMT
} // namespace GridKit
