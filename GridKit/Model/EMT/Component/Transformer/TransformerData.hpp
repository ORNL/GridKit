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
    /// Buses of a `Transformer`, each with one phase per row of its connection map
    enum class TransformerBuses : size_t
    {
      bus1, ///< Bus at terminal 1
      bus2, ///< Bus at terminal 2
      bus3, ///< Bus at terminal 3, only with winding 3
    };

    /// Parameters of a `Transformer`
    enum class TransformerParameters : size_t
    {
      num_cores, ///< Number of cores
      S,         ///< Rated apparent power of the bank [VA]
      V1,        ///< Rated RMS voltage of winding 1 [V]
      V2,        ///< Rated RMS voltage of winding 2 [V]
      V3,        ///< Rated RMS voltage of winding 3 [V]
      f,         ///< Rated frequency [Hz]
      P1,        ///< Terminal 1 connection map
      P2,        ///< Terminal 2 connection map
      P3,        ///< Terminal 3 connection map
      tap,       ///< Off-nominal ratio on winding 1 [p.u.]
      R,         ///< Short-circuit resistance of windings 1 and 2 [p.u.]
      R13,       ///< Short-circuit resistance of windings 1 and 3 [p.u.]
      R23,       ///< Short-circuit resistance of windings 2 and 3 [p.u.]
      X,         ///< Short-circuit reactance of windings 1 and 2 [p.u.]
      X13,       ///< Short-circuit reactance of windings 1 and 3 [p.u.]
      X23,       ///< Short-circuit reactance of windings 2 and 3 [p.u.]
      I0,        ///< No-load current at rated voltage [p.u.]
      P0,        ///< No-load loss at rated voltage [W]
      knee,      ///< Knee flux linkage [p.u.]
      Lsat,      ///< Terminal saturation inductance [p.u.]
      split,     ///< Winding 1 share of the magnetizing branch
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
      i13,  ///< Series current from node 1 to node 3 on the transformer base [p.u.]
      psi3, ///< Magnetizing flux linkage of node 3 [p.u.]
      e3,   ///< Voltage of node 3 [p.u.]
      im3,  ///< Magnetizing current of node 3 on the system base [p.u.]
      iw3,  ///< Current of winding 3 on the system base [p.u.]
    };

    /// Initial values of a `Transformer`
    enum class TransformerInitialValues : size_t
    {
      i12, ///< Series current from node 1 to node 2 on the transformer base
      i13, ///< Series current from node 1 to node 3 on the transformer base [p.u.]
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
        .description    = "Bank of two- or three-winding transformers with a saturable pi core",
        .parameters     = {{
            {TransformerParameters::num_cores, "-", "N", "Number of cores"},
            {TransformerParameters::S, "VA", "S_\\mathrm{b}", "Rated apparent power of the bank"},
            {TransformerParameters::V1, "V", "V_1", "Rated RMS voltage of winding 1"},
            {TransformerParameters::V2, "V", "V_2", "Rated RMS voltage of winding 2"},
            {TransformerParameters::V3, "V", "V_3", "Rated RMS voltage of winding 3"},
            {TransformerParameters::f, "Hz", "f_\\mathrm{b}", "Rated frequency"},
            {TransformerParameters::P1, "-", "\\mathbf{P}_1", "Connection map of terminal 1"},
            {TransformerParameters::P2, "-", "\\mathbf{P}_2", "Connection map of terminal 2"},
            {TransformerParameters::P3, "-", "\\mathbf{P}_3", "Connection map of terminal 3"},
            {TransformerParameters::tap, "p.u.", "\\tau", "Off-nominal ratio on winding 1"},
            {TransformerParameters::R, "p.u.", "R", "Short-circuit resistance"},
            {TransformerParameters::R13, "p.u.", "R_{13}", "Short-circuit resistance of windings 1 and 3"},
            {TransformerParameters::R23, "p.u.", "R_{23}", "Short-circuit resistance of windings 2 and 3"},
            {TransformerParameters::X, "p.u.", "X", "Short-circuit reactance"},
            {TransformerParameters::X13, "p.u.", "X_{13}", "Short-circuit reactance of windings 1 and 3"},
            {TransformerParameters::X23, "p.u.", "X_{23}", "Short-circuit reactance of windings 2 and 3"},
            {TransformerParameters::I0, "p.u.", "I_0", "No-load current at rated voltage"},
            {TransformerParameters::P0, "W", "P_0", "No-load loss at rated voltage"},
            {TransformerParameters::knee, "p.u.", "\\psi_\\mathrm{K}", "Knee flux linkage"},
            {TransformerParameters::Lsat, "p.u.", "L_\\mathrm{sat}", "Saturated magnetizing inductance"},
            {TransformerParameters::split, "-", "\\beta", "Winding 1 share of the magnetizing branch"},
        }},
        .buses          = {{
            {TransformerBuses::bus1, "Bus at terminal 1"},
            {TransformerBuses::bus2, "Bus at terminal 2"},
            {TransformerBuses::bus3, "Bus at terminal 3, only with winding 3"},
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
            {TransformerMonitorableVariables::i13, "p.u.", "Series current from node 1 to node 3 on the transformer base"},
            {TransformerMonitorableVariables::psi3, "p.u.", "Magnetizing flux linkage of node 3"},
            {TransformerMonitorableVariables::e3, "p.u.", "Voltage of node 3"},
            {TransformerMonitorableVariables::im3, "p.u.", "Magnetizing current of node 3 on the system base"},
            {TransformerMonitorableVariables::iw3, "p.u.", "Current of winding 3 on the system base"},
        }},
        .initial_values = {{
            {TransformerInitialValues::i12, "p.u.", "Series current from node 1 to node 2 on the transformer base"},
            {TransformerInitialValues::i13, "p.u.", "Series current from node 1 to node 3 on the transformer base", false},
        }},
    };

    static_assert(TRANSFORMER_MANIFEST.complete());
  } // namespace EMT
} // namespace GridKit
