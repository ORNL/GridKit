/**
 * @file TransformerData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for EMT transformers.
 */

#pragma once

#include <cstddef>
#include <tuple>

#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Buses of a `Transformer`, each of size 3
    enum class TransformerBuses : size_t
    {
      bus1, ///< Bus at terminal 1
      bus2, ///< Bus at terminal 2
    };

    /// Outputs of a `Transformer`, each of size 3 and in per unit
    enum class TransformerOutputs : size_t
    {
      e1,  ///< Node 1 voltage
      e2,  ///< Node 2 voltage
      im1, ///< Node 1 magnetizing current
      im2, ///< Node 2 magnetizing current
      iw1, ///< Winding 1 current
      iw2, ///< Winding 2 current
    };

    /// Parameters of a `Transformer`
    enum class TransformerParameters : size_t
    {
      N,     ///< Number of phases
      S,     ///< Rated three-phase apparent power [VA]
      V1,    ///< Rated line-to-line RMS voltage of winding 1 [V]
      V2,    ///< Rated line-to-line RMS voltage of winding 2 [V]
      f,     ///< Rated frequency [Hz]
      P1,    ///< Terminal 1 connection map, 3 by 3
      P2,    ///< Terminal 2 connection map, 3 by 3
      tap,   ///< Off-nominal ratio on winding 1 [p.u.]
      R,     ///< Short-circuit resistance [p.u.]
      X,     ///< Short-circuit reactance [p.u.]
      I0,    ///< No-load current at rated voltage [p.u.]
      P0,    ///< No-load loss at rated voltage [W]
      knee,  ///< Knee flux linkage [p.u.]
      Lsat,  ///< Terminal saturation inductance [p.u.]
      split, ///< Winding 1 share of the magnetizing branch
    };

    /// Internal variables of a `Transformer`, each of size 3 and in per unit
    enum class TransformerInternalVariables : size_t
    {
      i12,  ///< Series leakage current from node 1 to node 2
      psi1, ///< Node 1 magnetizing flux linkage
      psi2, ///< Node 2 magnetizing flux linkage
    };

    enum class TransformerInitialValues : size_t
    {
      i1,
      i2,
      e1,
      e2,
      im1,
      im2,
      iw1,
      iw2,
    };

    /// Data of a `Transformer`
    template <typename RealT, typename IdxT>
    struct TransformerData
    {
      using InitialValues = TransformerInitialValues;
      std::map<InitialValues, InitialValue<RealT>> initial_values;

      using Parameters = TransformerParameters;

      IdxT          N{3};
      RealT         S{ZERO<RealT>};
      RealT         V1{ZERO<RealT>};
      RealT         V2{ZERO<RealT>};
      RealT         f{ZERO<RealT>};
      Matrix<RealT> P1;
      Matrix<RealT> P2;
      RealT         tap{ONE<RealT>};
      RealT         R{ZERO<RealT>};
      RealT         X{ZERO<RealT>};
      RealT         I0{ZERO<RealT>};
      RealT         P0{ZERO<RealT>};
      RealT         knee{1.2};
      RealT         Lsat{ZERO<RealT>}; ///< Zero selects 2 X
      RealT         split{HALF<RealT>};

      static constexpr std::tuple PARAMETERS{Parameter{Parameters::N, &TransformerData::N},
                                             Parameter{Parameters::S, &TransformerData::S},
                                             Parameter{Parameters::V1, &TransformerData::V1},
                                             Parameter{Parameters::V2, &TransformerData::V2},
                                             Parameter{Parameters::f, &TransformerData::f},
                                             Parameter{Parameters::P1, &TransformerData::P1},
                                             Parameter{Parameters::P2, &TransformerData::P2},
                                             Parameter{Parameters::tap, &TransformerData::tap},
                                             Parameter{Parameters::R, &TransformerData::R},
                                             Parameter{Parameters::X, &TransformerData::X},
                                             Parameter{Parameters::I0, &TransformerData::I0},
                                             Parameter{Parameters::P0, &TransformerData::P0},
                                             Parameter{Parameters::knee, &TransformerData::knee},
                                             Parameter{Parameters::Lsat, &TransformerData::Lsat},
                                             Parameter{Parameters::split, &TransformerData::split}};
    };

    /// Type of the manifest of a `Transformer`
    using TransformerManifest = ComponentManifest<TransformerParameters, TransformerBuses, Utilities::EmptyEnum, TransformerOutputs, TransformerInternalVariables, TransformerInitialValues>;

    /// Units, symbols and descriptions of a `Transformer`
    inline constexpr TransformerManifest TRANSFORMER_MANIFEST{
        .class_name     = "Transformer",
        .description    = "Three-phase bank of two-winding transformers with a saturable pi core",
        .parameters     = {{
            {TransformerParameters::N, "-", "N", "Number of phases"},
            {TransformerParameters::S, "VA", "S_\\mathrm{b}", "Rated three-phase apparent power"},
            {TransformerParameters::V1, "V", "V_1", "Rated line-to-line RMS voltage of winding 1"},
            {TransformerParameters::V2, "V", "V_2", "Rated line-to-line RMS voltage of winding 2"},
            {TransformerParameters::f, "Hz", "f_\\mathrm{b}", "Rated frequency"},
            {TransformerParameters::P1, "-", "\\mathbf{P}_1", "Terminal 1 connection map"},
            {TransformerParameters::P2, "-", "\\mathbf{P}_2", "Terminal 2 connection map"},
            {TransformerParameters::tap, "p.u.", "\\tau", "Off-nominal ratio on winding 1"},
            {TransformerParameters::R, "p.u.", "R", "Short-circuit resistance"},
            {TransformerParameters::X, "p.u.", "X", "Short-circuit reactance"},
            {TransformerParameters::I0, "p.u.", "I_0", "No-load current at rated voltage"},
            {TransformerParameters::P0, "W", "P_0", "No-load loss at rated voltage"},
            {TransformerParameters::knee, "p.u.", "\\psi_\\mathrm{K}", "Knee flux linkage"},
            {TransformerParameters::Lsat, "p.u.", "L_\\mathrm{sat}", "Terminal saturation inductance"},
            {TransformerParameters::split, "-", "\\beta", "Winding 1 share of the magnetizing branch"},
        }},
        .buses          = {{
            {TransformerBuses::bus1, "Bus at terminal 1"},
            {TransformerBuses::bus2, "Bus at terminal 2"},
        }},
        .inputs         = {},
        .outputs        = {{
            {TransformerOutputs::e1, "Node 1 voltage"},
            {TransformerOutputs::e2, "Node 2 voltage"},
            {TransformerOutputs::im1, "Node 1 magnetizing current"},
            {TransformerOutputs::im2, "Node 2 magnetizing current"},
            {TransformerOutputs::iw1, "Winding 1 current"},
            {TransformerOutputs::iw2, "Winding 2 current"},
        }},
        .variables      = {{
            {TransformerInternalVariables::i12, "p.u.", "Series leakage current from node 1 to node 2"},
            {TransformerInternalVariables::psi1, "p.u.", "Node 1 magnetizing flux linkage"},
            {TransformerInternalVariables::psi2, "p.u.", "Node 2 magnetizing flux linkage"},
        }},
        .initial_values = {{
            {TransformerInitialValues::i1, "A", "Current injection at bus 1"},
            {TransformerInitialValues::i2, "A", "Current injection at bus 2"},
            {TransformerInitialValues::e1, "p.u.", "Node voltage of winding 1"},
            {TransformerInitialValues::e2, "p.u.", "Node voltage of winding 2"},
            {TransformerInitialValues::im1, "p.u.", "Magnetizing current of winding 1"},
            {TransformerInitialValues::im2, "p.u.", "Magnetizing current of winding 2"},
            {TransformerInitialValues::iw1, "p.u.", "Current of winding 1"},
            {TransformerInitialValues::iw2, "p.u.", "Current of winding 2"},
        }},
    };

    static_assert(TRANSFORMER_MANIFEST.complete());
  } // namespace EMT
} // namespace GridKit
