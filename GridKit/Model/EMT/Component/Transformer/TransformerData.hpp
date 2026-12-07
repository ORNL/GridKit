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
      e1,  ///< \f$\mathbf{e}_1\f$ Node 1 voltage
      e2,  ///< \f$\mathbf{e}_2\f$ Node 2 voltage
      im1, ///< \f$\mathbf{i}_\mathrm{m1}\f$ Node 1 magnetizing current
      im2, ///< \f$\mathbf{i}_\mathrm{m2}\f$ Node 2 magnetizing current
      iw1, ///< \f$\mathbf{i}_\mathrm{w1}\f$ Winding 1 current
      iw2, ///< \f$\mathbf{i}_\mathrm{w2}\f$ Winding 2 current
    };

    /// Parameters of a `Transformer`
    enum class TransformerParameters : size_t
    {
      N,     ///< \f$N\f$ Number of phases
      S,     ///< \f$S_\mathrm{b}\f$ Rated three-phase apparent power [VA]
      V1,    ///< \f$V_1\f$ Rated line-to-line RMS voltage of winding 1 [V]
      V2,    ///< \f$V_2\f$ Rated line-to-line RMS voltage of winding 2 [V]
      f,     ///< \f$f_\mathrm{b}\f$ Rated frequency [Hz]
      P1,    ///< \f$\mathbf{P}_1\f$ Terminal 1 connection map, N by N
      P2,    ///< \f$\mathbf{P}_2\f$ Terminal 2 connection map, N by N
      tap,   ///< \f$\tau\f$ Off-nominal ratio on winding 1 [p.u.]
      R,     ///< \f$R\f$ Short-circuit resistance [p.u.]
      X,     ///< \f$X\f$ Short-circuit reactance [p.u.]
      I0,    ///< \f$I_0\f$ No-load current at rated voltage [p.u.]
      P0,    ///< \f$P_0\f$ No-load loss at rated voltage [W]
      knee,  ///< \f$\psi_\mathrm{K}\f$ Knee flux linkage [p.u.]
      Lsat,  ///< \f$L_\mathrm{sat}\f$ Terminal saturation inductance [p.u.]
      split, ///< \f$\beta\f$ Winding 1 share of the magnetizing branch
    };

    /// Internal variables of a `Transformer`, each of size 3 and in per unit
    enum class TransformerInternalVariables : size_t
    {
      i12,  ///< \f$\mathbf{i}_{12}\f$ Series leakage current from node 1 to node 2
      psi1, ///< \f$\boldsymbol{\psi}_1\f$ Node 1 magnetizing flux linkage
      psi2, ///< \f$\boldsymbol{\psi}_2\f$ Node 2 magnetizing flux linkage
    };

    /// Data of a `Transformer`
    template <typename RealT, typename IdxT>
    struct TransformerData
    {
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
    using TransformerManifest = ComponentManifest<TransformerParameters, TransformerBuses, Utilities::EmptyEnum, TransformerOutputs, TransformerInternalVariables>;

    /// Units, symbols and descriptions of a `Transformer`
    inline constexpr TransformerManifest TRANSFORMER_MANIFEST{
        .class_name  = "Transformer",
        .description = "Three-phase bank of two-winding transformers with a saturable pi core",
        .parameters  = {{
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
        .buses       = {{
            {TransformerBuses::bus1, "Bus at terminal 1"},
            {TransformerBuses::bus2, "Bus at terminal 2"},
        }},
        .inputs      = {},
        .outputs     = {{
            {TransformerOutputs::e1, "Node 1 voltage"},
            {TransformerOutputs::e2, "Node 2 voltage"},
            {TransformerOutputs::im1, "Node 1 magnetizing current"},
            {TransformerOutputs::im2, "Node 2 magnetizing current"},
            {TransformerOutputs::iw1, "Winding 1 current"},
            {TransformerOutputs::iw2, "Winding 2 current"},
        }},
        .variables   = {{
            {TransformerInternalVariables::i12, "p.u.", "Series leakage current from node 1 to node 2"},
            {TransformerInternalVariables::psi1, "p.u.", "Node 1 magnetizing flux linkage"},
            {TransformerInternalVariables::psi2, "p.u.", "Node 2 magnetizing flux linkage"},
        }},
    };

    static_assert(TRANSFORMER_MANIFEST.complete());
  } // namespace EMT
} // namespace GridKit
