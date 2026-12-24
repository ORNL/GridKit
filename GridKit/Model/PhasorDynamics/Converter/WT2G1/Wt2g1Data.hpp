/**
 * @file Wt2g1Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the WT2G1 induction generator model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Parameter keys for the WT2G1 induction generator model.
      enum class Wt2g1Parameters : size_t
      {
        mva,         ///< \f$S^\mathrm{base}\f$ Component power base
        Xa,          ///< \f$X_\mathrm{a}\f$ Stator leakage reactance
        Xm,          ///< \f$X_\mathrm{m}\f$ Magnetizing reactance
        X1,          ///< \f$X_1\f$ Rotor leakage reactance
        R_Rot_Mach,  ///< \f$R_\mathrm{mach}\f$ Rotor resistance
        R_Rot_Max,   ///< \f$R^{\max}\f$ Sum of rotor resistance and total external resistance
        E1,          ///< \f$E_1\f$ First saturation voltage
        SE1,         ///< \f$S_E(E_1)\f$ Saturation factor at the first voltage
        E2,          ///< \f$E_2\f$ Second saturation voltage
        SE2,         ///< \f$S_E(E_2)\f$ Saturation factor at the second voltage
        Power_Ref_1, ///< \f$P_{\mathrm{ref}1}\f$ Power at curve point 1
        Power_Ref_2, ///< \f$P_{\mathrm{ref}2}\f$ Power at curve point 2
        Power_Ref_3, ///< \f$P_{\mathrm{ref}3}\f$ Power at curve point 3
        Power_Ref_4, ///< \f$P_{\mathrm{ref}4}\f$ Power at curve point 4
        Power_Ref_5, ///< \f$P_{\mathrm{ref}5}\f$ Power at curve point 5
        Slip_1,      ///< \f$s_1\f$ Slip at curve point 1
        Slip_2,      ///< \f$s_2\f$ Slip at curve point 2
        Slip_3,      ///< \f$s_3\f$ Slip at curve point 3
        Slip_4,      ///< \f$s_4\f$ Slip at curve point 4
        Slip_5,      ///< \f$s_5\f$ Slip at curve point 5
      };

      /// Buses for the WT2G1 induction generator model.
      enum class Wt2g1Buses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the WT2G1 induction generator model.
      enum class Wt2g1SignalInputs : size_t
      {
        speed, ///< Optional generator speed deviation signal ID
        rext,  ///< Optional external rotor resistance signal ID
      };

      /// Signal outputs for the WT2G1 induction generator model.
      enum class Wt2g1SignalOutputs : size_t
      {
        ir,      ///< Optional terminal current, real component signal ID
        ii,      ///< Optional terminal current, imaginary component signal ID
        pbranch, ///< Optional active power into the bus signal ID
        qbranch, ///< Optional reactive power into the bus signal ID
      };

      /// Variables available through the monitor interface.
      enum class Wt2g1MonitorableVariables : size_t
      {
        ir, ///< Terminal current, real component (system base)
        ii, ///< Terminal current, imaginary component (system base)
        p,  ///< Active power into the bus (system base)
        q,  ///< Reactive power into the bus (system base)
      };

      /// Initial values for the WT2G1 induction generator model.
      enum class Wt2g1InitialValues : size_t
      {
        ir,         ///< Initial real terminal current into the bus on system base
        ii,         ///< Initial imaginary terminal current into the bus on system base
        in_service, ///< Initial service status
        pbranch,    ///< Active power into the bus
        qbranch,    ///< Reactive power into the bus
        speed,      ///< Generator speed deviation
        rext,       ///< External rotor resistance
        bsh,        ///< Shunt susceptance on component base
      };

      /**
       * @brief Model data for WT2G1: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Wt2g1
       */
      template <typename real_type, typename index_type>
      using Wt2g1Data =
          ComponentData<real_type,
                        index_type,
                        Wt2g1Parameters,
                        Wt2g1Buses,
                        Wt2g1SignalInputs,
                        Wt2g1SignalOutputs,
                        Wt2g1MonitorableVariables,
                        Wt2g1InitialValues>;

      /// Type of the manifest of the WT2G1 data
      using Wt2g1Manifest = ComponentManifest<Wt2g1Parameters,
                                              Wt2g1Buses,
                                              Wt2g1SignalInputs,
                                              Wt2g1SignalOutputs,
                                              Wt2g1MonitorableVariables,
                                              Wt2g1InitialValues>;

      /// Units, symbols and descriptions of the WT2G1 data
      inline constexpr Wt2g1Manifest WT2G1_MANIFEST{
          .class_name     = "Wt2g1",
          .description    = "Wound-rotor induction generator model with external rotor resistance",
          .parameters     = {{
              {Wt2g1Parameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {Wt2g1Parameters::Xa, "p.u.", "X_\\mathrm{a}", "Stator leakage reactance"},
              {Wt2g1Parameters::Xm, "p.u.", "X_\\mathrm{m}", "Magnetizing reactance"},
              {Wt2g1Parameters::X1, "p.u.", "X_1", "Rotor leakage reactance"},
              {Wt2g1Parameters::R_Rot_Mach, "p.u.", "R_\\mathrm{mach}", "Rotor resistance"},
              {Wt2g1Parameters::R_Rot_Max, "p.u.", "R^{\\max}", "Sum of rotor resistance and total external resistance"},
              {Wt2g1Parameters::E1, "p.u.", "E_1", "First saturation voltage"},
              {Wt2g1Parameters::SE1, "p.u.", "S_E(E_1)", "Saturation factor at the first voltage"},
              {Wt2g1Parameters::E2, "p.u.", "E_2", "Second saturation voltage"},
              {Wt2g1Parameters::SE2, "p.u.", "S_E(E_2)", "Saturation factor at the second voltage"},
              {Wt2g1Parameters::Power_Ref_1, "p.u.", "P_{\\mathrm{ref}1}", "Power at curve point 1"},
              {Wt2g1Parameters::Power_Ref_2, "p.u.", "P_{\\mathrm{ref}2}", "Power at curve point 2"},
              {Wt2g1Parameters::Power_Ref_3, "p.u.", "P_{\\mathrm{ref}3}", "Power at curve point 3"},
              {Wt2g1Parameters::Power_Ref_4, "p.u.", "P_{\\mathrm{ref}4}", "Power at curve point 4"},
              {Wt2g1Parameters::Power_Ref_5, "p.u.", "P_{\\mathrm{ref}5}", "Power at curve point 5"},
              {Wt2g1Parameters::Slip_1, "p.u.", "s_1", "Slip at curve point 1"},
              {Wt2g1Parameters::Slip_2, "p.u.", "s_2", "Slip at curve point 2"},
              {Wt2g1Parameters::Slip_3, "p.u.", "s_3", "Slip at curve point 3"},
              {Wt2g1Parameters::Slip_4, "p.u.", "s_4", "Slip at curve point 4"},
              {Wt2g1Parameters::Slip_5, "p.u.", "s_5", "Slip at curve point 5"},
          }},
          .buses          = {{
              {Wt2g1Buses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Wt2g1SignalInputs::speed, "Generator speed deviation"},
              {Wt2g1SignalInputs::rext, "External rotor resistance"},
          }},
          .outputs        = {{
              {Wt2g1SignalOutputs::ir, "Terminal current, real component"},
              {Wt2g1SignalOutputs::ii, "Terminal current, imaginary component"},
              {Wt2g1SignalOutputs::pbranch, "Active power into the bus"},
              {Wt2g1SignalOutputs::qbranch, "Reactive power into the bus"},
          }},
          .monitors       = {{
              {Wt2g1MonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
              {Wt2g1MonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
              {Wt2g1MonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
              {Wt2g1MonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
          }},
          .initial_values = {{
              {Wt2g1InitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
              {Wt2g1InitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
              {Wt2g1InitialValues::in_service, "boolean", "Initial service status"},
              {Wt2g1InitialValues::pbranch, "p.u.", "Active power into the bus"},
              {Wt2g1InitialValues::qbranch, "p.u.", "Reactive power into the bus"},
              {Wt2g1InitialValues::speed, "p.u.", "Generator speed deviation"},
              {Wt2g1InitialValues::rext, "p.u.", "External rotor resistance"},
              {Wt2g1InitialValues::bsh, "p.u.", "Shunt susceptance on component base"},
          }},
      };

      static_assert(WT2G1_MANIFEST.complete());
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
