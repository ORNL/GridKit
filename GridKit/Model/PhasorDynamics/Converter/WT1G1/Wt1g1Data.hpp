/**
 * @file Wt1g1Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the WT1G1 induction generator model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Parameter keys for the WT1G1 induction generator model.
      enum class Wt1g1Parameters : size_t
      {
        mva,  ///< \f$S^\mathrm{base}\f$ Component power base
        Tpo,  ///< \f$T'\f$ Transient rotor time constant
        Tppo, ///< \f$T''\f$ Sub-transient rotor time constant
        Ls,   ///< \f$X\f$ Synchronous reactance
        Lp,   ///< \f$X'\f$ Transient reactance
        Lpp,  ///< \f$X''\f$ Sub-transient reactance
        Ll,   ///< \f$X_\ell\f$ Stator leakage reactance
        E1,   ///< \f$E_1\f$ First saturation voltage
        SE1,  ///< \f$S_E(E_1)\f$ Saturation factor at the first voltage
        E2,   ///< \f$E_2\f$ Second saturation voltage
        SE2,  ///< \f$S_E(E_2)\f$ Saturation factor at the second voltage
      };

      /// Buses for the WT1G1 induction generator model.
      enum class Wt1g1Buses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the WT1G1 induction generator model.
      enum class Wt1g1SignalInputs : size_t
      {
        speed, ///< Optional generator speed deviation signal ID
      };

      /// Signal outputs for the WT1G1 induction generator model.
      enum class Wt1g1SignalOutputs : size_t
      {
        ir,      ///< Optional terminal current, real component signal ID
        ii,      ///< Optional terminal current, imaginary component signal ID
        pbranch, ///< Optional active power into the bus signal ID
        qbranch, ///< Optional reactive power into the bus signal ID
      };

      /// Variables available through the monitor interface.
      enum class Wt1g1MonitorableVariables : size_t
      {
        ir, ///< Terminal current, real component (system base)
        ii, ///< Terminal current, imaginary component (system base)
        p,  ///< Active power into the bus (system base)
        q,  ///< Reactive power into the bus (system base)
      };

      /// Initial values for the WT1G1 induction generator model.
      enum class Wt1g1InitialValues : size_t
      {
        ir,         ///< Initial real terminal current into the bus on system base
        ii,         ///< Initial imaginary terminal current into the bus on system base
        in_service, ///< Initial service status
        pbranch,    ///< Active power into the bus
        qbranch,    ///< Reactive power into the bus
        speed,      ///< Generator speed deviation
        bsh,        ///< Shunt susceptance on component base
      };

      /**
       * @brief Model data for WT1G1: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Wt1g1
       */
      template <typename real_type, typename index_type>
      using Wt1g1Data =
          ComponentData<real_type,
                        index_type,
                        Wt1g1Parameters,
                        Wt1g1Buses,
                        Wt1g1SignalInputs,
                        Wt1g1SignalOutputs,
                        Wt1g1MonitorableVariables,
                        Wt1g1InitialValues>;

      /// Type of the manifest of the WT1G1 data
      using Wt1g1Manifest = ComponentManifest<Wt1g1Parameters,
                                              Wt1g1Buses,
                                              Wt1g1SignalInputs,
                                              Wt1g1SignalOutputs,
                                              Wt1g1MonitorableVariables,
                                              Wt1g1InitialValues>;

      /// Units, symbols and descriptions of the WT1G1 data
      inline constexpr Wt1g1Manifest WT1G1_MANIFEST{
          .class_name     = "Wt1g1",
          .description    = "Single- or double-cage induction generator model with rotor flux transients",
          .parameters     = {{
              {Wt1g1Parameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {Wt1g1Parameters::Tpo, "s", "T'", "Transient rotor time constant"},
              {Wt1g1Parameters::Tppo, "s", "T''", "Sub-transient rotor time constant"},
              {Wt1g1Parameters::Ls, "p.u.", "X", "Synchronous reactance"},
              {Wt1g1Parameters::Lp, "p.u.", "X'", "Transient reactance"},
              {Wt1g1Parameters::Lpp, "p.u.", "X''", "Sub-transient reactance"},
              {Wt1g1Parameters::Ll, "p.u.", "X_\\ell", "Stator leakage reactance"},
              {Wt1g1Parameters::E1, "p.u.", "E_1", "First saturation voltage"},
              {Wt1g1Parameters::SE1, "p.u.", "S_E(E_1)", "Saturation factor at the first voltage"},
              {Wt1g1Parameters::E2, "p.u.", "E_2", "Second saturation voltage"},
              {Wt1g1Parameters::SE2, "p.u.", "S_E(E_2)", "Saturation factor at the second voltage"},
          }},
          .buses          = {{
              {Wt1g1Buses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Wt1g1SignalInputs::speed, "Generator speed deviation"},
          }},
          .outputs        = {{
              {Wt1g1SignalOutputs::ir, "Terminal current, real component"},
              {Wt1g1SignalOutputs::ii, "Terminal current, imaginary component"},
              {Wt1g1SignalOutputs::pbranch, "Active power into the bus"},
              {Wt1g1SignalOutputs::qbranch, "Reactive power into the bus"},
          }},
          .monitors       = {{
              {Wt1g1MonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
              {Wt1g1MonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
              {Wt1g1MonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
              {Wt1g1MonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
          }},
          .initial_values = {{
              {Wt1g1InitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
              {Wt1g1InitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
              {Wt1g1InitialValues::in_service, "boolean", "Initial service status"},
              {Wt1g1InitialValues::pbranch, "p.u.", "Active power into the bus"},
              {Wt1g1InitialValues::qbranch, "p.u.", "Reactive power into the bus"},
              {Wt1g1InitialValues::speed, "p.u.", "Generator speed deviation"},
              {Wt1g1InitialValues::bsh, "p.u.", "Shunt susceptance on component base"},
          }},
      };

      static_assert(WT1G1_MANIFEST.complete());
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
