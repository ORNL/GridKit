/**
 * @file Cimtr1Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the CIMTR1 induction generator model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Parameter keys for the CIMTR1 induction generator model.
      enum class Cimtr1Parameters : size_t
      {
        mva,    ///< \f$S^\mathrm{base}\f$ Component power base
        Tp,     ///< \f$T'\f$ Transient rotor time constant
        Tpp,    ///< \f$T''\f$ Sub-transient rotor time constant
        H,      ///< \f$H\f$ Inertia constant
        X,      ///< \f$X\f$ Synchronous reactance
        Xp,     ///< \f$X'\f$ Transient reactance
        Xpp,    ///< \f$X''\f$ Sub-transient reactance
        Xl,     ///< \f$X_\ell\f$ Stator leakage reactance
        E1,     ///< \f$E_1\f$ First saturation voltage
        SE1,    ///< \f$S_E(E_1)\f$ Saturation factor at the first voltage
        E2,     ///< \f$E_2\f$ Second saturation voltage
        SE2,    ///< \f$S_E(E_2)\f$ Saturation factor at the second voltage
        Switch, ///< \f$s\f$ Switch
        Ra,     ///< \f$R_\mathrm{a}\f$ Stator resistance
      };

      /// Buses for the CIMTR1 induction generator model.
      enum class Cimtr1Buses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the CIMTR1 induction generator model.
      enum class Cimtr1SignalInputs : size_t
      {
        pmech, ///< Optional mechanical power signal ID
      };

      /// Signal outputs for the CIMTR1 induction generator model.
      enum class Cimtr1SignalOutputs : size_t
      {
        speed,   ///< Optional machine speed deviation signal ID
        ir,      ///< Optional terminal current, real component signal ID
        ii,      ///< Optional terminal current, imaginary component signal ID
        pbranch, ///< Optional active power into the bus signal ID
        qbranch, ///< Optional reactive power into the bus signal ID
      };

      /// Variables available through the monitor interface.
      enum class Cimtr1MonitorableVariables : size_t
      {
        ir,    ///< Terminal current, real component (system base)
        ii,    ///< Terminal current, imaginary component (system base)
        p,     ///< Active power into the bus (system base)
        q,     ///< Reactive power into the bus (system base)
        speed, ///< Speed deviation
      };

      /// Initial values for the CIMTR1 induction generator model.
      enum class Cimtr1InitialValues : size_t
      {
        ir,         ///< Initial real terminal current into the bus on system base
        ii,         ///< Initial imaginary terminal current into the bus on system base
        in_service, ///< Initial service status
        speed,      ///< Machine speed deviation
        pbranch,    ///< Active power into the bus
        qbranch,    ///< Reactive power into the bus
        pmech,      ///< Mechanical power
        bsh,        ///< Shunt susceptance on component base
      };

      /**
       * @brief Model data for CIMTR1: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Cimtr1
       */
      template <typename real_type, typename index_type>
      using Cimtr1Data =
          ComponentData<real_type,
                        index_type,
                        Cimtr1Parameters,
                        Cimtr1Buses,
                        Cimtr1SignalInputs,
                        Cimtr1SignalOutputs,
                        Cimtr1MonitorableVariables,
                        Cimtr1InitialValues>;

      /// Type of the manifest of the CIMTR1 data
      using Cimtr1Manifest = ComponentManifest<Cimtr1Parameters,
                                               Cimtr1Buses,
                                               Cimtr1SignalInputs,
                                               Cimtr1SignalOutputs,
                                               Cimtr1MonitorableVariables,
                                               Cimtr1InitialValues>;

      /// Units, symbols and descriptions of the CIMTR1 data
      inline constexpr Cimtr1Manifest CIMTR1_MANIFEST{
          .class_name     = "Cimtr1",
          .description    = "Single- or double-cage induction generator model with stator resistance",
          .parameters     = {{
              {Cimtr1Parameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {Cimtr1Parameters::Tp, "s", "T'", "Transient rotor time constant"},
              {Cimtr1Parameters::Tpp, "s", "T''", "Sub-transient rotor time constant"},
              {Cimtr1Parameters::H, "s", "H", "Inertia constant"},
              {Cimtr1Parameters::X, "p.u.", "X", "Synchronous reactance"},
              {Cimtr1Parameters::Xp, "p.u.", "X'", "Transient reactance"},
              {Cimtr1Parameters::Xpp, "p.u.", "X''", "Sub-transient reactance"},
              {Cimtr1Parameters::Xl, "p.u.", "X_\\ell", "Stator leakage reactance"},
              {Cimtr1Parameters::E1, "p.u.", "E_1", "First saturation voltage"},
              {Cimtr1Parameters::SE1, "p.u.", "S_E(E_1)", "Saturation factor at the first voltage"},
              {Cimtr1Parameters::E2, "p.u.", "E_2", "Second saturation voltage"},
              {Cimtr1Parameters::SE2, "p.u.", "S_E(E_2)", "Saturation factor at the second voltage"},
              {Cimtr1Parameters::Switch, "integer", "s", "Switch"},
              {Cimtr1Parameters::Ra, "p.u.", "R_\\mathrm{a}", "Stator resistance"},
          }},
          .buses          = {{
              {Cimtr1Buses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Cimtr1SignalInputs::pmech, "Mechanical power, system base"},
          }},
          .outputs        = {{
              {Cimtr1SignalOutputs::speed, "Machine speed deviation"},
              {Cimtr1SignalOutputs::ir, "Terminal current, real component"},
              {Cimtr1SignalOutputs::ii, "Terminal current, imaginary component"},
              {Cimtr1SignalOutputs::pbranch, "Active power into the bus"},
              {Cimtr1SignalOutputs::qbranch, "Reactive power into the bus"},
          }},
          .monitors       = {{
              {Cimtr1MonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
              {Cimtr1MonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
              {Cimtr1MonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
              {Cimtr1MonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
              {Cimtr1MonitorableVariables::speed, "p.u.", "Speed deviation"},
          }},
          .initial_values = {{
              {Cimtr1InitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
              {Cimtr1InitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
              {Cimtr1InitialValues::in_service, "boolean", "Initial service status"},
              {Cimtr1InitialValues::speed, "p.u.", "Machine speed deviation"},
              {Cimtr1InitialValues::pbranch, "p.u.", "Active power into the bus"},
              {Cimtr1InitialValues::qbranch, "p.u.", "Reactive power into the bus"},
              {Cimtr1InitialValues::pmech, "p.u.", "Mechanical power"},
              {Cimtr1InitialValues::bsh, "p.u.", "Shunt susceptance on component base"},
          }},
      };

      static_assert(CIMTR1_MANIFEST.complete());
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
