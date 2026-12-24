/**
 * @file Cimtr3Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the CIMTR3 induction generator model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Parameter keys for the CIMTR3 induction generator model.
      enum class Cimtr3Parameters : size_t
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
      };

      /// Buses for the CIMTR3 induction generator model.
      enum class Cimtr3Buses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the CIMTR3 induction generator model.
      enum class Cimtr3SignalInputs : size_t
      {
        pmech, ///< Optional mechanical power signal ID
      };

      /// Signal outputs for the CIMTR3 induction generator model.
      enum class Cimtr3SignalOutputs : size_t
      {
        speed,   ///< Optional machine speed deviation signal ID
        ir,      ///< Optional terminal current, real component signal ID
        ii,      ///< Optional terminal current, imaginary component signal ID
        pbranch, ///< Optional active power into the bus signal ID
        qbranch, ///< Optional reactive power into the bus signal ID
      };

      /// Variables available through the monitor interface.
      enum class Cimtr3MonitorableVariables : size_t
      {
        ir,    ///< Terminal current, real component (system base)
        ii,    ///< Terminal current, imaginary component (system base)
        p,     ///< Active power into the bus (system base)
        q,     ///< Reactive power into the bus (system base)
        speed, ///< Speed deviation
      };

      /// Initial values for the CIMTR3 induction generator model.
      enum class Cimtr3InitialValues : size_t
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
       * @brief Model data for CIMTR3: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Cimtr3
       */
      template <typename real_type, typename index_type>
      using Cimtr3Data =
          ComponentData<real_type,
                        index_type,
                        Cimtr3Parameters,
                        Cimtr3Buses,
                        Cimtr3SignalInputs,
                        Cimtr3SignalOutputs,
                        Cimtr3MonitorableVariables,
                        Cimtr3InitialValues>;

      /// Type of the manifest of the CIMTR3 data
      using Cimtr3Manifest = ComponentManifest<Cimtr3Parameters,
                                               Cimtr3Buses,
                                               Cimtr3SignalInputs,
                                               Cimtr3SignalOutputs,
                                               Cimtr3MonitorableVariables,
                                               Cimtr3InitialValues>;

      /// Units, symbols and descriptions of the CIMTR3 data
      inline constexpr Cimtr3Manifest CIMTR3_MANIFEST{
          .class_name     = "Cimtr3",
          .description    = "Single- or double-cage induction generator model with rotor flux transients",
          .parameters     = {{
              {Cimtr3Parameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {Cimtr3Parameters::Tp, "s", "T'", "Transient rotor time constant"},
              {Cimtr3Parameters::Tpp, "s", "T''", "Sub-transient rotor time constant"},
              {Cimtr3Parameters::H, "s", "H", "Inertia constant"},
              {Cimtr3Parameters::X, "p.u.", "X", "Synchronous reactance"},
              {Cimtr3Parameters::Xp, "p.u.", "X'", "Transient reactance"},
              {Cimtr3Parameters::Xpp, "p.u.", "X''", "Sub-transient reactance"},
              {Cimtr3Parameters::Xl, "p.u.", "X_\\ell", "Stator leakage reactance"},
              {Cimtr3Parameters::E1, "p.u.", "E_1", "First saturation voltage"},
              {Cimtr3Parameters::SE1, "p.u.", "S_E(E_1)", "Saturation factor at the first voltage"},
              {Cimtr3Parameters::E2, "p.u.", "E_2", "Second saturation voltage"},
              {Cimtr3Parameters::SE2, "p.u.", "S_E(E_2)", "Saturation factor at the second voltage"},
              {Cimtr3Parameters::Switch, "integer", "s", "Switch"},
          }},
          .buses          = {{
              {Cimtr3Buses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Cimtr3SignalInputs::pmech, "Mechanical power, system base"},
          }},
          .outputs        = {{
              {Cimtr3SignalOutputs::speed, "Machine speed deviation"},
              {Cimtr3SignalOutputs::ir, "Terminal current, real component"},
              {Cimtr3SignalOutputs::ii, "Terminal current, imaginary component"},
              {Cimtr3SignalOutputs::pbranch, "Active power into the bus"},
              {Cimtr3SignalOutputs::qbranch, "Reactive power into the bus"},
          }},
          .monitors       = {{
              {Cimtr3MonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
              {Cimtr3MonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
              {Cimtr3MonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
              {Cimtr3MonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
              {Cimtr3MonitorableVariables::speed, "p.u.", "Speed deviation"},
          }},
          .initial_values = {{
              {Cimtr3InitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
              {Cimtr3InitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
              {Cimtr3InitialValues::in_service, "boolean", "Initial service status"},
              {Cimtr3InitialValues::speed, "p.u.", "Machine speed deviation"},
              {Cimtr3InitialValues::pbranch, "p.u.", "Active power into the bus"},
              {Cimtr3InitialValues::qbranch, "p.u.", "Reactive power into the bus"},
              {Cimtr3InitialValues::pmech, "p.u.", "Mechanical power"},
              {Cimtr3InitialValues::bsh, "p.u.", "Shunt susceptance on component base"},
          }},
      };

      static_assert(CIMTR3_MANIFEST.complete());
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
