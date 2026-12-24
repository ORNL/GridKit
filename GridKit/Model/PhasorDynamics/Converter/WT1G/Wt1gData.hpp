/**
 * @file Wt1gData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the WT1G induction generator model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Parameter keys for the WT1G induction generator model.
      enum class Wt1gParameters : size_t
      {
        mva,  ///< \f$S^\mathrm{base}\f$ Component power base
        Ls,   ///< \f$L_s\f$ Synchronous reactance
        Lp,   ///< \f$L'\f$ Transient reactance
        Ra,   ///< \f$R_a\f$ Stator resistance
        Tpo,  ///< \f$T'_o\f$ Transient rotor time constant
        SE1,  ///< \f$S_{E1}\f$ Saturation factor at 1.0 pu flux
        SE2,  ///< \f$S_{E2}\f$ Saturation factor at 1.2 pu flux
        Lpp,  ///< \f$L''\f$ Sub-transient reactance
        Ll,   ///< \f$L_\ell\f$ Stator leakage reactance
        Tppo, ///< \f$T''_o\f$ Sub-transient rotor time constant
      };

      /// Buses for the WT1G induction generator model.
      enum class Wt1gBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the WT1G induction generator model.
      enum class Wt1gSignalInputs : size_t
      {
        speed, ///< Optional generator speed deviation signal ID
      };

      /// Signal outputs for the WT1G induction generator model.
      enum class Wt1gSignalOutputs : size_t
      {
        ir,      ///< Optional terminal current, real component signal ID
        ii,      ///< Optional terminal current, imaginary component signal ID
        pbranch, ///< Optional active power into the bus signal ID
        qbranch, ///< Optional reactive power into the bus signal ID
      };

      /// Variables available through the monitor interface.
      enum class Wt1gMonitorableVariables : size_t
      {
        ir, ///< Terminal current, real component (system base)
        ii, ///< Terminal current, imaginary component (system base)
        p,  ///< Active power into the bus (system base)
        q,  ///< Reactive power into the bus (system base)
      };

      /// Initial values for the WT1G induction generator model.
      enum class Wt1gInitialValues : size_t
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
       * @brief Model data for WT1G: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Wt1g
       */
      template <typename real_type, typename index_type>
      using Wt1gData =
          ComponentData<real_type,
                        index_type,
                        Wt1gParameters,
                        Wt1gBuses,
                        Wt1gSignalInputs,
                        Wt1gSignalOutputs,
                        Wt1gMonitorableVariables,
                        Wt1gInitialValues>;

      /// Type of the manifest of the WT1G data
      using Wt1gManifest = ComponentManifest<Wt1gParameters,
                                             Wt1gBuses,
                                             Wt1gSignalInputs,
                                             Wt1gSignalOutputs,
                                             Wt1gMonitorableVariables,
                                             Wt1gInitialValues>;

      /// Units, symbols and descriptions of the WT1G data
      inline constexpr Wt1gManifest WT1G_MANIFEST{
          .class_name     = "Wt1g",
          .description    = "Squirrel-cage induction generator model with rotor flux dynamics",
          .parameters     = {{
              {Wt1gParameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {Wt1gParameters::Ls, "p.u.", "L_s", "Synchronous reactance"},
              {Wt1gParameters::Lp, "p.u.", "L'", "Transient reactance"},
              {Wt1gParameters::Ra, "p.u.", "R_a", "Stator resistance"},
              {Wt1gParameters::Tpo, "s", "T'_o", "Transient rotor time constant"},
              {Wt1gParameters::SE1, "p.u.", "S_{E1}", "Saturation factor at 1.0 pu flux"},
              {Wt1gParameters::SE2, "p.u.", "S_{E2}", "Saturation factor at 1.2 pu flux"},
              {Wt1gParameters::Lpp, "p.u.", "L''", "Sub-transient reactance"},
              {Wt1gParameters::Ll, "p.u.", "L_\\ell", "Stator leakage reactance"},
              {Wt1gParameters::Tppo, "s", "T''_o", "Sub-transient rotor time constant"},
          }},
          .buses          = {{
              {Wt1gBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Wt1gSignalInputs::speed, "Generator speed deviation"},
          }},
          .outputs        = {{
              {Wt1gSignalOutputs::ir, "Terminal current, real component"},
              {Wt1gSignalOutputs::ii, "Terminal current, imaginary component"},
              {Wt1gSignalOutputs::pbranch, "Active power into the bus"},
              {Wt1gSignalOutputs::qbranch, "Reactive power into the bus"},
          }},
          .monitors       = {{
              {Wt1gMonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
              {Wt1gMonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
              {Wt1gMonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
              {Wt1gMonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
          }},
          .initial_values = {{
              {Wt1gInitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
              {Wt1gInitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
              {Wt1gInitialValues::in_service, "boolean", "Initial service status"},
              {Wt1gInitialValues::pbranch, "p.u.", "Active power into the bus"},
              {Wt1gInitialValues::qbranch, "p.u.", "Reactive power into the bus"},
              {Wt1gInitialValues::speed, "p.u.", "Generator speed deviation"},
              {Wt1gInitialValues::bsh, "p.u.", "Shunt susceptance on component base"},
          }},
      };

      static_assert(WT1G_MANIFEST.complete());
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
