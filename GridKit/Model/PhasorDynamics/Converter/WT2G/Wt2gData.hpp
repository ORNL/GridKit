/**
 * @file Wt2gData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the WT2G induction generator model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Parameter keys for the WT2G induction generator model.
      enum class Wt2gParameters : size_t
      {
        mva,    ///< \f$S^\mathrm{base}\f$ Component power base
        Ls,     ///< \f$L_s\f$ Synchronous reactance
        Lp,     ///< \f$L'\f$ Transient reactance
        Ll,     ///< \f$L_\ell\f$ Stator leakage reactance
        Ra,     ///< \f$R_a\f$ Stator resistance
        Tpo,    ///< \f$T'_\mathrm{po}\f$ Transient rotor time constant
        S1,     ///< \f$S_1\f$ Saturation factor at 1.0 pu flux
        S12,    ///< \f$S_{12}\f$ Saturation factor at 1.2 pu flux
        spdrot, ///< \f$\omega_\mathrm{rot}\f$ Initial electrical rotor speed
      };

      /// Buses for the WT2G induction generator model.
      enum class Wt2gBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the WT2G induction generator model.
      enum class Wt2gSignalInputs : size_t
      {
        speed, ///< Optional generator speed deviation signal ID
        rext,  ///< Optional external rotor resistance signal ID
      };

      /// Signal outputs for the WT2G induction generator model.
      enum class Wt2gSignalOutputs : size_t
      {
        ir,      ///< Optional terminal current, real component signal ID
        ii,      ///< Optional terminal current, imaginary component signal ID
        pbranch, ///< Optional active power into the bus signal ID
        qbranch, ///< Optional reactive power into the bus signal ID
      };

      /// Variables available through the monitor interface.
      enum class Wt2gMonitorableVariables : size_t
      {
        ir, ///< Terminal current, real component (system base)
        ii, ///< Terminal current, imaginary component (system base)
        p,  ///< Active power into the bus (system base)
        q,  ///< Reactive power into the bus (system base)
      };

      /// Initial values for the WT2G induction generator model.
      enum class Wt2gInitialValues : size_t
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
       * @brief Model data for WT2G: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Wt2g
       */
      template <typename real_type, typename index_type>
      using Wt2gData =
          ComponentData<real_type,
                        index_type,
                        Wt2gParameters,
                        Wt2gBuses,
                        Wt2gSignalInputs,
                        Wt2gSignalOutputs,
                        Wt2gMonitorableVariables,
                        Wt2gInitialValues>;

      /// Type of the manifest of the WT2G data
      using Wt2gManifest = ComponentManifest<Wt2gParameters,
                                             Wt2gBuses,
                                             Wt2gSignalInputs,
                                             Wt2gSignalOutputs,
                                             Wt2gMonitorableVariables,
                                             Wt2gInitialValues>;

      /// Units, symbols and descriptions of the WT2G data
      inline constexpr Wt2gManifest WT2G_MANIFEST{
          .class_name     = "Wt2g",
          .description    = "Wound-rotor induction generator model with external rotor resistance",
          .parameters     = {{
              {Wt2gParameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {Wt2gParameters::Ls, "p.u.", "L_s", "Synchronous reactance"},
              {Wt2gParameters::Lp, "p.u.", "L'", "Transient reactance"},
              {Wt2gParameters::Ll, "p.u.", "L_\\ell", "Stator leakage reactance"},
              {Wt2gParameters::Ra, "p.u.", "R_a", "Stator resistance"},
              {Wt2gParameters::Tpo, "s", "T'_\\mathrm{po}", "Transient rotor time constant"},
              {Wt2gParameters::S1, "p.u.", "S_1", "Saturation factor at 1.0 pu flux"},
              {Wt2gParameters::S12, "p.u.", "S_{12}", "Saturation factor at 1.2 pu flux"},
              {Wt2gParameters::spdrot, "p.u.", "\\omega_\\mathrm{rot}", "Initial electrical rotor speed"},
          }},
          .buses          = {{
              {Wt2gBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Wt2gSignalInputs::speed, "Generator speed deviation"},
              {Wt2gSignalInputs::rext, "External rotor resistance"},
          }},
          .outputs        = {{
              {Wt2gSignalOutputs::ir, "Terminal current, real component"},
              {Wt2gSignalOutputs::ii, "Terminal current, imaginary component"},
              {Wt2gSignalOutputs::pbranch, "Active power into the bus"},
              {Wt2gSignalOutputs::qbranch, "Reactive power into the bus"},
          }},
          .monitors       = {{
              {Wt2gMonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
              {Wt2gMonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
              {Wt2gMonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
              {Wt2gMonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
          }},
          .initial_values = {{
              {Wt2gInitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
              {Wt2gInitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
              {Wt2gInitialValues::in_service, "boolean", "Initial service status"},
              {Wt2gInitialValues::pbranch, "p.u.", "Active power into the bus"},
              {Wt2gInitialValues::qbranch, "p.u.", "Reactive power into the bus"},
              {Wt2gInitialValues::speed, "p.u.", "Generator speed deviation"},
              {Wt2gInitialValues::rext, "p.u.", "External rotor resistance"},
              {Wt2gInitialValues::bsh, "p.u.", "Shunt susceptance on component base"},
          }},
      };

      static_assert(WT2G_MANIFEST.complete());
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
