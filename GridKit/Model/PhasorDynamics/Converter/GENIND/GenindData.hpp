/**
 * @file GenindData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the GENIND induction generator model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Parameter keys for the GENIND induction generator model.
      enum class GenindParameters : size_t
      {
        mva,  ///< \f$S^\mathrm{base}\f$ Component power base
        Ls,   ///< \f$L_s\f$ Synchronous reactance
        Lp,   ///< \f$L'\f$ Transient reactance
        Ra,   ///< \f$R_a\f$ Stator resistance
        Tpo,  ///< \f$T'_o\f$ Transient rotor time constant
        H,    ///< \f$H\f$ Inertia constant
        D,    ///< \f$D\f$ Damping coefficient
        SE1,  ///< \f$S_{E1}\f$ Saturation factor at 1.0 pu flux
        SE2,  ///< \f$S_{E2}\f$ Saturation factor at 1.2 pu flux
        Lpp,  ///< \f$L''\f$ Sub-transient reactance
        Ll,   ///< \f$L_\ell\f$ Stator leakage reactance
        Tppo, ///< \f$T''_o\f$ Sub-transient rotor time constant
      };

      /// Buses for the GENIND induction generator model.
      enum class GenindBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the GENIND induction generator model.
      enum class GenindSignalInputs : size_t
      {
        pmech, ///< Optional mechanical power signal ID
      };

      /// Signal outputs for the GENIND induction generator model.
      enum class GenindSignalOutputs : size_t
      {
        speed,   ///< Optional machine speed deviation signal ID
        ir,      ///< Optional terminal current, real component signal ID
        ii,      ///< Optional terminal current, imaginary component signal ID
        pbranch, ///< Optional active power into the bus signal ID
        qbranch, ///< Optional reactive power into the bus signal ID
      };

      /// Variables available through the monitor interface.
      enum class GenindMonitorableVariables : size_t
      {
        ir,    ///< Terminal current, real component (system base)
        ii,    ///< Terminal current, imaginary component (system base)
        p,     ///< Active power into the bus (system base)
        q,     ///< Reactive power into the bus (system base)
        speed, ///< Speed deviation
      };

      /// Initial values for the GENIND induction generator model.
      enum class GenindInitialValues : size_t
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
       * @brief Model data for GENIND: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Genind
       */
      template <typename real_type, typename index_type>
      using GenindData =
          ComponentData<real_type,
                        index_type,
                        GenindParameters,
                        GenindBuses,
                        GenindSignalInputs,
                        GenindSignalOutputs,
                        GenindMonitorableVariables,
                        GenindInitialValues>;

      /// Type of the manifest of the GENIND data
      using GenindManifest = ComponentManifest<GenindParameters,
                                               GenindBuses,
                                               GenindSignalInputs,
                                               GenindSignalOutputs,
                                               GenindMonitorableVariables,
                                               GenindInitialValues>;

      /// Units, symbols and descriptions of the GENIND data
      inline constexpr GenindManifest GENIND_MANIFEST{
          .class_name     = "Genind",
          .description    = "Squirrel-cage induction generator model with rotor flux dynamics and swing equation",
          .parameters     = {{
              {GenindParameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {GenindParameters::Ls, "p.u.", "L_s", "Synchronous reactance"},
              {GenindParameters::Lp, "p.u.", "L'", "Transient reactance"},
              {GenindParameters::Ra, "p.u.", "R_a", "Stator resistance"},
              {GenindParameters::Tpo, "s", "T'_o", "Transient rotor time constant"},
              {GenindParameters::H, "s", "H", "Inertia constant"},
              {GenindParameters::D, "p.u.", "D", "Damping coefficient"},
              {GenindParameters::SE1, "p.u.", "S_{E1}", "Saturation factor at 1.0 pu flux"},
              {GenindParameters::SE2, "p.u.", "S_{E2}", "Saturation factor at 1.2 pu flux"},
              {GenindParameters::Lpp, "p.u.", "L''", "Sub-transient reactance"},
              {GenindParameters::Ll, "p.u.", "L_\\ell", "Stator leakage reactance"},
              {GenindParameters::Tppo, "s", "T''_o", "Sub-transient rotor time constant"},
          }},
          .buses          = {{
              {GenindBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {GenindSignalInputs::pmech, "Mechanical power, system base"},
          }},
          .outputs        = {{
              {GenindSignalOutputs::speed, "Machine speed deviation"},
              {GenindSignalOutputs::ir, "Terminal current, real component"},
              {GenindSignalOutputs::ii, "Terminal current, imaginary component"},
              {GenindSignalOutputs::pbranch, "Active power into the bus"},
              {GenindSignalOutputs::qbranch, "Reactive power into the bus"},
          }},
          .monitors       = {{
              {GenindMonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
              {GenindMonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
              {GenindMonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
              {GenindMonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
              {GenindMonitorableVariables::speed, "p.u.", "Speed deviation"},
          }},
          .initial_values = {{
              {GenindInitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
              {GenindInitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
              {GenindInitialValues::in_service, "boolean", "Initial service status"},
              {GenindInitialValues::speed, "p.u.", "Machine speed deviation"},
              {GenindInitialValues::pbranch, "p.u.", "Active power into the bus"},
              {GenindInitialValues::qbranch, "p.u.", "Reactive power into the bus"},
              {GenindInitialValues::pmech, "p.u.", "Mechanical power"},
              {GenindInitialValues::bsh, "p.u.", "Shunt susceptance on component base"},
          }},
      };

      static_assert(GENIND_MANIFEST.complete());
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
