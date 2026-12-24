/**
 * @file GenwriData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the GENWRI induction generator model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Parameter keys for the GENWRI induction generator model.
      enum class GenwriParameters : size_t
      {
        mva,    ///< \f$S^\mathrm{base}\f$ Component power base
        Ls,     ///< \f$L_s\f$ Synchronous reactance
        Lp,     ///< \f$L'\f$ Transient reactance
        Ll,     ///< \f$L_\ell\f$ Stator leakage reactance
        Ra,     ///< \f$R_a\f$ Stator resistance
        Tpo,    ///< \f$T'_\mathrm{po}\f$ Transient rotor time constant
        H,      ///< \f$H\f$ Inertia constant
        S1,     ///< \f$S_1\f$ Saturation factor at 1.0 pu flux
        S12,    ///< \f$S_{12}\f$ Saturation factor at 1.2 pu flux
        spdrot, ///< \f$\omega_\mathrm{rot}\f$ Initial electrical rotor speed
      };

      /// Buses for the GENWRI induction generator model.
      enum class GenwriBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the GENWRI induction generator model.
      enum class GenwriSignalInputs : size_t
      {
        pmech, ///< Optional mechanical power signal ID
        rext,  ///< Optional external rotor resistance signal ID
      };

      /// Signal outputs for the GENWRI induction generator model.
      enum class GenwriSignalOutputs : size_t
      {
        speed,   ///< Optional rotor speed deviation signal ID
        ir,      ///< Optional terminal current, real component signal ID
        ii,      ///< Optional terminal current, imaginary component signal ID
        pbranch, ///< Optional active power into the bus signal ID
        qbranch, ///< Optional reactive power into the bus signal ID
      };

      /// Variables available through the monitor interface.
      enum class GenwriMonitorableVariables : size_t
      {
        ir,    ///< Terminal current, real component (system base)
        ii,    ///< Terminal current, imaginary component (system base)
        p,     ///< Active power into the bus (system base)
        q,     ///< Reactive power into the bus (system base)
        speed, ///< Rotor speed deviation
      };

      /// Initial values for the GENWRI induction generator model.
      enum class GenwriInitialValues : size_t
      {
        ir,         ///< Initial real terminal current into the bus on system base
        ii,         ///< Initial imaginary terminal current into the bus on system base
        in_service, ///< Initial service status
        speed,      ///< Rotor speed deviation
        pbranch,    ///< Active power into the bus
        qbranch,    ///< Reactive power into the bus
        pmech,      ///< Mechanical power
        rext,       ///< External rotor resistance
        bsh,        ///< Shunt susceptance on component base
      };

      /**
       * @brief Model data for GENWRI: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Genwri
       */
      template <typename real_type, typename index_type>
      using GenwriData =
          ComponentData<real_type,
                        index_type,
                        GenwriParameters,
                        GenwriBuses,
                        GenwriSignalInputs,
                        GenwriSignalOutputs,
                        GenwriMonitorableVariables,
                        GenwriInitialValues>;

      /// Type of the manifest of the GENWRI data
      using GenwriManifest = ComponentManifest<GenwriParameters,
                                               GenwriBuses,
                                               GenwriSignalInputs,
                                               GenwriSignalOutputs,
                                               GenwriMonitorableVariables,
                                               GenwriInitialValues>;

      /// Units, symbols and descriptions of the GENWRI data
      inline constexpr GenwriManifest GENWRI_MANIFEST{
          .class_name     = "Genwri",
          .description    = "Wound-rotor induction generator model with external rotor resistance and swing equation",
          .parameters     = {{
              {GenwriParameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {GenwriParameters::Ls, "p.u.", "L_s", "Synchronous reactance"},
              {GenwriParameters::Lp, "p.u.", "L'", "Transient reactance"},
              {GenwriParameters::Ll, "p.u.", "L_\\ell", "Stator leakage reactance"},
              {GenwriParameters::Ra, "p.u.", "R_a", "Stator resistance"},
              {GenwriParameters::Tpo, "s", "T'_\\mathrm{po}", "Transient rotor time constant"},
              {GenwriParameters::H, "s", "H", "Inertia constant"},
              {GenwriParameters::S1, "p.u.", "S_1", "Saturation factor at 1.0 pu flux"},
              {GenwriParameters::S12, "p.u.", "S_{12}", "Saturation factor at 1.2 pu flux"},
              {GenwriParameters::spdrot, "p.u.", "\\omega_\\mathrm{rot}", "Initial electrical rotor speed"},
          }},
          .buses          = {{
              {GenwriBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {GenwriSignalInputs::pmech, "Mechanical power, system base"},
              {GenwriSignalInputs::rext, "External rotor resistance"},
          }},
          .outputs        = {{
              {GenwriSignalOutputs::speed, "Rotor speed deviation"},
              {GenwriSignalOutputs::ir, "Terminal current, real component"},
              {GenwriSignalOutputs::ii, "Terminal current, imaginary component"},
              {GenwriSignalOutputs::pbranch, "Active power into the bus"},
              {GenwriSignalOutputs::qbranch, "Reactive power into the bus"},
          }},
          .monitors       = {{
              {GenwriMonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
              {GenwriMonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
              {GenwriMonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
              {GenwriMonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
              {GenwriMonitorableVariables::speed, "p.u.", "Rotor speed deviation"},
          }},
          .initial_values = {{
              {GenwriInitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
              {GenwriInitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
              {GenwriInitialValues::in_service, "boolean", "Initial service status"},
              {GenwriInitialValues::speed, "p.u.", "Rotor speed deviation"},
              {GenwriInitialValues::pbranch, "p.u.", "Active power into the bus"},
              {GenwriInitialValues::qbranch, "p.u.", "Reactive power into the bus"},
              {GenwriInitialValues::pmech, "p.u.", "Mechanical power"},
              {GenwriInitialValues::rext, "p.u.", "External rotor resistance"},
              {GenwriInitialValues::bsh, "p.u.", "Shunt susceptance on component base"},
          }},
      };

      static_assert(GENWRI_MANIFEST.complete());
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
