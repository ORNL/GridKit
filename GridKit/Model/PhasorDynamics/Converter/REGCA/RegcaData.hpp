/**
 * @file RegcaData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the REGCA converter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Parameter keys for the REGCA converter model. Khv, Qmin, and Xe are
      /// optional; all other keys are required.
      enum class RegcaParameters : size_t
      {
        mva,    ///< REGCA component power base
        Tg,     ///< Converter current-control lag time constant
        TM,     ///< Terminal voltage sensor time constant
        Rqmax,  ///< Reactive-current recovery positive rate limit
        Rqmin,  ///< Reactive-current recovery negative rate limit
        Rpmax,  ///< Active-current magnitude recovery rate limit
        sL,     ///< LVPL switch, 0 or 1
        IL1,    ///< LVPL upper-current ceiling
        VL0,    ///< LVPL zero-crossing voltage
        VL1,    ///< LVPL upper breakpoint voltage
        VA0,    ///< LVACM lower breakpoint voltage
        VA1,    ///< LVACM upper breakpoint voltage
        Vhvmax, ///< Terminal-voltage ceiling for HV reactive management

        Qmin, ///< Optional case-file compatibility field, accepted and unused
        Khv,  ///< Optional case-file compatibility field, accepted and unused
        Xe,   ///< Optional case-file compatibility field, accepted and unused
      };

      /// Buses for the REGCA converter model.
      enum class RegcaBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the REGCA converter model.
      enum class RegcaSignalInputs : size_t
      {
        ipcmd, ///< Optional active-current command signal ID
        iqcmd, ///< Optional reactive-current command signal ID
        trip,  ///< Breaker trip command
      };

      /// Signal outputs for the REGCA converter model.
      enum class RegcaSignalOutputs : size_t
      {
        ir,      ///< Optional terminal-current real-component output signal ID
        ii,      ///< Optional terminal-current imaginary-component output signal ID
        pbranch, ///< Optional branch active-power output signal ID
        qbranch, ///< Optional branch reactive-power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class RegcaMonitorableVariables : size_t
      {
        ir, ///< Branch-current real component on system base
        ii, ///< Branch-current imaginary component on system base
        p,  ///< Branch active power on system base
        q,  ///< Branch reactive power on system base
      };

      /// Initial values for the REGCA converter model.
      enum class RegcaInitialValues : size_t
      {
        ir,         ///< Initial real terminal current into the bus on system base; defaults to zero
        ii,         ///< Initial imaginary terminal current into the bus on system base; defaults to zero
        in_service, ///< Initial service status; defaults to true
        ipcmd,      ///< Active-current command on system base
        iqcmd,      ///< Reactive-current command on system base
        pbranch,    ///< Branch active power on system base
        qbranch,    ///< Branch reactive power on system base
        trip,       ///< Breaker trip command
      };

      /**
       * @brief Model data for the REGCA converter: parameter values, the
       *        terminal bus, optional command and output signals, and
       *        monitored-variable selections.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Regca
       */
      template <typename real_type, typename index_type>
      using RegcaData =
          ComponentData<real_type,
                        index_type,
                        RegcaParameters,
                        RegcaBuses,
                        RegcaSignalInputs,
                        RegcaSignalOutputs,
                        RegcaMonitorableVariables,
                        RegcaInitialValues>;

      /// Type of the manifest of the REGCA data
      using RegcaManifest = ComponentManifest<RegcaParameters,
                                              RegcaBuses,
                                              RegcaSignalInputs,
                                              RegcaSignalOutputs,
                                              RegcaMonitorableVariables,
                                              RegcaInitialValues>;

      /// Units, symbols and descriptions of the REGCA data
      inline constexpr RegcaManifest REGCA_MANIFEST{
          .class_name     = "Regca",
          .description    = "WECC renewable generator/converter model",
          .parameters     = {{
              {RegcaParameters::mva, "MVA", "S^\\mathrm{base}", "REGCA component power base"},
              {RegcaParameters::Tg, "s", "T_\\mathrm{g}", "Converter current-control lag time constant"},
              {RegcaParameters::TM, "s", "T_M", "Terminal voltage sensor time constant"},
              {RegcaParameters::Rqmax, "p.u./s", "R_q^{\\max}", "Reactive-current recovery positive rate limit"},
              {RegcaParameters::Rqmin, "p.u./s", "R_q^{\\min}", "Reactive-current recovery negative rate limit"},
              {RegcaParameters::Rpmax, "p.u./s", "R_p^{\\max}", "Active-current magnitude recovery rate limit"},
              {RegcaParameters::sL, "binary", "s_L", "LVPL switch"},
              {RegcaParameters::IL1, "p.u.", "I_{L1}", "LVPL upper-current ceiling"},
              {RegcaParameters::VL0, "p.u.", "V_{L0}", "LVPL zero-crossing voltage"},
              {RegcaParameters::VL1, "p.u.", "V_{L1}", "LVPL upper breakpoint voltage"},
              {RegcaParameters::VA0, "p.u.", "V_{A0}", "LVACM lower breakpoint voltage"},
              {RegcaParameters::VA1, "p.u.", "V_{A1}", "LVACM upper breakpoint voltage"},
              {RegcaParameters::Vhvmax, "p.u.", "V_\\mathrm{hv}^{\\max}", "Terminal-voltage ceiling"},
              {RegcaParameters::Qmin, "p.u.", "Q^{\\min}", "Optional case-file compatibility parameter, unused by the model"},
              {RegcaParameters::Khv, "p.u.", "K_\\mathrm{hv}", "Optional case-file compatibility parameter, unused by the model"},
              {RegcaParameters::Xe, "p.u.", "X_\\mathrm{e}", "Optional case-file compatibility parameter, unused by the model"},
          }},
          .buses          = {{
              {RegcaBuses::bus, "Terminal bus voltage"},
          }},
          .inputs         = {{
              {RegcaSignalInputs::ipcmd, "Active-current command input, system base"},
              {RegcaSignalInputs::iqcmd, "Reactive-current command input, system base"},
              {RegcaSignalInputs::trip, "Breaker trip command"},
          }},
          .outputs        = {{
              {RegcaSignalOutputs::ir, "Terminal-current real-component output, system base"},
              {RegcaSignalOutputs::ii, "Terminal-current imaginary-component output, system base"},
              {RegcaSignalOutputs::pbranch, "Branch active-power output, system base"},
              {RegcaSignalOutputs::qbranch, "Branch reactive-power output, system base"},
          }},
          .monitors       = {{
              {RegcaMonitorableVariables::ir, "p.u.", "Real current injection, system base"},
              {RegcaMonitorableVariables::ii, "p.u.", "Imaginary current injection, system base"},
              {RegcaMonitorableVariables::p, "p.u.", "Active-power output, system base"},
              {RegcaMonitorableVariables::q, "p.u.", "Reactive-power output, system base"},
          }},
          .initial_values = {{
              {RegcaInitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base, defaults to zero"},
              {RegcaInitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base, defaults to zero"},
              {RegcaInitialValues::in_service, "binary", "Initial service status, defaults to true"},
              {RegcaInitialValues::ipcmd, "p.u.", "Active-current command on system base"},
              {RegcaInitialValues::iqcmd, "p.u.", "Reactive-current command on system base"},
              {RegcaInitialValues::pbranch, "p.u.", "Branch active power on system base"},
              {RegcaInitialValues::qbranch, "p.u.", "Branch reactive power on system base"},
              {RegcaInitialValues::trip, "-", "Breaker trip command, defaults to zero"},
          }},
      };

      static_assert(REGCA_MANIFEST.complete());
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
