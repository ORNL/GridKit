/**
 * @file ExwtgeData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the EXWTGE electrical control model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Parameter keys for the EXWTGE electrical control model.
      enum class ExwtgeParameters : size_t
      {
        mva,    ///< \f$S^\mathrm{base}\f$ Component power base
        varflg, ///< \f$M_\mathrm{var}\f$ Reactive control selector
        Kqi,    ///< \f$K_\mathrm{QI}\f$ Reactive-power control gain
        Kvi,    ///< \f$K_\mathrm{VI}\f$ Terminal voltage control gain
        Vmax,   ///< \f$V^{\max}\f$ Maximum terminal voltage reference
        Vmin,   ///< \f$V^{\min}\f$ Minimum terminal voltage reference
        Qmax,   ///< \f$Q^{\max}\f$ Maximum reactive power
        Qmin,   ///< \f$Q^{\min}\f$ Minimum reactive power
        XIqmax, ///< \f$XI_Q^{\max}\f$ Maximum of the internal voltage command above the terminal voltage
        XIqmin, ///< \f$XI_Q^{\min}\f$ Minimum of the internal voltage command above the terminal voltage
        Tr,     ///< \f$T_R\f$ Voltage sensor time constant
        Tc,     ///< \f$T_C\f$ Lag between the plant controller and the turbine
        Kpv,    ///< \f$K_\mathrm{PV}\f$ Plant regulator proportional gain
        Kiv,    ///< \f$K_\mathrm{IV}\f$ Plant regulator integral gain
        pfaflg, ///< \f$s_\mathrm{pf}\f$ Power-factor control flag
        Fn,     ///< \f$f_N\f$ Fraction of turbines on line
        Tv,     ///< \f$T_V\f$ Proportional path time constant
        Tp,     ///< \f$T_P\f$ Power filter time constant of the power-factor control
        Ipmax,  ///< \f$I_p^{\max}\f$ Maximum active-current command
        Kqd,    ///< \f$K_\mathrm{QD}\f$ Reactive droop gain
        Tlpqd,  ///< \f$T_\mathrm{QD}\f$ Reactive droop time constant
        VerMn,  ///< \f$e_V^{\min}\f$ Minimum plant voltage error
        VerMx,  ///< \f$e_V^{\max}\f$ Maximum plant voltage error
        Vfrz,   ///< \f$V_\mathrm{frz}\f$ Terminal voltage below which the plant integrator is frozen
      };

      /// Buses for the EXWTGE electrical control model.
      enum class ExwtgeBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the EXWTGE electrical control model.
      enum class ExwtgeSignalInputs : size_t
      {
        pelec,  ///< Required electrical power signal ID
        qelec,  ///< Required reactive power of the generator signal ID
        vref,   ///< Optional plant voltage reference signal ID
        qref,   ///< Optional reactive-power reference signal ID
        pfaref, ///< Optional power-factor angle reference signal ID
        qext,   ///< Optional reactive-power order of a separate plant controller signal ID
        pord,   ///< Optional active-power order signal ID
      };

      /// Signal outputs for the EXWTGE electrical control model.
      enum class ExwtgeSignalOutputs : size_t
      {
        eqcmd, ///< Required internal voltage command output signal ID
        ipcmd, ///< Required active-current command output signal ID
      };

      /// Variables available through the monitor interface.
      enum class ExwtgeMonitorableVariables : size_t
      {
        eqcmd, ///< Internal voltage command output
        ipcmd, ///< Active-current command output (system base)
        qcmd,  ///< Limited reactive-power command (component base)
        vqref, ///< Terminal voltage reference
      };

      /// Initial values for the EXWTGE electrical control model.
      enum class ExwtgeInitialValues : size_t
      {
        eqcmd,  ///< Internal voltage command output
        ipcmd,  ///< Active-current command output
        pelec,  ///< Electrical power
        qelec,  ///< Reactive power of the generator
        vref,   ///< Plant voltage reference
        qref,   ///< Reactive-power reference
        pfaref, ///< Power-factor angle reference
        qext,   ///< Reactive-power order of a separate plant controller
        pord,   ///< Active-power order
      };

      /**
       * @brief Model data for EXWTGE: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Exwtge
       */
      template <typename real_type, typename index_type>
      using ExwtgeData =
          ComponentData<real_type,
                        index_type,
                        ExwtgeParameters,
                        ExwtgeBuses,
                        ExwtgeSignalInputs,
                        ExwtgeSignalOutputs,
                        ExwtgeMonitorableVariables,
                        ExwtgeInitialValues>;

      /// Type of the manifest of the EXWTGE data
      using ExwtgeManifest = ComponentManifest<ExwtgeParameters,
                                               ExwtgeBuses,
                                               ExwtgeSignalInputs,
                                               ExwtgeSignalOutputs,
                                               ExwtgeMonitorableVariables,
                                               ExwtgeInitialValues>;

      /// Units, symbols and descriptions of the EXWTGE data
      inline constexpr ExwtgeManifest EXWTGE_MANIFEST{
          .class_name     = "Exwtge",
          .description    = "Electrical control model of GE doubly fed wind turbines",
          .parameters     = {{
              {ExwtgeParameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {ExwtgeParameters::varflg, "integer", "M_\\mathrm{var}", "Reactive control selector"},
              {ExwtgeParameters::Kqi, "1/s", "K_\\mathrm{QI}", "Reactive-power control gain"},
              {ExwtgeParameters::Kvi, "1/s", "K_\\mathrm{VI}", "Terminal voltage control gain"},
              {ExwtgeParameters::Vmax, "p.u.", "V^{\\max}", "Maximum terminal voltage reference"},
              {ExwtgeParameters::Vmin, "p.u.", "V^{\\min}", "Minimum terminal voltage reference"},
              {ExwtgeParameters::Qmax, "p.u.", "Q^{\\max}", "Maximum reactive power"},
              {ExwtgeParameters::Qmin, "p.u.", "Q^{\\min}", "Minimum reactive power"},
              {ExwtgeParameters::XIqmax, "p.u.", "XI_Q^{\\max}", "Maximum of the internal voltage command above the terminal voltage"},
              {ExwtgeParameters::XIqmin, "p.u.", "XI_Q^{\\min}", "Minimum of the internal voltage command above the terminal voltage"},
              {ExwtgeParameters::Tr, "s", "T_R", "Voltage sensor time constant"},
              {ExwtgeParameters::Tc, "s", "T_C", "Lag between the plant controller and the turbine"},
              {ExwtgeParameters::Kpv, "p.u.", "K_\\mathrm{PV}", "Plant regulator proportional gain"},
              {ExwtgeParameters::Kiv, "p.u./s", "K_\\mathrm{IV}", "Plant regulator integral gain"},
              {ExwtgeParameters::pfaflg, "boolean", "s_\\mathrm{pf}", "Power-factor control flag"},
              {ExwtgeParameters::Fn, "p.u.", "f_N", "Fraction of turbines on line"},
              {ExwtgeParameters::Tv, "s", "T_V", "Proportional path time constant"},
              {ExwtgeParameters::Tp, "s", "T_P", "Power filter time constant of the power-factor control"},
              {ExwtgeParameters::Ipmax, "p.u.", "I_p^{\\max}", "Maximum active-current command"},
              {ExwtgeParameters::Kqd, "p.u.", "K_\\mathrm{QD}", "Reactive droop gain"},
              {ExwtgeParameters::Tlpqd, "s", "T_\\mathrm{QD}", "Reactive droop time constant"},
              {ExwtgeParameters::VerMn, "p.u.", "e_V^{\\min}", "Minimum plant voltage error"},
              {ExwtgeParameters::VerMx, "p.u.", "e_V^{\\max}", "Maximum plant voltage error"},
              {ExwtgeParameters::Vfrz, "p.u.", "V_\\mathrm{frz}", "Terminal voltage below which the plant integrator is frozen"},
          }},
          .buses          = {{
              {ExwtgeBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {ExwtgeSignalInputs::pelec, "Electrical power, system base"},
              {ExwtgeSignalInputs::qelec, "Reactive power of the generator, system base"},
              {ExwtgeSignalInputs::vref, "Plant voltage reference"},
              {ExwtgeSignalInputs::qref, "Reactive-power reference, system base"},
              {ExwtgeSignalInputs::pfaref, "Power-factor angle reference"},
              {ExwtgeSignalInputs::qext, "Reactive-power order of a separate plant controller, system base"},
              {ExwtgeSignalInputs::pord, "Active-power order, system base"},
          }},
          .outputs        = {{
              {ExwtgeSignalOutputs::eqcmd, "Internal voltage command output"},
              {ExwtgeSignalOutputs::ipcmd, "Active-current command output"},
          }},
          .monitors       = {{
              {ExwtgeMonitorableVariables::eqcmd, "p.u.", "Internal voltage command output"},
              {ExwtgeMonitorableVariables::ipcmd, "p.u.", "Active-current command output, system base"},
              {ExwtgeMonitorableVariables::qcmd, "p.u.", "Limited reactive-power command, component base"},
              {ExwtgeMonitorableVariables::vqref, "p.u.", "Terminal voltage reference"},
          }},
          .initial_values = {{
              {ExwtgeInitialValues::eqcmd, "p.u.", "Internal voltage command output"},
              {ExwtgeInitialValues::ipcmd, "p.u.", "Active-current command output"},
              {ExwtgeInitialValues::pelec, "p.u.", "Electrical power"},
              {ExwtgeInitialValues::qelec, "p.u.", "Reactive power of the generator"},
              {ExwtgeInitialValues::vref, "p.u.", "Plant voltage reference"},
              {ExwtgeInitialValues::qref, "p.u.", "Reactive-power reference"},
              {ExwtgeInitialValues::pfaref, "rad", "Power-factor angle reference"},
              {ExwtgeInitialValues::qext, "p.u.", "Reactive-power order of a separate plant controller"},
              {ExwtgeInitialValues::pord, "p.u.", "Active-power order"},
          }},
      };

      static_assert(EXWTGE_MANIFEST.complete());
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
