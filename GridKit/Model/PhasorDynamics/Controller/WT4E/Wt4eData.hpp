/**
 * @file Wt4eData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the WT4E electrical control model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Parameter keys for the WT4E electrical control model.
      enum class Wt4eParameters : size_t
      {
        mva,    ///< \f$S^\mathrm{base}\f$ Component power base
        varflg, ///< \f$M_\mathrm{var}\f$ Reactive control selector
        Kqi,    ///< \f$K_\mathrm{QI}\f$ Reactive-power control gain
        Kvi,    ///< \f$K_\mathrm{VI}\f$ Terminal voltage control gain
        Vmax,   ///< \f$V^{\max}\f$ Maximum terminal voltage reference
        Vmin,   ///< \f$V^{\min}\f$ Minimum terminal voltage reference
        Qmax,   ///< \f$Q^{\max}\f$ Maximum reactive power
        Qmin,   ///< \f$Q^{\min}\f$ Minimum reactive power
        Tr,     ///< \f$T_R\f$ Voltage sensor time constant
        Tc,     ///< \f$T_C\f$ Lag between the plant controller and the turbine
        Kpv,    ///< \f$K_\mathrm{PV}\f$ Plant regulator proportional gain
        Kiv,    ///< \f$K_\mathrm{IV}\f$ Plant regulator integral gain
        pfaflg, ///< \f$s_\mathrm{pf}\f$ Power-factor control flag
        Fn,     ///< \f$f_N\f$ Fraction of turbines on line
        Tv,     ///< \f$T_V\f$ Proportional path time constant
        Tpwr,   ///< \f$T_\mathrm{PWR}\f$ Power filter time constant of the power-factor control
        Iphl,   ///< \f$I_p^\mathrm{hl}\f$ Hard active-current limit
        Iqhl,   ///< \f$I_q^\mathrm{hl}\f$ Hard reactive-current limit
        Pqflag, ///< \f$s_\mathrm{pq}\f$ Current priority flag
        ImaxTD, ///< \f$I_\mathrm{TD}^{\max}\f$ Temperature-dependent converter current limit
        Viqlim, ///< \f$I_{q0}^V\f$ Voltage-dependent reactive-current limit at zero voltage
      };

      /// Buses for the WT4E electrical control model.
      enum class Wt4eBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the WT4E electrical control model.
      enum class Wt4eSignalInputs : size_t
      {
        pelec,  ///< Required electrical power signal ID
        qelec,  ///< Required reactive power of the generator signal ID
        vref,   ///< Optional plant voltage reference signal ID
        qref,   ///< Optional reactive-power reference signal ID
        pfaref, ///< Optional power-factor angle reference signal ID
        qext,   ///< Optional reactive-power order of a separate plant controller signal ID
        pord,   ///< Optional active-power order signal ID
      };

      /// Signal outputs for the WT4E electrical control model.
      enum class Wt4eSignalOutputs : size_t
      {
        iqcmd, ///< Required reactive-current command output signal ID
        ipcmd, ///< Required active-current command output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Wt4eMonitorableVariables : size_t
      {
        iqcmd, ///< Reactive-current command output (system base)
        ipcmd, ///< Active-current command output (system base)
        qcmd,  ///< Limited reactive-power command (component base)
        vqref, ///< Terminal voltage reference
      };

      /// Initial values for the WT4E electrical control model.
      enum class Wt4eInitialValues : size_t
      {
        iqcmd,  ///< Reactive-current command output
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
       * @brief Model data for WT4E: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Wt4e
       */
      template <typename real_type, typename index_type>
      using Wt4eData =
          ComponentData<real_type,
                        index_type,
                        Wt4eParameters,
                        Wt4eBuses,
                        Wt4eSignalInputs,
                        Wt4eSignalOutputs,
                        Wt4eMonitorableVariables,
                        Wt4eInitialValues>;

      /// Type of the manifest of the WT4E data
      using Wt4eManifest = ComponentManifest<Wt4eParameters,
                                             Wt4eBuses,
                                             Wt4eSignalInputs,
                                             Wt4eSignalOutputs,
                                             Wt4eMonitorableVariables,
                                             Wt4eInitialValues>;

      /// Units, symbols and descriptions of the WT4E data
      inline constexpr Wt4eManifest WT4E_MANIFEST{
          .class_name     = "Wt4e",
          .description    = "Type 4 wind-turbine electrical control model",
          .parameters     = {{
              {Wt4eParameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {Wt4eParameters::varflg, "integer", "M_\\mathrm{var}", "Reactive control selector"},
              {Wt4eParameters::Kqi, "1/s", "K_\\mathrm{QI}", "Reactive-power control gain"},
              {Wt4eParameters::Kvi, "1/s", "K_\\mathrm{VI}", "Terminal voltage control gain"},
              {Wt4eParameters::Vmax, "p.u.", "V^{\\max}", "Maximum terminal voltage reference"},
              {Wt4eParameters::Vmin, "p.u.", "V^{\\min}", "Minimum terminal voltage reference"},
              {Wt4eParameters::Qmax, "p.u.", "Q^{\\max}", "Maximum reactive power"},
              {Wt4eParameters::Qmin, "p.u.", "Q^{\\min}", "Minimum reactive power"},
              {Wt4eParameters::Tr, "s", "T_R", "Voltage sensor time constant"},
              {Wt4eParameters::Tc, "s", "T_C", "Lag between the plant controller and the turbine"},
              {Wt4eParameters::Kpv, "p.u.", "K_\\mathrm{PV}", "Plant regulator proportional gain"},
              {Wt4eParameters::Kiv, "p.u./s", "K_\\mathrm{IV}", "Plant regulator integral gain"},
              {Wt4eParameters::pfaflg, "boolean", "s_\\mathrm{pf}", "Power-factor control flag"},
              {Wt4eParameters::Fn, "p.u.", "f_N", "Fraction of turbines on line"},
              {Wt4eParameters::Tv, "s", "T_V", "Proportional path time constant"},
              {Wt4eParameters::Tpwr, "s", "T_\\mathrm{PWR}", "Power filter time constant of the power-factor control"},
              {Wt4eParameters::Iphl, "p.u.", "I_p^\\mathrm{hl}", "Hard active-current limit"},
              {Wt4eParameters::Iqhl, "p.u.", "I_q^\\mathrm{hl}", "Hard reactive-current limit"},
              {Wt4eParameters::Pqflag, "boolean", "s_\\mathrm{pq}", "Current priority flag"},
              {Wt4eParameters::ImaxTD, "p.u.", "I_\\mathrm{TD}^{\\max}", "Temperature-dependent converter current limit"},
              {Wt4eParameters::Viqlim, "p.u.", "I_{q0}^V", "Voltage-dependent reactive-current limit at zero voltage"},
          }},
          .buses          = {{
              {Wt4eBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Wt4eSignalInputs::pelec, "Electrical power, system base"},
              {Wt4eSignalInputs::qelec, "Reactive power of the generator, system base"},
              {Wt4eSignalInputs::vref, "Plant voltage reference"},
              {Wt4eSignalInputs::qref, "Reactive-power reference, system base"},
              {Wt4eSignalInputs::pfaref, "Power-factor angle reference"},
              {Wt4eSignalInputs::qext, "Reactive-power order of a separate plant controller, system base"},
              {Wt4eSignalInputs::pord, "Active-power order, system base"},
          }},
          .outputs        = {{
              {Wt4eSignalOutputs::iqcmd, "Reactive-current command output"},
              {Wt4eSignalOutputs::ipcmd, "Active-current command output"},
          }},
          .monitors       = {{
              {Wt4eMonitorableVariables::iqcmd, "p.u.", "Reactive-current command output, system base"},
              {Wt4eMonitorableVariables::ipcmd, "p.u.", "Active-current command output, system base"},
              {Wt4eMonitorableVariables::qcmd, "p.u.", "Limited reactive-power command, component base"},
              {Wt4eMonitorableVariables::vqref, "p.u.", "Terminal voltage reference"},
          }},
          .initial_values = {{
              {Wt4eInitialValues::iqcmd, "p.u.", "Reactive-current command output"},
              {Wt4eInitialValues::ipcmd, "p.u.", "Active-current command output"},
              {Wt4eInitialValues::pelec, "p.u.", "Electrical power"},
              {Wt4eInitialValues::qelec, "p.u.", "Reactive power of the generator"},
              {Wt4eInitialValues::vref, "p.u.", "Plant voltage reference"},
              {Wt4eInitialValues::qref, "p.u.", "Reactive-power reference"},
              {Wt4eInitialValues::pfaref, "rad", "Power-factor angle reference"},
              {Wt4eInitialValues::qext, "p.u.", "Reactive-power order of a separate plant controller"},
              {Wt4eInitialValues::pord, "p.u.", "Active-power order"},
          }},
      };

      static_assert(WT4E_MANIFEST.complete());
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
