/**
 * @file Wt4e1Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the WT4E1 electrical control model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Parameter keys for the WT4E1 electrical control model.
      enum class Wt4e1Parameters : size_t
      {
        mva,    ///< \f$S^\mathrm{base}\f$ Component power base
        pfaflg, ///< \f$s_\mathrm{pf}\f$ Power-factor control flag
        varflg, ///< \f$s_\mathrm{var}\f$ Plant voltage control flag
        Pqflag, ///< \f$s_\mathrm{pq}\f$ Current priority flag
        Tfv,    ///< \f$T_\mathrm{FV}\f$ Voltage regulator filter time constant
        Kpv,    ///< \f$K_\mathrm{PV}\f$ Voltage regulator proportional gain
        Kiv,    ///< \f$K_\mathrm{IV}\f$ Voltage regulator integral gain
        Kpp,    ///< \f$K_\mathrm{PP}\f$ Active-power regulator proportional gain
        Kip,    ///< \f$K_\mathrm{IP}\f$ Active-power regulator integral gain
        Kf,     ///< \f$K_F\f$ Rate feedback gain
        Tf,     ///< \f$T_F\f$ Rate feedback time constant
        Qmax,   ///< \f$Q^{\max}\f$ Maximum reactive power
        Qmin,   ///< \f$Q^{\min}\f$ Minimum reactive power
        Ipmax,  ///< \f$I_p^\mathrm{lim}\f$ Maximum active current
        Tr,     ///< \f$T_R\f$ Voltage sensor time constant
        dPmax,  ///< \f$\Delta P^{\max}\f$ Maximum active-power regulator output
        dPmin,  ///< \f$\Delta P^{\min}\f$ Minimum active-power regulator output
        Tpwr,   ///< \f$T_\mathrm{PWR}\f$ Power filter time constant of the active-power control
        Kqi,    ///< \f$K_\mathrm{QI}\f$ Reactive-power control gain
        Vmin,   ///< \f$V^{\min}\f$ Minimum terminal voltage reference
        Vmax,   ///< \f$V^{\max}\f$ Maximum terminal voltage reference
        Kvi,    ///< \f$K_\mathrm{VI}\f$ Terminal voltage control gain
        Tv,     ///< \f$T_V\f$ Proportional path time constant
        Tp,     ///< \f$T_P\f$ Power filter time constant of the power-factor control
        ImaxTD, ///< \f$I_\mathrm{TD}^{\max}\f$ Converter current limit
        Iphl,   ///< \f$I_p^\mathrm{hl}\f$ Hard active-current limit
        Iqhl,   ///< \f$I_q^\mathrm{hl}\f$ Hard reactive-current limit
      };

      /// Buses for the WT4E1 electrical control model.
      enum class Wt4e1Buses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the WT4E1 electrical control model.
      enum class Wt4e1SignalInputs : size_t
      {
        pelec,  ///< Required electrical power signal ID
        qelec,  ///< Required reactive power of the converter signal ID
        vref,   ///< Optional plant voltage reference signal ID
        qref,   ///< Optional reactive-power reference signal ID
        pfaref, ///< Optional power-factor angle reference signal ID
        pref,   ///< Optional active-power reference signal ID
      };

      /// Signal outputs for the WT4E1 electrical control model.
      enum class Wt4e1SignalOutputs : size_t
      {
        iqcmd, ///< Required reactive-current command output signal ID
        ipcmd, ///< Required active-current command output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Wt4e1MonitorableVariables : size_t
      {
        iqcmd, ///< Reactive-current command output (system base)
        ipcmd, ///< Active-current command output (system base)
        qcmd,  ///< Limited reactive-power command (component base)
        vqref, ///< Terminal voltage reference
      };

      /// Initial values for the WT4E1 electrical control model.
      enum class Wt4e1InitialValues : size_t
      {
        iqcmd,  ///< Reactive-current command output
        ipcmd,  ///< Active-current command output
        pelec,  ///< Electrical power
        qelec,  ///< Reactive power of the converter
        vref,   ///< Plant voltage reference
        qref,   ///< Reactive-power reference
        pfaref, ///< Power-factor angle reference
        pref,   ///< Active-power reference
      };

      /**
       * @brief Model data for WT4E1: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Wt4e1
       */
      template <typename real_type, typename index_type>
      using Wt4e1Data =
          ComponentData<real_type,
                        index_type,
                        Wt4e1Parameters,
                        Wt4e1Buses,
                        Wt4e1SignalInputs,
                        Wt4e1SignalOutputs,
                        Wt4e1MonitorableVariables,
                        Wt4e1InitialValues>;

      /// Type of the manifest of the WT4E1 data
      using Wt4e1Manifest = ComponentManifest<Wt4e1Parameters,
                                              Wt4e1Buses,
                                              Wt4e1SignalInputs,
                                              Wt4e1SignalOutputs,
                                              Wt4e1MonitorableVariables,
                                              Wt4e1InitialValues>;

      /// Units, symbols and descriptions of the WT4E1 data
      inline constexpr Wt4e1Manifest WT4E1_MANIFEST{
          .class_name     = "Wt4e1",
          .description    = "Type 4 wind-turbine electrical control model",
          .parameters     = {{
              {Wt4e1Parameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {Wt4e1Parameters::pfaflg, "boolean", "s_\\mathrm{pf}", "Power-factor control flag"},
              {Wt4e1Parameters::varflg, "boolean", "s_\\mathrm{var}", "Plant voltage control flag"},
              {Wt4e1Parameters::Pqflag, "boolean", "s_\\mathrm{pq}", "Current priority flag"},
              {Wt4e1Parameters::Tfv, "s", "T_\\mathrm{FV}", "Voltage regulator filter time constant"},
              {Wt4e1Parameters::Kpv, "p.u.", "K_\\mathrm{PV}", "Voltage regulator proportional gain"},
              {Wt4e1Parameters::Kiv, "p.u./s", "K_\\mathrm{IV}", "Voltage regulator integral gain"},
              {Wt4e1Parameters::Kpp, "p.u.", "K_\\mathrm{PP}", "Active-power regulator proportional gain"},
              {Wt4e1Parameters::Kip, "p.u./s", "K_\\mathrm{IP}", "Active-power regulator integral gain"},
              {Wt4e1Parameters::Kf, "s", "K_F", "Rate feedback gain"},
              {Wt4e1Parameters::Tf, "s", "T_F", "Rate feedback time constant"},
              {Wt4e1Parameters::Qmax, "p.u.", "Q^{\\max}", "Maximum reactive power"},
              {Wt4e1Parameters::Qmin, "p.u.", "Q^{\\min}", "Minimum reactive power"},
              {Wt4e1Parameters::Ipmax, "p.u.", "I_p^\\mathrm{lim}", "Maximum active current"},
              {Wt4e1Parameters::Tr, "s", "T_R", "Voltage sensor time constant"},
              {Wt4e1Parameters::dPmax, "p.u.", "\\Delta P^{\\max}", "Maximum active-power regulator output"},
              {Wt4e1Parameters::dPmin, "p.u.", "\\Delta P^{\\min}", "Minimum active-power regulator output"},
              {Wt4e1Parameters::Tpwr, "s", "T_\\mathrm{PWR}", "Power filter time constant of the active-power control"},
              {Wt4e1Parameters::Kqi, "1/s", "K_\\mathrm{QI}", "Reactive-power control gain"},
              {Wt4e1Parameters::Vmin, "p.u.", "V^{\\min}", "Minimum terminal voltage reference"},
              {Wt4e1Parameters::Vmax, "p.u.", "V^{\\max}", "Maximum terminal voltage reference"},
              {Wt4e1Parameters::Kvi, "1/s", "K_\\mathrm{VI}", "Terminal voltage control gain"},
              {Wt4e1Parameters::Tv, "s", "T_V", "Proportional path time constant"},
              {Wt4e1Parameters::Tp, "s", "T_P", "Power filter time constant of the power-factor control"},
              {Wt4e1Parameters::ImaxTD, "p.u.", "I_\\mathrm{TD}^{\\max}", "Converter current limit"},
              {Wt4e1Parameters::Iphl, "p.u.", "I_p^\\mathrm{hl}", "Hard active-current limit"},
              {Wt4e1Parameters::Iqhl, "p.u.", "I_q^\\mathrm{hl}", "Hard reactive-current limit"},
          }},
          .buses          = {{
              {Wt4e1Buses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Wt4e1SignalInputs::pelec, "Electrical power, system base"},
              {Wt4e1SignalInputs::qelec, "Reactive power of the converter, system base"},
              {Wt4e1SignalInputs::vref, "Plant voltage reference"},
              {Wt4e1SignalInputs::qref, "Reactive-power reference, system base"},
              {Wt4e1SignalInputs::pfaref, "Power-factor angle reference"},
              {Wt4e1SignalInputs::pref, "Active-power reference, system base"},
          }},
          .outputs        = {{
              {Wt4e1SignalOutputs::iqcmd, "Reactive-current command output"},
              {Wt4e1SignalOutputs::ipcmd, "Active-current command output"},
          }},
          .monitors       = {{
              {Wt4e1MonitorableVariables::iqcmd, "p.u.", "Reactive-current command output, system base"},
              {Wt4e1MonitorableVariables::ipcmd, "p.u.", "Active-current command output, system base"},
              {Wt4e1MonitorableVariables::qcmd, "p.u.", "Limited reactive-power command, component base"},
              {Wt4e1MonitorableVariables::vqref, "p.u.", "Terminal voltage reference"},
          }},
          .initial_values = {{
              {Wt4e1InitialValues::iqcmd, "p.u.", "Reactive-current command output"},
              {Wt4e1InitialValues::ipcmd, "p.u.", "Active-current command output"},
              {Wt4e1InitialValues::pelec, "p.u.", "Electrical power"},
              {Wt4e1InitialValues::qelec, "p.u.", "Reactive power of the converter"},
              {Wt4e1InitialValues::vref, "p.u.", "Plant voltage reference"},
              {Wt4e1InitialValues::qref, "p.u.", "Reactive-power reference"},
              {Wt4e1InitialValues::pfaref, "rad", "Power-factor angle reference"},
              {Wt4e1InitialValues::pref, "p.u.", "Active-power reference"},
          }},
      };

      static_assert(WT4E1_MANIFEST.complete());
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
