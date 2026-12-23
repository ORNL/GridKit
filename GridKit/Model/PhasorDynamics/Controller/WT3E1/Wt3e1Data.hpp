/**
 * @file Wt3e1Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the WT3E1 electrical-control model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Parameter keys for the WT3E1 electrical-control model.
      enum class Wt3e1Parameters : size_t
      {
        mva,    ///< \f$S^\mathrm{base}\f$ Component power base
        Prated, ///< \f$P^\mathrm{rated}\f$ Total turbine MW rating
        varflg, ///< \f$M_\mathrm{var}\f$ Reactive control selector
        vltflg, ///< \f$M_\mathrm{vlt}\f$ Terminal voltage control selector
        Tfv,    ///< \f$T_\mathrm{FV}\f$ Voltage regulator filter time constant
        Kpv,    ///< \f$K_\mathrm{PV}\f$ Voltage regulator proportional gain
        Kiv,    ///< \f$K_\mathrm{IV}\f$ Voltage regulator integral gain
        Tfp,    ///< \f$T_\mathrm{FP}\f$ Torque regulator filter time constant
        Kpp,    ///< \f$K_\mathrm{PP}\f$ Torque regulator proportional gain
        Kip,    ///< \f$K_\mathrm{IP}\f$ Torque regulator integral gain
        Pmax,   ///< \f$P^{\max}\f$ Maximum power order
        Pmin,   ///< \f$P^{\min}\f$ Minimum power order
        Qmax,   ///< \f$Q^{\max}\f$ Maximum reactive power
        Qmin,   ///< \f$Q^{\min}\f$ Minimum reactive power
        Ipmax,  ///< \f$I_p^{\max}\f$ Maximum active current
        Tr,     ///< \f$T_R\f$ Voltage sensor time constant
        RPMax,  ///< \f$R_P^{\max}\f$ Maximum power order derivative
        RPMin,  ///< \f$R_P^{\min}\f$ Minimum power order derivative
        Tpwr,   ///< \f$T_\mathrm{PWR}\f$ Speed reference filter time constant
        Kqi,    ///< \f$K_\mathrm{QI}\f$ Reactive power control gain
        Vmin,   ///< \f$V^{\min}\f$ Minimum voltage limit
        Vmax,   ///< \f$V^{\max}\f$ Maximum voltage limit
        Kqv,    ///< \f$K_\mathrm{QV}\f$ Terminal voltage control gain
        XIqmin, ///< \f$XI_Q^{\min}\f$ Minimum of the internal voltage command
        XIqmax, ///< \f$XI_Q^{\max}\f$ Maximum of the internal voltage command
        Tv,     ///< \f$T_V\f$ Proportional path time constant
        Tp,     ///< \f$T_P\f$ Power filter time constant of the power factor control
        Fn,     ///< \f$f_N\f$ Fraction of turbines on line
        Wpmin,  ///< \f$\omega_{P\min}\f$ Speed at the minimum power order
        WP20,   ///< \f$\omega_{P20}\f$ Speed at 20% power
        WP40,   ///< \f$\omega_{P40}\f$ Speed at 40% power
        WP60,   ///< \f$\omega_{P60}\f$ Speed at 60% power
        PWP,    ///< \f$P_\mathrm{WP}\f$ Minimum power for the rated speed
        WP100,  ///< \f$\omega_{P100}\f$ Speed at 100% power
      };

      /// Buses for the WT3E1 electrical-control model.
      enum class Wt3e1Buses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the WT3E1 electrical-control model.
      enum class Wt3e1SignalInputs : size_t
      {
        pelec,  ///< Required electrical power signal ID
        qelec,  ///< Required reactive power of the generator signal ID
        speedg, ///< Optional generator speed, absolute per unit signal ID
        vref,   ///< Optional plant voltage reference signal ID
        qref,   ///< Optional reactive power reference signal ID
        pfaref, ///< Optional power factor angle reference signal ID
      };

      /// Signal outputs for the WT3E1 electrical-control model.
      enum class Wt3e1SignalOutputs : size_t
      {
        eqcmd, ///< Required internal voltage command output signal ID
        ipcmd, ///< Required active-current command output signal ID
        pord,  ///< Optional active-power order output signal ID
        wref,  ///< Optional speed reference output, absolute per unit signal ID
      };

      /// Variables available through the monitor interface.
      enum class Wt3e1MonitorableVariables : size_t
      {
        eqcmd, ///< Internal voltage command output
        ipcmd, ///< Active-current command output (system base)
        pord,  ///< Active-power order (system base)
        wref,  ///< Speed reference (absolute)
        qcmd,  ///< Limited reactive power command (component base)
      };

      /// Initial values for the WT3E1 electrical-control model.
      enum class Wt3e1InitialValues : size_t
      {
        eqcmd,  ///< Internal voltage command output
        ipcmd,  ///< Active-current command output
        pord,   ///< Active-power order output
        wref,   ///< Speed reference output, absolute per unit
        pelec,  ///< Electrical power
        qelec,  ///< Reactive power of the generator
        speedg, ///< Generator speed, absolute per unit
        vref,   ///< Plant voltage reference
        qref,   ///< Reactive power reference
        pfaref, ///< Power factor angle reference
      };

      /**
       * @brief Model data for WT3E1: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Wt3e1
       */
      template <typename real_type, typename index_type>
      using Wt3e1Data =
          ComponentData<real_type,
                        index_type,
                        Wt3e1Parameters,
                        Wt3e1Buses,
                        Wt3e1SignalInputs,
                        Wt3e1SignalOutputs,
                        Wt3e1MonitorableVariables,
                        Wt3e1InitialValues>;

      /// Type of the manifest of the WT3E1 data
      using Wt3e1Manifest = ComponentManifest<Wt3e1Parameters,
                                              Wt3e1Buses,
                                              Wt3e1SignalInputs,
                                              Wt3e1SignalOutputs,
                                              Wt3e1MonitorableVariables,
                                              Wt3e1InitialValues>;

      /// Units, symbols and descriptions of the WT3E1 data
      inline constexpr Wt3e1Manifest WT3E1_MANIFEST{
          .class_name     = "Wt3e1",
          .description    = "Type 3 wind-turbine electrical controller",
          .parameters     = {{
              {Wt3e1Parameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {Wt3e1Parameters::Prated, "MW", "P^\\mathrm{rated}", "Total turbine MW rating"},
              {Wt3e1Parameters::varflg, "integer", "M_\\mathrm{var}", "Reactive control selector"},
              {Wt3e1Parameters::vltflg, "integer", "M_\\mathrm{vlt}", "Terminal voltage control selector"},
              {Wt3e1Parameters::Tfv, "s", "T_\\mathrm{FV}", "Voltage regulator filter time constant"},
              {Wt3e1Parameters::Kpv, "p.u.", "K_\\mathrm{PV}", "Voltage regulator proportional gain"},
              {Wt3e1Parameters::Kiv, "p.u./s", "K_\\mathrm{IV}", "Voltage regulator integral gain"},
              {Wt3e1Parameters::Tfp, "s", "T_\\mathrm{FP}", "Torque regulator filter time constant"},
              {Wt3e1Parameters::Kpp, "p.u.", "K_\\mathrm{PP}", "Torque regulator proportional gain"},
              {Wt3e1Parameters::Kip, "p.u./s", "K_\\mathrm{IP}", "Torque regulator integral gain"},
              {Wt3e1Parameters::Pmax, "p.u.", "P^{\\max}", "Maximum power order"},
              {Wt3e1Parameters::Pmin, "p.u.", "P^{\\min}", "Minimum power order"},
              {Wt3e1Parameters::Qmax, "p.u.", "Q^{\\max}", "Maximum reactive power"},
              {Wt3e1Parameters::Qmin, "p.u.", "Q^{\\min}", "Minimum reactive power"},
              {Wt3e1Parameters::Ipmax, "p.u.", "I_p^{\\max}", "Maximum active current"},
              {Wt3e1Parameters::Tr, "s", "T_R", "Voltage sensor time constant"},
              {Wt3e1Parameters::RPMax, "p.u./s", "R_P^{\\max}", "Maximum power order derivative"},
              {Wt3e1Parameters::RPMin, "p.u./s", "R_P^{\\min}", "Minimum power order derivative"},
              {Wt3e1Parameters::Tpwr, "s", "T_\\mathrm{PWR}", "Speed reference filter time constant"},
              {Wt3e1Parameters::Kqi, "1/s", "K_\\mathrm{QI}", "Reactive power control gain"},
              {Wt3e1Parameters::Vmin, "p.u.", "V^{\\min}", "Minimum voltage limit"},
              {Wt3e1Parameters::Vmax, "p.u.", "V^{\\max}", "Maximum voltage limit"},
              {Wt3e1Parameters::Kqv, "1/s", "K_\\mathrm{QV}", "Terminal voltage control gain"},
              {Wt3e1Parameters::XIqmin, "p.u.", "XI_Q^{\\min}", "Minimum of the internal voltage command"},
              {Wt3e1Parameters::XIqmax, "p.u.", "XI_Q^{\\max}", "Maximum of the internal voltage command"},
              {Wt3e1Parameters::Tv, "s", "T_V", "Proportional path time constant"},
              {Wt3e1Parameters::Tp, "s", "T_P", "Power filter time constant of the power factor control"},
              {Wt3e1Parameters::Fn, "p.u.", "f_N", "Fraction of turbines on line"},
              {Wt3e1Parameters::Wpmin, "p.u.", "\\omega_{P\\min}", "Speed at the minimum power order"},
              {Wt3e1Parameters::WP20, "p.u.", "\\omega_{P20}", "Speed at 20% power"},
              {Wt3e1Parameters::WP40, "p.u.", "\\omega_{P40}", "Speed at 40% power"},
              {Wt3e1Parameters::WP60, "p.u.", "\\omega_{P60}", "Speed at 60% power"},
              {Wt3e1Parameters::PWP, "p.u.", "P_\\mathrm{WP}", "Minimum power for the rated speed"},
              {Wt3e1Parameters::WP100, "p.u.", "\\omega_{P100}", "Speed at 100% power"},
          }},
          .buses          = {{
              {Wt3e1Buses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Wt3e1SignalInputs::pelec, "Electrical power, system base"},
              {Wt3e1SignalInputs::qelec, "Reactive power of the generator, system base"},
              {Wt3e1SignalInputs::speedg, "Generator speed, absolute per unit"},
              {Wt3e1SignalInputs::vref, "Plant voltage reference"},
              {Wt3e1SignalInputs::qref, "Reactive power reference, system base"},
              {Wt3e1SignalInputs::pfaref, "Power factor angle reference"},
          }},
          .outputs        = {{
              {Wt3e1SignalOutputs::eqcmd, "Internal voltage command output"},
              {Wt3e1SignalOutputs::ipcmd, "Active-current command output"},
              {Wt3e1SignalOutputs::pord, "Active-power order output"},
              {Wt3e1SignalOutputs::wref, "Speed reference output, absolute per unit"},
          }},
          .monitors       = {{
              {Wt3e1MonitorableVariables::eqcmd, "p.u.", "Internal voltage command output"},
              {Wt3e1MonitorableVariables::ipcmd, "p.u.", "Active-current command output, system base"},
              {Wt3e1MonitorableVariables::pord, "p.u.", "Active-power order, system base"},
              {Wt3e1MonitorableVariables::wref, "p.u.", "Speed reference, absolute"},
              {Wt3e1MonitorableVariables::qcmd, "p.u.", "Limited reactive power command, component base"},
          }},
          .initial_values = {{
              {Wt3e1InitialValues::eqcmd, "p.u.", "Internal voltage command output"},
              {Wt3e1InitialValues::ipcmd, "p.u.", "Active-current command output"},
              {Wt3e1InitialValues::pord, "p.u.", "Active-power order output"},
              {Wt3e1InitialValues::wref, "p.u.", "Speed reference output, absolute per unit"},
              {Wt3e1InitialValues::pelec, "p.u.", "Electrical power"},
              {Wt3e1InitialValues::qelec, "p.u.", "Reactive power of the generator"},
              {Wt3e1InitialValues::speedg, "p.u.", "Generator speed, absolute per unit"},
              {Wt3e1InitialValues::vref, "p.u.", "Plant voltage reference"},
              {Wt3e1InitialValues::qref, "p.u.", "Reactive power reference"},
              {Wt3e1InitialValues::pfaref, "rad", "Power factor angle reference"},
          }},
      };

      static_assert(WT3E1_MANIFEST.complete());
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
