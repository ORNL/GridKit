/**
 * @file Pv1eData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the PV1E electrical control model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Parameter keys for the PV1E electrical control model.
      enum class Pv1eParameters : size_t
      {
        mva,    ///< \f$S^\mathrm{base}\f$ Component power base
        varflg, ///< \f$M_\mathrm{var}\f$ Reactive-power order selector
        Kqi,    ///< \f$K_\mathrm{qi}\f$ Reactive-power control integral gain
        Kvi,    ///< \f$K_\mathrm{vi}\f$ Voltage control integral gain
        Vmax,   ///< \f$V^{\max}\f$ Maximum voltage reference
        Vmin,   ///< \f$V^{\min}\f$ Minimum voltage reference
        Qmax,   ///< \f$Q^{\max}\f$ Maximum reactive-power command
        Qmin,   ///< \f$Q^{\min}\f$ Minimum reactive-power command
        Tr,     ///< \f$T_r\f$ Voltage measurement lag time constant
        Tc,     ///< \f$T_c\f$ Reactive-power order lag time constant
        Kpv,    ///< \f$K_\mathrm{pv}\f$ Regulator proportional gain
        Kiv,    ///< \f$K_\mathrm{iv}\f$ Regulator integral gain
        pfaflg, ///< \f$s_\mathrm{pfa}\f$ Power-factor flag
        Fn,     ///< \f$K_N\f$ Scaling gain
        Tv,     ///< \f$T_v\f$ Proportional-path time constant
        Tpwr,   ///< \f$T_p\f$ Power measurement time constant
        Iphl,   ///< \f$I_p^\mathrm{hl}\f$ Hard limit on active current
        Iqhl,   ///< \f$I_q^\mathrm{hl}\f$ Hard limit on reactive current
        Pqflag, ///< \f$s_\mathrm{PQ}\f$ Current priority flag
        Kqd,    ///< \f$K_\mathrm{qd}\f$ Reactive-power droop gain
        Tlpqd,  ///< \f$T_\mathrm{lpqd}\f$ Reactive-power droop time constant
        VerMn,  ///< \f$V_\mathrm{er}^{\min}\f$ Minimum voltage error
        VerMx,  ///< \f$V_\mathrm{er}^{\max}\f$ Maximum voltage error
        Vfrz,   ///< \f$V_\mathrm{frz}\f$ Voltage below which the plant controller is frozen
        ImaxTD, ///< \f$I^{\max}\f$ Maximum temperature-dependent converter current
        Viqlim, ///< \f$I_q^\mathrm{v}\f$ Maximum voltage-dependent reactive current
      };

      /// Buses for the PV1E electrical control model.
      enum class Pv1eBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the PV1E electrical control model.
      enum class Pv1eSignalInputs : size_t
      {
        pelec,  ///< Required active power of the converter signal ID
        qgen,   ///< Required reactive power of the converter signal ID
        vref,   ///< Optional plant voltage reference signal ID
        qref,   ///< Optional reactive-power reference signal ID
        pfaref, ///< Optional power-factor angle reference signal ID
        pref,   ///< Optional active-power reference signal ID
      };

      /// Signal outputs for the PV1E electrical control model.
      enum class Pv1eSignalOutputs : size_t
      {
        ipcmd, ///< Required active-current command signal ID
        iqcmd, ///< Required reactive-current command signal ID
      };

      /// Variables available through the monitor interface.
      enum class Pv1eMonitorableVariables : size_t
      {
        ipcmd, ///< Active-current command (system base)
        iqcmd, ///< Reactive-current command (system base)
        qcmd,  ///< Reactive-power command (component base)
        vmeas, ///< Filtered terminal voltage
      };

      /// Initial values for the PV1E electrical control model.
      enum class Pv1eInitialValues : size_t
      {
        ipcmd,  ///< Active-current command
        iqcmd,  ///< Reactive-current command
        pelec,  ///< Active power of the converter
        qgen,   ///< Reactive power of the converter
        vref,   ///< Plant voltage reference
        qref,   ///< Reactive-power reference
        pfaref, ///< Power-factor angle reference
        pref,   ///< Active-power reference
      };

      /**
       * @brief Model data for PV1E: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Pv1e
       */
      template <typename real_type, typename index_type>
      using Pv1eData =
          ComponentData<real_type,
                        index_type,
                        Pv1eParameters,
                        Pv1eBuses,
                        Pv1eSignalInputs,
                        Pv1eSignalOutputs,
                        Pv1eMonitorableVariables,
                        Pv1eInitialValues>;

      /// Type of the manifest of the PV1E data
      using Pv1eManifest = ComponentManifest<Pv1eParameters,
                                             Pv1eBuses,
                                             Pv1eSignalInputs,
                                             Pv1eSignalOutputs,
                                             Pv1eMonitorableVariables,
                                             Pv1eInitialValues>;

      /// Units, symbols and descriptions of the PV1E data
      inline constexpr Pv1eManifest PV1E_MANIFEST{
          .class_name     = "Pv1e",
          .description    = "Photovoltaic converter electrical-control model",
          .parameters     = {{
              {Pv1eParameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {Pv1eParameters::varflg, "integer", "M_\\mathrm{var}", "Reactive-power order selector"},
              {Pv1eParameters::Kqi, "p.u./s", "K_\\mathrm{qi}", "Reactive-power control integral gain"},
              {Pv1eParameters::Kvi, "p.u./s", "K_\\mathrm{vi}", "Voltage control integral gain"},
              {Pv1eParameters::Vmax, "p.u.", "V^{\\max}", "Maximum voltage reference"},
              {Pv1eParameters::Vmin, "p.u.", "V^{\\min}", "Minimum voltage reference"},
              {Pv1eParameters::Qmax, "p.u.", "Q^{\\max}", "Maximum reactive-power command"},
              {Pv1eParameters::Qmin, "p.u.", "Q^{\\min}", "Minimum reactive-power command"},
              {Pv1eParameters::Tr, "s", "T_r", "Voltage measurement lag time constant"},
              {Pv1eParameters::Tc, "s", "T_c", "Reactive-power order lag time constant"},
              {Pv1eParameters::Kpv, "p.u.", "K_\\mathrm{pv}", "Regulator proportional gain"},
              {Pv1eParameters::Kiv, "p.u./s", "K_\\mathrm{iv}", "Regulator integral gain"},
              {Pv1eParameters::pfaflg, "boolean", "s_\\mathrm{pfa}", "Power-factor flag"},
              {Pv1eParameters::Fn, "p.u.", "K_N", "Scaling gain"},
              {Pv1eParameters::Tv, "s", "T_v", "Proportional-path time constant"},
              {Pv1eParameters::Tpwr, "s", "T_p", "Power measurement time constant"},
              {Pv1eParameters::Iphl, "p.u.", "I_p^\\mathrm{hl}", "Hard limit on active current"},
              {Pv1eParameters::Iqhl, "p.u.", "I_q^\\mathrm{hl}", "Hard limit on reactive current"},
              {Pv1eParameters::Pqflag, "boolean", "s_\\mathrm{PQ}", "Current priority flag"},
              {Pv1eParameters::Kqd, "p.u.", "K_\\mathrm{qd}", "Reactive-power droop gain"},
              {Pv1eParameters::Tlpqd, "s", "T_\\mathrm{lpqd}", "Reactive-power droop time constant"},
              {Pv1eParameters::VerMn, "p.u.", "V_\\mathrm{er}^{\\min}", "Minimum voltage error"},
              {Pv1eParameters::VerMx, "p.u.", "V_\\mathrm{er}^{\\max}", "Maximum voltage error"},
              {Pv1eParameters::Vfrz, "p.u.", "V_\\mathrm{frz}", "Voltage below which the plant controller is frozen"},
              {Pv1eParameters::ImaxTD, "p.u.", "I^{\\max}", "Maximum temperature-dependent converter current"},
              {Pv1eParameters::Viqlim, "p.u.", "I_q^\\mathrm{v}", "Maximum voltage-dependent reactive current"},
          }},
          .buses          = {{
              {Pv1eBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Pv1eSignalInputs::pelec, "Active power of the converter, system base"},
              {Pv1eSignalInputs::qgen, "Reactive power of the converter, system base"},
              {Pv1eSignalInputs::vref, "Plant voltage reference"},
              {Pv1eSignalInputs::qref, "Reactive-power reference, system base"},
              {Pv1eSignalInputs::pfaref, "Power-factor angle reference"},
              {Pv1eSignalInputs::pref, "Active-power reference, system base"},
          }},
          .outputs        = {{
              {Pv1eSignalOutputs::ipcmd, "Active-current command"},
              {Pv1eSignalOutputs::iqcmd, "Reactive-current command"},
          }},
          .monitors       = {{
              {Pv1eMonitorableVariables::ipcmd, "p.u.", "Active-current command, system base"},
              {Pv1eMonitorableVariables::iqcmd, "p.u.", "Reactive-current command, system base"},
              {Pv1eMonitorableVariables::qcmd, "p.u.", "Reactive-power command, component base"},
              {Pv1eMonitorableVariables::vmeas, "p.u.", "Filtered terminal voltage"},
          }},
          .initial_values = {{
              {Pv1eInitialValues::ipcmd, "p.u.", "Active-current command"},
              {Pv1eInitialValues::iqcmd, "p.u.", "Reactive-current command"},
              {Pv1eInitialValues::pelec, "p.u.", "Active power of the converter"},
              {Pv1eInitialValues::qgen, "p.u.", "Reactive power of the converter"},
              {Pv1eInitialValues::vref, "p.u.", "Plant voltage reference"},
              {Pv1eInitialValues::qref, "p.u.", "Reactive-power reference"},
              {Pv1eInitialValues::pfaref, "rad", "Power-factor angle reference"},
              {Pv1eInitialValues::pref, "p.u.", "Active-power reference"},
          }},
      };

      static_assert(PV1E_MANIFEST.complete());
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
