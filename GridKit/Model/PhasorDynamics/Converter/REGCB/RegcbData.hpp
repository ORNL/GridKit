/**
 * @file RegcbData.hpp
 * @brief Modeling data for REGCB.
 */
#pragma once
#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      enum class RegcbParameters : size_t
      {
        mva,      ///< \f$S^\mathrm{base}\f$ Converter power base
        Tg,       ///< \f$T_\mathrm{g}\f$ Current-control lag time constant
        TM,       ///< \f$T_M\f$ Terminal voltage filter time constant
        Te,       ///< \f$T_\mathrm{e}\f$ Internal voltage lag time constant
        Rqmin,    ///< \f$R_q^{\min}\f$ Reactive-current recovery rate limits
        Rqmax,    ///< \f$R_q^{\max}\f$ Reactive-current recovery rate limits
        Rpmax,    ///< \f$R_p^{\max}\f$ Active-current or power recovery rate limit
        RateFlag, ///< \f$s_R\f$ Rate selector
        Re,       ///< \f$R_\mathrm{e}\f$ Source resistance
        Xe,       ///< \f$X_\mathrm{e}\f$ Source reactance
        Imax,     ///< \f$I^{\max}\f$ Terminal current limit
        Pqflag,   ///< \f$s_\mathrm{pq}\f$ Current priority
      };

      enum class RegcbBuses : size_t
      {
        bus, ///< Terminal voltage
      };

      enum class RegcbSignalInputs : size_t
      {
        ipcmd, ///< Active-current command
        iqcmd, ///< Reactive-current command
        block, ///< Converter blocking signal
      };

      enum class RegcbSignalOutputs : size_t
      {
        ir,      ///< Terminal-current real component
        ii,      ///< Terminal-current imaginary component
        pbranch, ///< Terminal active power
        qbranch, ///< Terminal reactive power
      };

      enum class RegcbMonitorableVariables : size_t
      {
        ir,      ///< Terminal-current real component
        ii,      ///< Terminal-current imaginary component
        pbranch, ///< Terminal active power
        qbranch, ///< Terminal reactive power
        ed,      ///< Internal voltage, direct axis
        eq,      ///< Internal voltage, quadrature axis
      };

      enum class RegcbInitialValues : size_t
      {
        ipcmd,      ///< Active-current command
        iqcmd,      ///< Reactive-current command
        block,      ///< Converter blocking signal
        ir,         ///< Terminal-current real component
        ii,         ///< Terminal-current imaginary component
        pbranch,    ///< Terminal active power
        qbranch,    ///< Terminal reactive power
        in_service, ///< Initial service status
      };

      template <typename real_type, typename index_type>
      using RegcbData = ComponentData<real_type, index_type, RegcbParameters, RegcbBuses, RegcbSignalInputs, RegcbSignalOutputs, RegcbMonitorableVariables, RegcbInitialValues>;

      using RegcbManifest = ComponentManifest<RegcbParameters,
                                              RegcbBuses,
                                              RegcbSignalInputs,
                                              RegcbSignalOutputs,
                                              RegcbMonitorableVariables,
                                              RegcbInitialValues>;

      inline constexpr RegcbManifest REGCB_MANIFEST{
          .class_name     = "Regcb",
          .description    = "REGCB represents a renewable generator/converter as a voltage source behind an impedance.",
          .parameters     = {{
              {RegcbParameters::mva, "MVA", "S^\\mathrm{base}", "Converter power base"},
              {RegcbParameters::Tg, "s", "T_\\mathrm{g}", "Current-control lag time constant"},
              {RegcbParameters::TM, "s", "T_M", "Terminal voltage filter time constant"},
              {RegcbParameters::Te, "s", "T_\\mathrm{e}", "Internal voltage lag time constant"},
              {RegcbParameters::Rqmin, "p.u./s", "R_q^{\\min}", "Reactive-current recovery rate limits"},
              {RegcbParameters::Rqmax, "p.u./s", "R_q^{\\max}", "Reactive-current recovery rate limits"},
              {RegcbParameters::Rpmax, "p.u./s", "R_p^{\\max}", "Active-current or power recovery rate limit"},
              {RegcbParameters::RateFlag, "boolean", "s_R", "Rate selector"},
              {RegcbParameters::Re, "p.u.", "R_\\mathrm{e}", "Source resistance"},
              {RegcbParameters::Xe, "p.u.", "X_\\mathrm{e}", "Source reactance"},
              {RegcbParameters::Imax, "p.u.", "I^{\\max}", "Terminal current limit"},
              {RegcbParameters::Pqflag, "boolean", "s_\\mathrm{pq}", "Current priority"},
          }},
          .buses          = {{
              {RegcbBuses::bus, "Terminal voltage"},
          }},
          .inputs         = {{
              {RegcbSignalInputs::ipcmd, "Active-current command"},
              {RegcbSignalInputs::iqcmd, "Reactive-current command"},
              {RegcbSignalInputs::block, "Converter blocking signal"},
          }},
          .outputs        = {{
              {RegcbSignalOutputs::ir, "Terminal-current real component"},
              {RegcbSignalOutputs::ii, "Terminal-current imaginary component"},
              {RegcbSignalOutputs::pbranch, "Terminal active power"},
              {RegcbSignalOutputs::qbranch, "Terminal reactive power"},
          }},
          .monitors       = {{
              {RegcbMonitorableVariables::ir, "p.u.", "Terminal-current real component"},
              {RegcbMonitorableVariables::ii, "p.u.", "Terminal-current imaginary component"},
              {RegcbMonitorableVariables::pbranch, "p.u.", "Terminal active power"},
              {RegcbMonitorableVariables::qbranch, "p.u.", "Terminal reactive power"},
              {RegcbMonitorableVariables::ed, "p.u.", "Internal voltage, direct axis"},
              {RegcbMonitorableVariables::eq, "p.u.", "Internal voltage, quadrature axis"},
          }},
          .initial_values = {{
              {RegcbInitialValues::ipcmd, "p.u.", "Active-current command"},
              {RegcbInitialValues::iqcmd, "p.u.", "Reactive-current command"},
              {RegcbInitialValues::block, "binary", "Converter blocking signal"},
              {RegcbInitialValues::ir, "p.u.", "Terminal-current real component"},
              {RegcbInitialValues::ii, "p.u.", "Terminal-current imaginary component"},
              {RegcbInitialValues::pbranch, "p.u.", "Terminal active power"},
              {RegcbInitialValues::qbranch, "p.u.", "Terminal reactive power"},
              {RegcbInitialValues::in_service, "binary", "Initial service status"},
          }},
      };
      static_assert(REGCB_MANIFEST.complete());
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
