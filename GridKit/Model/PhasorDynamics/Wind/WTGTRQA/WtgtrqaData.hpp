/**
 * @file WtgtrqaData.hpp
 * @brief Modeling data for WTGTRQA.
 */
#pragma once
#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Wind
    {
      enum class WtgtrqaParameters : size_t
      {
        mva,   ///< \f$S^\mathrm{base}\f$ Turbine power base
        Tflag, ///< \f$s_T\f$ Torque-control error selector
        Kpp,   ///< \f$K_\mathrm{pp}\f$ Proportional gain
        Kip,   ///< \f$K_\mathrm{ip}\f$ Integral gain
        Tp,    ///< \f$T_\mathrm{p}\f$ Electrical-power filter time constant
        Twref, ///< \f$T_\mathrm{ref}\f$ Speed-reference filter time constant
        Temin, ///< \f$T_\mathrm{e}^{\min}\f$ Torque limits
        Temax, ///< \f$T_\mathrm{e}^{\max}\f$ Torque limits
        P1,    ///< \f$P_1\f$ Electrical-power breakpoints
        P2,    ///< \f$P_2\f$ Electrical-power breakpoints
        P3,    ///< \f$P_3\f$ Electrical-power breakpoints
        P4,    ///< \f$P_4\f$ Electrical-power breakpoints
        Spd1,  ///< \f$W_1\f$ Speed at each breakpoint
        Spd2,  ///< \f$W_2\f$ Speed at each breakpoint
        Spd3,  ///< \f$W_3\f$ Speed at each breakpoint
        Spd4,  ///< \f$W_4\f$ Speed at each breakpoint
      };

      enum class WtgtrqaBuses : size_t
      {
      };

      enum class WtgtrqaSignalInputs : size_t
      {
        pe,    ///< Electrical power on system base
        speed, ///< Generator speed deviation
        pext,  ///< Plant active-power command on system base
        dip,   ///< Voltage-dip indication from REECE
      };

      enum class WtgtrqaSignalOutputs : size_t
      {
        pref,     ///< Active-power reference on system base
        speedref, ///< Speed reference deviation
      };

      enum class WtgtrqaMonitorableVariables : size_t
      {
        pref,     ///< Active-power reference
        speedref, ///< Speed reference deviation
        te,       ///< Electrical torque command
        pmeas,    ///< Filtered electrical power
      };

      enum class WtgtrqaInitialValues : size_t
      {
        pe,       ///< Electrical power on system base
        speed,    ///< Generator speed deviation
        pext,     ///< Plant active-power command on system base
        dip,      ///< Voltage-dip indication from REECE
        pref,     ///< Active-power reference on system base
        speedref, ///< Speed reference deviation
      };

      template <typename real_type, typename index_type>
      using WtgtrqaData = ComponentData<real_type, index_type, WtgtrqaParameters, WtgtrqaBuses, WtgtrqaSignalInputs, WtgtrqaSignalOutputs, WtgtrqaMonitorableVariables, WtgtrqaInitialValues>;

      using WtgtrqaManifest = ComponentManifest<WtgtrqaParameters,
                                                WtgtrqaBuses,
                                                WtgtrqaSignalInputs,
                                                WtgtrqaSignalOutputs,
                                                WtgtrqaMonitorableVariables,
                                                WtgtrqaInitialValues>;

      inline constexpr WtgtrqaManifest WTGTRQA_MANIFEST{
          .class_name     = "Wtgtrqa",
          .description    = "WTGTRQA regulates generator torque and supplies the Type 3 active-power and speed references.",
          .parameters     = {{
              {WtgtrqaParameters::mva, "MVA", "S^\\mathrm{base}", "Turbine power base"},
              {WtgtrqaParameters::Tflag, "boolean", "s_T", "Torque-control error selector"},
              {WtgtrqaParameters::Kpp, "p.u.", "K_\\mathrm{pp}", "Proportional gain"},
              {WtgtrqaParameters::Kip, "p.u./s", "K_\\mathrm{ip}", "Integral gain"},
              {WtgtrqaParameters::Tp, "s", "T_\\mathrm{p}", "Electrical-power filter time constant"},
              {WtgtrqaParameters::Twref, "s", "T_\\mathrm{ref}", "Speed-reference filter time constant"},
              {WtgtrqaParameters::Temin, "p.u.", "T_\\mathrm{e}^{\\min}", "Torque limits"},
              {WtgtrqaParameters::Temax, "p.u.", "T_\\mathrm{e}^{\\max}", "Torque limits"},
              {WtgtrqaParameters::P1, "p.u.", "P_1", "Electrical-power breakpoints"},
              {WtgtrqaParameters::P2, "p.u.", "P_2", "Electrical-power breakpoints"},
              {WtgtrqaParameters::P3, "p.u.", "P_3", "Electrical-power breakpoints"},
              {WtgtrqaParameters::P4, "p.u.", "P_4", "Electrical-power breakpoints"},
              {WtgtrqaParameters::Spd1, "p.u.", "W_1", "Speed at each breakpoint"},
              {WtgtrqaParameters::Spd2, "p.u.", "W_2", "Speed at each breakpoint"},
              {WtgtrqaParameters::Spd3, "p.u.", "W_3", "Speed at each breakpoint"},
              {WtgtrqaParameters::Spd4, "p.u.", "W_4", "Speed at each breakpoint"},
          }},
          .buses          = {},
          .inputs         = {{
              {WtgtrqaSignalInputs::pe, "Electrical power on system base"},
              {WtgtrqaSignalInputs::speed, "Generator speed deviation"},
              {WtgtrqaSignalInputs::pext, "Plant active-power command on system base"},
              {WtgtrqaSignalInputs::dip, "Voltage-dip indication from REECE"},
          }},
          .outputs        = {{
              {WtgtrqaSignalOutputs::pref, "Active-power reference on system base"},
              {WtgtrqaSignalOutputs::speedref, "Speed reference deviation"},
          }},
          .monitors       = {{
              {WtgtrqaMonitorableVariables::pref, "p.u.", "Active-power reference"},
              {WtgtrqaMonitorableVariables::speedref, "p.u.", "Speed reference deviation"},
              {WtgtrqaMonitorableVariables::te, "p.u.", "Electrical torque command"},
              {WtgtrqaMonitorableVariables::pmeas, "p.u.", "Filtered electrical power"},
          }},
          .initial_values = {{
              {WtgtrqaInitialValues::pe, "p.u.", "Electrical power on system base"},
              {WtgtrqaInitialValues::speed, "p.u.", "Generator speed deviation"},
              {WtgtrqaInitialValues::pext, "p.u.", "Plant active-power command on system base"},
              {WtgtrqaInitialValues::dip, "binary", "Voltage-dip indication from REECE"},
              {WtgtrqaInitialValues::pref, "p.u.", "Active-power reference on system base"},
              {WtgtrqaInitialValues::speedref, "p.u.", "Speed reference deviation"},
          }},
      };
      static_assert(WTGTRQA_MANIFEST.complete());
    } // namespace Wind
  } // namespace PhasorDynamics
} // namespace GridKit
