/**
 * @file WtgptbData.hpp
 * @brief Modeling data for WTGPTB.
 */
#pragma once
#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Wind
    {
      enum class WtgptbParameters : size_t
      {
        mva,       ///< \f$S^\mathrm{base}\f$ Turbine power base
        Kpw,       ///< \f$K_\mathrm{pw}\f$ Speed and power proportional gains
        Kpc,       ///< \f$K_\mathrm{pc}\f$ Speed and power proportional gains
        Kiw,       ///< \f$K_\mathrm{iw}\f$ Speed and power integral gains
        Kic,       ///< \f$K_\mathrm{ic}\f$ Speed and power integral gains
        Kcc,       ///< \f$K_\mathrm{cc}\f$ Power-to-speed coupling gain
        Ttheta,    ///< \f$T_\theta\f$ Pitch actuator time constant
        Thetawmin, ///< \f$\theta_\mathrm{w}^{\min}\f$ Speed controller limits
        Thetawmax, ///< \f$\theta_\mathrm{w}^{\max}\f$ Speed controller limits
        Thetacmin, ///< \f$\theta_\mathrm{c}^{\min}\f$ Power controller limits
        Thetacmax, ///< \f$\theta_\mathrm{c}^{\max}\f$ Power controller limits
        Thetamin,  ///< \f$\theta^{\min}\f$ Pitch limits
        Thetamax,  ///< \f$\theta^{\max}\f$ Pitch limits
        dThetamin, ///< \f$R_\theta^{\min}\f$ Pitch rate limits
        dThetamax, ///< \f$R_\theta^{\max}\f$ Pitch rate limits
      };

      enum class WtgptbBuses : size_t
      {
      };

      enum class WtgptbSignalInputs : size_t
      {
        tspeed,   ///< Turbine speed deviation
        speedref, ///< Speed reference deviation
        pord,     ///< Active-power order from REECE
        pref,     ///< Plant active-power command
      };

      enum class WtgptbSignalOutputs : size_t
      {
        pitch, ///< Blade pitch angle
      };

      enum class WtgptbMonitorableVariables : size_t
      {
        pitch,  ///< Blade pitch angle
        pitchw, ///< Speed controller output
        pitchc, ///< Power controller output
      };

      enum class WtgptbInitialValues : size_t
      {
        tspeed,   ///< Turbine speed deviation
        speedref, ///< Speed reference deviation
        pord,     ///< Active-power order from REECE
        pref,     ///< Plant active-power command
        pitch,    ///< Blade pitch angle
      };

      template <typename real_type, typename index_type>
      using WtgptbData = ComponentData<real_type, index_type, WtgptbParameters, WtgptbBuses, WtgptbSignalInputs, WtgptbSignalOutputs, WtgptbMonitorableVariables, WtgptbInitialValues>;

      using WtgptbManifest = ComponentManifest<WtgptbParameters,
                                               WtgptbBuses,
                                               WtgptbSignalInputs,
                                               WtgptbSignalOutputs,
                                               WtgptbMonitorableVariables,
                                               WtgptbInitialValues>;

      inline constexpr WtgptbManifest WTGPTB_MANIFEST{
          .class_name     = "Wtgptb",
          .description    = "WTGPTB regulates Type 3 turbine speed and power through blade pitch.",
          .parameters     = {{
              {WtgptbParameters::mva, "MVA", "S^\\mathrm{base}", "Turbine power base"},
              {WtgptbParameters::Kpw, "deg/p.u.", "K_\\mathrm{pw}", "Speed and power proportional gains"},
              {WtgptbParameters::Kpc, "deg/p.u.", "K_\\mathrm{pc}", "Speed and power proportional gains"},
              {WtgptbParameters::Kiw, "deg/(p.u. s)", "K_\\mathrm{iw}", "Speed and power integral gains"},
              {WtgptbParameters::Kic, "deg/(p.u. s)", "K_\\mathrm{ic}", "Speed and power integral gains"},
              {WtgptbParameters::Kcc, "p.u.", "K_\\mathrm{cc}", "Power-to-speed coupling gain"},
              {WtgptbParameters::Ttheta, "s", "T_\\theta", "Pitch actuator time constant"},
              {WtgptbParameters::Thetawmin, "deg", "\\theta_\\mathrm{w}^{\\min}", "Speed controller limits"},
              {WtgptbParameters::Thetawmax, "deg", "\\theta_\\mathrm{w}^{\\max}", "Speed controller limits"},
              {WtgptbParameters::Thetacmin, "deg", "\\theta_\\mathrm{c}^{\\min}", "Power controller limits"},
              {WtgptbParameters::Thetacmax, "deg", "\\theta_\\mathrm{c}^{\\max}", "Power controller limits"},
              {WtgptbParameters::Thetamin, "deg", "\\theta^{\\min}", "Pitch limits"},
              {WtgptbParameters::Thetamax, "deg", "\\theta^{\\max}", "Pitch limits"},
              {WtgptbParameters::dThetamin, "deg/s", "R_\\theta^{\\min}", "Pitch rate limits"},
              {WtgptbParameters::dThetamax, "deg/s", "R_\\theta^{\\max}", "Pitch rate limits"},
          }},
          .buses          = {},
          .inputs         = {{
              {WtgptbSignalInputs::tspeed, "Turbine speed deviation"},
              {WtgptbSignalInputs::speedref, "Speed reference deviation"},
              {WtgptbSignalInputs::pord, "Active-power order from REECE"},
              {WtgptbSignalInputs::pref, "Plant active-power command"},
          }},
          .outputs        = {{
              {WtgptbSignalOutputs::pitch, "Blade pitch angle"},
          }},
          .monitors       = {{
              {WtgptbMonitorableVariables::pitch, "deg", "Blade pitch angle"},
              {WtgptbMonitorableVariables::pitchw, "deg", "Speed controller output"},
              {WtgptbMonitorableVariables::pitchc, "deg", "Power controller output"},
          }},
          .initial_values = {{
              {WtgptbInitialValues::tspeed, "p.u.", "Turbine speed deviation"},
              {WtgptbInitialValues::speedref, "p.u.", "Speed reference deviation"},
              {WtgptbInitialValues::pord, "p.u.", "Active-power order from REECE"},
              {WtgptbInitialValues::pref, "p.u.", "Plant active-power command"},
              {WtgptbInitialValues::pitch, "deg", "Blade pitch angle"},
          }},
      };
      static_assert(WTGPTB_MANIFEST.complete());
    } // namespace Wind
  } // namespace PhasorDynamics
} // namespace GridKit
