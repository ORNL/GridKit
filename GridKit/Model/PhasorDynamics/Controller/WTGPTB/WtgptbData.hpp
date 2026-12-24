/**
 * @file WtgptbData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the WTGPTB pitch-control model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Parameter keys for the WTGPTB pitch-control model.
      enum class WtgptbParameters : size_t
      {
        Tp,        ///< \f$T_\theta\f$ Blade response time constant
        Kpp,       ///< \f$K_\mathrm{pw}\f$ Pitch-control proportional gain
        Kip,       ///< \f$K_\mathrm{iw}\f$ Pitch-control integral gain
        Kpc,       ///< \f$K_\mathrm{pc}\f$ Pitch-compensation proportional gain
        Kic,       ///< \f$K_\mathrm{ic}\f$ Pitch-compensation integral gain
        ThetaMin,  ///< \f$\theta^{\min}\f$ Minimum pitch
        ThetaMax,  ///< \f$\theta^{\max}\f$ Maximum pitch
        RThetaMin, ///< \f$R_\theta^{\min}\f$ Minimum pitch rate
        RThetaMax, ///< \f$R_\theta^{\max}\f$ Maximum pitch rate
        Kcc,       ///< \f$K_\mathrm{cc}\f$ Cross proportional gain
        MVABase,   ///< \f$S^\mathrm{base}\f$ Component power base
        ThetaWMin, ///< \f$\theta_\omega^{\min}\f$ Minimum output of the speed controller
        ThetaWMax, ///< \f$\theta_\omega^{\max}\f$ Maximum output of the speed controller
        ThetaCMin, ///< \f$\theta_c^{\min}\f$ Minimum output of the pitch-compensation controller
        ThetaCMax, ///< \f$\theta_c^{\max}\f$ Maximum output of the pitch-compensation controller
      };

      /// Buses for the WTGPTB pitch-control model.
      enum class WtgptbBuses : size_t
      {
      };

      /// Signal inputs for the WTGPTB pitch-control model.
      enum class WtgptbSignalInputs : size_t
      {
        speedt, ///< Optional turbine speed, absolute per unit signal ID
        wref,   ///< Optional speed reference, absolute per unit signal ID
        pord,   ///< Optional active-power order signal ID
        pref,   ///< Optional active-power reference signal ID
      };

      /// Signal outputs for the WTGPTB pitch-control model.
      enum class WtgptbSignalOutputs : size_t
      {
        theta, ///< Required blade pitch angle output signal ID
      };

      /// Variables available through the monitor interface.
      enum class WtgptbMonitorableVariables : size_t
      {
        theta,        ///< Blade pitch angle output
        pitchcontrol, ///< Pitch-control integrator
        pitchcomp,    ///< Pitch-compensation integrator
      };

      /// Initial values for the WTGPTB pitch-control model.
      enum class WtgptbInitialValues : size_t
      {
        theta,  ///< Blade pitch angle output
        speedt, ///< Turbine speed, absolute per unit
        wref,   ///< Speed reference, absolute per unit
        pord,   ///< Active-power order
        pref,   ///< Active-power reference
      };

      /**
       * @brief Model data for WTGPTB: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Wtgptb
       */
      template <typename real_type, typename index_type>
      using WtgptbData =
          ComponentData<real_type,
                        index_type,
                        WtgptbParameters,
                        WtgptbBuses,
                        WtgptbSignalInputs,
                        WtgptbSignalOutputs,
                        WtgptbMonitorableVariables,
                        WtgptbInitialValues>;

      /// Type of the manifest of the WTGPTB data
      using WtgptbManifest = ComponentManifest<WtgptbParameters,
                                               WtgptbBuses,
                                               WtgptbSignalInputs,
                                               WtgptbSignalOutputs,
                                               WtgptbMonitorableVariables,
                                               WtgptbInitialValues>;

      /// Units, symbols and descriptions of the WTGPTB data
      inline constexpr WtgptbManifest WTGPTB_MANIFEST{
          .class_name     = "Wtgptb",
          .description    = "Wind-turbine pitch controller with speed control and power compensation",
          .parameters     = {{
              {WtgptbParameters::Tp, "s", "T_\\theta", "Blade response time constant"},
              {WtgptbParameters::Kpp, "deg/p.u.", "K_\\mathrm{pw}", "Pitch-control proportional gain"},
              {WtgptbParameters::Kip, "deg/p.u./s", "K_\\mathrm{iw}", "Pitch-control integral gain"},
              {WtgptbParameters::Kpc, "deg/p.u.", "K_\\mathrm{pc}", "Pitch-compensation proportional gain"},
              {WtgptbParameters::Kic, "deg/p.u./s", "K_\\mathrm{ic}", "Pitch-compensation integral gain"},
              {WtgptbParameters::ThetaMin, "deg", "\\theta^{\\min}", "Minimum pitch"},
              {WtgptbParameters::ThetaMax, "deg", "\\theta^{\\max}", "Maximum pitch"},
              {WtgptbParameters::RThetaMin, "deg/s", "R_\\theta^{\\min}", "Minimum pitch rate"},
              {WtgptbParameters::RThetaMax, "deg/s", "R_\\theta^{\\max}", "Maximum pitch rate"},
              {WtgptbParameters::Kcc, "p.u.", "K_\\mathrm{cc}", "Cross proportional gain"},
              {WtgptbParameters::MVABase, "MVA", "S^\\mathrm{base}", "Component power base"},
              {WtgptbParameters::ThetaWMin, "deg", "\\theta_\\omega^{\\min}", "Minimum output of the speed controller"},
              {WtgptbParameters::ThetaWMax, "deg", "\\theta_\\omega^{\\max}", "Maximum output of the speed controller"},
              {WtgptbParameters::ThetaCMin, "deg", "\\theta_c^{\\min}", "Minimum output of the pitch-compensation controller"},
              {WtgptbParameters::ThetaCMax, "deg", "\\theta_c^{\\max}", "Maximum output of the pitch-compensation controller"},
          }},
          .buses          = {},
          .inputs         = {{
              {WtgptbSignalInputs::speedt, "Turbine speed, absolute per unit"},
              {WtgptbSignalInputs::wref, "Speed reference, absolute per unit"},
              {WtgptbSignalInputs::pord, "Active-power order, system base"},
              {WtgptbSignalInputs::pref, "Active-power reference, system base"},
          }},
          .outputs        = {{
              {WtgptbSignalOutputs::theta, "Blade pitch angle output"},
          }},
          .monitors       = {{
              {WtgptbMonitorableVariables::theta, "deg", "Blade pitch angle output"},
              {WtgptbMonitorableVariables::pitchcontrol, "deg", "Pitch-control integrator"},
              {WtgptbMonitorableVariables::pitchcomp, "deg", "Pitch-compensation integrator"},
          }},
          .initial_values = {{
              {WtgptbInitialValues::theta, "deg", "Blade pitch angle output"},
              {WtgptbInitialValues::speedt, "p.u.", "Turbine speed, absolute per unit"},
              {WtgptbInitialValues::wref, "p.u.", "Speed reference, absolute per unit"},
              {WtgptbInitialValues::pord, "p.u.", "Active-power order"},
              {WtgptbInitialValues::pref, "p.u.", "Active-power reference"},
          }},
      };

      static_assert(WTGPTB_MANIFEST.complete());
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
