/**
 * @file WtgptaData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the WTGPTA pitch-control model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Parameter keys for the WTGPTA pitch-control model.
      enum class WtgptaParameters : size_t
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
      };

      /// Buses for the WTGPTA pitch-control model.
      enum class WtgptaBuses : size_t
      {
      };

      /// Signal inputs for the WTGPTA pitch-control model.
      enum class WtgptaSignalInputs : size_t
      {
        speedt, ///< Optional turbine speed, absolute per unit signal ID
        wref,   ///< Optional speed reference, absolute per unit signal ID
        pord,   ///< Optional active-power order signal ID
        pref,   ///< Optional active-power reference signal ID
      };

      /// Signal outputs for the WTGPTA pitch-control model.
      enum class WtgptaSignalOutputs : size_t
      {
        theta, ///< Required blade pitch angle output signal ID
      };

      /// Variables available through the monitor interface.
      enum class WtgptaMonitorableVariables : size_t
      {
        theta,        ///< Blade pitch angle output
        pitchcontrol, ///< Pitch-control integrator
        pitchcomp,    ///< Pitch-compensation integrator
      };

      /// Initial values for the WTGPTA pitch-control model.
      enum class WtgptaInitialValues : size_t
      {
        theta,  ///< Blade pitch angle output
        speedt, ///< Turbine speed, absolute per unit
        wref,   ///< Speed reference, absolute per unit
        pord,   ///< Active-power order
        pref,   ///< Active-power reference
      };

      /**
       * @brief Model data for WTGPTA: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Wtgpta
       */
      template <typename real_type, typename index_type>
      using WtgptaData =
          ComponentData<real_type,
                        index_type,
                        WtgptaParameters,
                        WtgptaBuses,
                        WtgptaSignalInputs,
                        WtgptaSignalOutputs,
                        WtgptaMonitorableVariables,
                        WtgptaInitialValues>;

      /// Type of the manifest of the WTGPTA data
      using WtgptaManifest = ComponentManifest<WtgptaParameters,
                                               WtgptaBuses,
                                               WtgptaSignalInputs,
                                               WtgptaSignalOutputs,
                                               WtgptaMonitorableVariables,
                                               WtgptaInitialValues>;

      /// Units, symbols and descriptions of the WTGPTA data
      inline constexpr WtgptaManifest WTGPTA_MANIFEST{
          .class_name     = "Wtgpta",
          .description    = "Wind-turbine pitch controller with speed control and power compensation",
          .parameters     = {{
              {WtgptaParameters::Tp, "s", "T_\\theta", "Blade response time constant"},
              {WtgptaParameters::Kpp, "deg/p.u.", "K_\\mathrm{pw}", "Pitch-control proportional gain"},
              {WtgptaParameters::Kip, "deg/p.u./s", "K_\\mathrm{iw}", "Pitch-control integral gain"},
              {WtgptaParameters::Kpc, "deg/p.u.", "K_\\mathrm{pc}", "Pitch-compensation proportional gain"},
              {WtgptaParameters::Kic, "deg/p.u./s", "K_\\mathrm{ic}", "Pitch-compensation integral gain"},
              {WtgptaParameters::ThetaMin, "deg", "\\theta^{\\min}", "Minimum pitch"},
              {WtgptaParameters::ThetaMax, "deg", "\\theta^{\\max}", "Maximum pitch"},
              {WtgptaParameters::RThetaMin, "deg/s", "R_\\theta^{\\min}", "Minimum pitch rate"},
              {WtgptaParameters::RThetaMax, "deg/s", "R_\\theta^{\\max}", "Maximum pitch rate"},
              {WtgptaParameters::Kcc, "p.u.", "K_\\mathrm{cc}", "Cross proportional gain"},
              {WtgptaParameters::MVABase, "MVA", "S^\\mathrm{base}", "Component power base"},
          }},
          .buses          = {},
          .inputs         = {{
              {WtgptaSignalInputs::speedt, "Turbine speed, absolute per unit"},
              {WtgptaSignalInputs::wref, "Speed reference, absolute per unit"},
              {WtgptaSignalInputs::pord, "Active-power order, system base"},
              {WtgptaSignalInputs::pref, "Active-power reference, system base"},
          }},
          .outputs        = {{
              {WtgptaSignalOutputs::theta, "Blade pitch angle output"},
          }},
          .monitors       = {{
              {WtgptaMonitorableVariables::theta, "deg", "Blade pitch angle output"},
              {WtgptaMonitorableVariables::pitchcontrol, "deg", "Pitch-control integrator"},
              {WtgptaMonitorableVariables::pitchcomp, "deg", "Pitch-compensation integrator"},
          }},
          .initial_values = {{
              {WtgptaInitialValues::theta, "deg", "Blade pitch angle output"},
              {WtgptaInitialValues::speedt, "p.u.", "Turbine speed, absolute per unit"},
              {WtgptaInitialValues::wref, "p.u.", "Speed reference, absolute per unit"},
              {WtgptaInitialValues::pord, "p.u.", "Active-power order"},
              {WtgptaInitialValues::pref, "p.u.", "Active-power reference"},
          }},
      };

      static_assert(WTGPTA_MANIFEST.complete());
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
