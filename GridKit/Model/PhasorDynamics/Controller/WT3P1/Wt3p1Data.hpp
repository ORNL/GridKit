/**
 * @file Wt3p1Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the WT3P1 pitch-control model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Parameter keys for the WT3P1 pitch-control model.
      enum class Wt3p1Parameters : size_t
      {
        mva,       ///< \f$S^\mathrm{base}\f$ Component power base
        Tp,        ///< \f$T_\theta\f$ Blade response time constant
        Kpp,       ///< \f$K_\mathrm{pp}\f$ Pitch-control proportional gain
        Kip,       ///< \f$K_\mathrm{ip}\f$ Pitch-control integral gain
        Kpc,       ///< \f$K_\mathrm{pc}\f$ Pitch-compensation proportional gain
        Kic,       ///< \f$K_\mathrm{ic}\f$ Pitch-compensation integral gain
        ThetaMin,  ///< \f$\theta^{\min}\f$ Minimum pitch
        ThetaMax,  ///< \f$\theta^{\max}\f$ Maximum pitch
        RThetaMax, ///< \f$R_\theta^{\max}\f$ Pitch rate limit
        Pset,      ///< \f$P_\mathrm{set}\f$ Power setpoint
      };

      /// Buses for the WT3P1 pitch-control model.
      enum class Wt3p1Buses : size_t
      {
      };

      /// Signal inputs for the WT3P1 pitch-control model.
      enum class Wt3p1SignalInputs : size_t
      {
        speedt, ///< Optional turbine speed, absolute per unit signal ID
        wref,   ///< Optional speed reference, absolute per unit signal ID
        pord,   ///< Optional active-power order signal ID
      };

      /// Signal outputs for the WT3P1 pitch-control model.
      enum class Wt3p1SignalOutputs : size_t
      {
        theta, ///< Required blade pitch angle output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Wt3p1MonitorableVariables : size_t
      {
        theta,        ///< Blade pitch angle output
        pitchcontrol, ///< Pitch-control integrator
        pitchcomp,    ///< Pitch-compensation integrator
      };

      /// Initial values for the WT3P1 pitch-control model.
      enum class Wt3p1InitialValues : size_t
      {
        theta,  ///< Blade pitch angle output
        speedt, ///< Turbine speed, absolute per unit
        wref,   ///< Speed reference, absolute per unit
        pord,   ///< Active-power order
      };

      /**
       * @brief Model data for WT3P1: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Wt3p1
       */
      template <typename real_type, typename index_type>
      using Wt3p1Data =
          ComponentData<real_type,
                        index_type,
                        Wt3p1Parameters,
                        Wt3p1Buses,
                        Wt3p1SignalInputs,
                        Wt3p1SignalOutputs,
                        Wt3p1MonitorableVariables,
                        Wt3p1InitialValues>;

      /// Type of the manifest of the WT3P1 data
      using Wt3p1Manifest = ComponentManifest<Wt3p1Parameters,
                                              Wt3p1Buses,
                                              Wt3p1SignalInputs,
                                              Wt3p1SignalOutputs,
                                              Wt3p1MonitorableVariables,
                                              Wt3p1InitialValues>;

      /// Units, symbols and descriptions of the WT3P1 data
      inline constexpr Wt3p1Manifest WT3P1_MANIFEST{
          .class_name     = "Wt3p1",
          .description    = "Type 3 wind-turbine pitch controller with speed control and power compensation",
          .parameters     = {{
              {Wt3p1Parameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {Wt3p1Parameters::Tp, "s", "T_\\theta", "Blade response time constant"},
              {Wt3p1Parameters::Kpp, "deg/p.u.", "K_\\mathrm{pp}", "Pitch-control proportional gain"},
              {Wt3p1Parameters::Kip, "deg/p.u./s", "K_\\mathrm{ip}", "Pitch-control integral gain"},
              {Wt3p1Parameters::Kpc, "deg/p.u.", "K_\\mathrm{pc}", "Pitch-compensation proportional gain"},
              {Wt3p1Parameters::Kic, "deg/p.u./s", "K_\\mathrm{ic}", "Pitch-compensation integral gain"},
              {Wt3p1Parameters::ThetaMin, "deg", "\\theta^{\\min}", "Minimum pitch"},
              {Wt3p1Parameters::ThetaMax, "deg", "\\theta^{\\max}", "Maximum pitch"},
              {Wt3p1Parameters::RThetaMax, "deg/s", "R_\\theta^{\\max}", "Pitch rate limit"},
              {Wt3p1Parameters::Pset, "p.u.", "P_\\mathrm{set}", "Power setpoint"},
          }},
          .buses          = {},
          .inputs         = {{
              {Wt3p1SignalInputs::speedt, "Turbine speed, absolute per unit"},
              {Wt3p1SignalInputs::wref, "Speed reference, absolute per unit"},
              {Wt3p1SignalInputs::pord, "Active-power order, system base"},
          }},
          .outputs        = {{
              {Wt3p1SignalOutputs::theta, "Blade pitch angle output"},
          }},
          .monitors       = {{
              {Wt3p1MonitorableVariables::theta, "deg", "Blade pitch angle output"},
              {Wt3p1MonitorableVariables::pitchcontrol, "deg", "Pitch-control integrator"},
              {Wt3p1MonitorableVariables::pitchcomp, "deg", "Pitch-compensation integrator"},
          }},
          .initial_values = {{
              {Wt3p1InitialValues::theta, "deg", "Blade pitch angle output"},
              {Wt3p1InitialValues::speedt, "p.u.", "Turbine speed, absolute per unit"},
              {Wt3p1InitialValues::wref, "p.u.", "Speed reference, absolute per unit"},
              {Wt3p1InitialValues::pord, "p.u.", "Active-power order"},
          }},
      };

      static_assert(WT3P1_MANIFEST.complete());
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
