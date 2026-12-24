/**
 * @file WndtgeData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the WNDTGE governor model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the WNDTGE governor model.
      enum class WndtgeParameters : size_t
      {
        Trate,  ///< \f$P^\mathrm{rate}\f$ Turbine rating
        Usize,  ///< \f$P_\mathrm{unit}\f$ Unit size
        Spdwl,  ///< \f$v_\mathrm{init}\f$ Initial wind speed
        Tp,     ///< \f$T_p\f$ Pitch time constant
        Tpc,    ///< \f$T_\mathrm{pc}\f$ Power control time constant
        Kpp,    ///< \f$K_\mathrm{pp}\f$ Pitch-control proportional gain
        Kip,    ///< \f$K_\mathrm{ip}\f$ Pitch-control integral gain
        Kptrq,  ///< \f$K_\mathrm{ptrq}\f$ Torque-control proportional gain
        Kitrq,  ///< \f$K_\mathrm{itrq}\f$ Torque-control integral gain
        Kpc,    ///< \f$K_\mathrm{pc}\f$ Pitch-compensation proportional gain
        Kic,    ///< \f$K_\mathrm{ic}\f$ Pitch-compensation integral gain
        PIMax,  ///< \f$\theta^{\max}\f$ Maximum blade pitch
        PIMin,  ///< \f$\theta^{\min}\f$ Minimum blade pitch
        PIRat,  ///< \f$R_\theta\f$ Blade pitch rate limit
        PWmax,  ///< \f$P^{\max}_\mathrm{W}\f$ Maximum power order
        PWmin,  ///< \f$P^{\min}_\mathrm{W}\f$ Minimum power order
        PWrat,  ///< \f$R_P\f$ Power order rate limit
        H,      ///< \f$H\f$ Rotor inertia constant
        Nmass,  ///< \f$N_\mathrm{mass}\f$ Number of masses
        Hg,     ///< \f$H_g\f$ Generator rotor inertia constant
        Ktg,    ///< \f$K_\mathrm{tg}\f$ Shaft stiffness
        Dtg,    ///< \f$D_\mathrm{tg}\f$ Shaft damping
        Wbase,  ///< \f$\omega_\mathrm{base}\f$ Base mechanical speed
        Tw,     ///< \f$T_w\f$ Rate limit washout time constant
        Apcflg, ///< \f$\mathit{apcflg}\f$ Active power control flag
        Tpav,   ///< \f$T_\mathrm{pav}\f$ Filter time constant of the available power
        Pa,     ///< \f$P_a\f$ Active power at Fa
        Pbc,    ///< \f$P_{bc}\f$ Active power at Fb and Fc
        Pd,     ///< \f$P_d\f$ Active power at Fd
        Fa,     ///< \f$F_a\f$ Frequency point a
        Fb,     ///< \f$F_b\f$ Frequency point b
        Fc,     ///< \f$F_c\f$ Frequency point c
        Fd,     ///< \f$F_d\f$ Frequency point d
        Pmax,   ///< \f$P^{\max}\f$ Maximum wind plant power
        Pmin,   ///< \f$P^{\min}\f$ Minimum wind plant power
        Kwi,    ///< \f$K_\mathrm{wi}\f$ WindINERTIA gain
        dbwi,   ///< \f$\mathit{db}_\mathrm{wi}\f$ WindINERTIA deadband
        Tlpwi,  ///< \f$T_\mathrm{lpwi}\f$ WindINERTIA filter time constant
        Twowi,  ///< \f$T_\mathrm{wowi}\f$ WindINERTIA washout time constant
        urlwi,  ///< \f$R_\mathrm{wi}^{\max}\f$ WindINERTIA up rate limit
        drlwi,  ///< \f$R_\mathrm{wi}^{\min}\f$ WindINERTIA down rate limit
        Pmxwi,  ///< \f$P_\mathrm{wi}^{\max}\f$ WindINERTIA maximum power
        Pmnwi,  ///< \f$P_\mathrm{wi}^{\min}\f$ WindINERTIA minimum power
        wfflg,  ///< \f$\mathit{wfflg}\f$ WindFREE flag
        Td1,    ///< \f$T_{d1}\f$ Delay of the active power control output
        Tpset,  ///< \f$T_\mathrm{pset}\f$ Filter time constant of the power setpoint
      };

      /// Buses for the WNDTGE governor model.
      enum class WndtgeBuses : size_t
      {
      };

      /// Signal inputs for the WNDTGE governor model.
      enum class WndtgeSignalInputs : size_t
      {
        pelec, ///< Required electrical power signal ID
        pdbr,  ///< Optional power of the dynamic braking resistor signal ID
        vwind, ///< Optional wind speed signal ID
      };

      /// Signal outputs for the WNDTGE governor model.
      enum class WndtgeSignalOutputs : size_t
      {
        pord,   ///< Required active-power order output signal ID
        speedt, ///< Optional turbine speed output, absolute per unit signal ID
        speedg, ///< Optional generator speed output, absolute per unit signal ID
      };

      /// Variables available through the monitor interface.
      enum class WndtgeMonitorableVariables : size_t
      {
        pord,   ///< Active-power order (system base)
        pmech,  ///< Mechanical power (system base)
        theta,  ///< Blade pitch angle
        speedt, ///< Turbine speed (absolute)
        speedg, ///< Generator speed (absolute)
        wref,   ///< Speed reference (absolute)
        twist,  ///< Shaft angle
      };

      /// Initial values for the WNDTGE governor model.
      enum class WndtgeInitialValues : size_t
      {
        pord,   ///< Active-power order output
        speedt, ///< Turbine speed output, absolute per unit
        speedg, ///< Generator speed output, absolute per unit
        pelec,  ///< Electrical power
        pdbr,   ///< Power of the dynamic braking resistor
        vwind,  ///< Wind speed
        theta,  ///< Blade pitch angle
      };

      /**
       * @brief Model data for WNDTGE: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Wndtge
       */
      template <typename real_type, typename index_type>
      using WndtgeData =
          ComponentData<real_type,
                        index_type,
                        WndtgeParameters,
                        WndtgeBuses,
                        WndtgeSignalInputs,
                        WndtgeSignalOutputs,
                        WndtgeMonitorableVariables,
                        WndtgeInitialValues>;

      /// Type of the manifest of the WNDTGE data
      using WndtgeManifest = ComponentManifest<WndtgeParameters,
                                               WndtgeBuses,
                                               WndtgeSignalInputs,
                                               WndtgeSignalOutputs,
                                               WndtgeMonitorableVariables,
                                               WndtgeInitialValues>;

      /// Units, symbols and descriptions of the WNDTGE data
      inline constexpr WndtgeManifest WNDTGE_MANIFEST{
          .class_name     = "Wndtge",
          .description    = "GE wind-turbine model with wind power, rotor, pitch control and torque control",
          .parameters     = {{
              {WndtgeParameters::Trate, "MW", "P^\\mathrm{rate}", "Turbine rating"},
              {WndtgeParameters::Usize, "MW", "P_\\mathrm{unit}", "Unit size"},
              {WndtgeParameters::Spdwl, "m/s", "v_\\mathrm{init}", "Initial wind speed"},
              {WndtgeParameters::Tp, "s", "T_p", "Pitch time constant"},
              {WndtgeParameters::Tpc, "s", "T_\\mathrm{pc}", "Power control time constant"},
              {WndtgeParameters::Kpp, "deg/p.u.", "K_\\mathrm{pp}", "Pitch-control proportional gain"},
              {WndtgeParameters::Kip, "deg/p.u./s", "K_\\mathrm{ip}", "Pitch-control integral gain"},
              {WndtgeParameters::Kptrq, "p.u.", "K_\\mathrm{ptrq}", "Torque-control proportional gain"},
              {WndtgeParameters::Kitrq, "p.u./s", "K_\\mathrm{itrq}", "Torque-control integral gain"},
              {WndtgeParameters::Kpc, "deg/p.u.", "K_\\mathrm{pc}", "Pitch-compensation proportional gain"},
              {WndtgeParameters::Kic, "deg/p.u./s", "K_\\mathrm{ic}", "Pitch-compensation integral gain"},
              {WndtgeParameters::PIMax, "deg", "\\theta^{\\max}", "Maximum blade pitch"},
              {WndtgeParameters::PIMin, "deg", "\\theta^{\\min}", "Minimum blade pitch"},
              {WndtgeParameters::PIRat, "deg/s", "R_\\theta", "Blade pitch rate limit"},
              {WndtgeParameters::PWmax, "p.u.", "P^{\\max}_\\mathrm{W}", "Maximum power order"},
              {WndtgeParameters::PWmin, "p.u.", "P^{\\min}_\\mathrm{W}", "Minimum power order"},
              {WndtgeParameters::PWrat, "p.u./s", "R_P", "Power order rate limit"},
              {WndtgeParameters::H, "s", "H", "Rotor inertia constant"},
              {WndtgeParameters::Nmass, "integer", "N_\\mathrm{mass}", "Number of masses"},
              {WndtgeParameters::Hg, "s", "H_g", "Generator rotor inertia constant"},
              {WndtgeParameters::Ktg, "p.u./rad", "K_\\mathrm{tg}", "Shaft stiffness"},
              {WndtgeParameters::Dtg, "p.u.", "D_\\mathrm{tg}", "Shaft damping"},
              {WndtgeParameters::Wbase, "rad/s", "\\omega_\\mathrm{base}", "Base mechanical speed"},
              {WndtgeParameters::Tw, "s", "T_w", "Rate limit washout time constant"},
              {WndtgeParameters::Apcflg, "integer", "\\mathit{apcflg}", "Active power control flag"},
              {WndtgeParameters::Tpav, "s", "T_\\mathrm{pav}", "Filter time constant of the available power"},
              {WndtgeParameters::Pa, "p.u.", "P_a", "Active power at Fa"},
              {WndtgeParameters::Pbc, "p.u.", "P_{bc}", "Active power at Fb and Fc"},
              {WndtgeParameters::Pd, "p.u.", "P_d", "Active power at Fd"},
              {WndtgeParameters::Fa, "p.u.", "F_a", "Frequency point a"},
              {WndtgeParameters::Fb, "p.u.", "F_b", "Frequency point b"},
              {WndtgeParameters::Fc, "p.u.", "F_c", "Frequency point c"},
              {WndtgeParameters::Fd, "p.u.", "F_d", "Frequency point d"},
              {WndtgeParameters::Pmax, "p.u.", "P^{\\max}", "Maximum wind plant power"},
              {WndtgeParameters::Pmin, "p.u.", "P^{\\min}", "Minimum wind plant power"},
              {WndtgeParameters::Kwi, "p.u.", "K_\\mathrm{wi}", "WindINERTIA gain"},
              {WndtgeParameters::dbwi, "p.u.", "\\mathit{db}_\\mathrm{wi}", "WindINERTIA deadband"},
              {WndtgeParameters::Tlpwi, "s", "T_\\mathrm{lpwi}", "WindINERTIA filter time constant"},
              {WndtgeParameters::Twowi, "s", "T_\\mathrm{wowi}", "WindINERTIA washout time constant"},
              {WndtgeParameters::urlwi, "p.u./s", "R_\\mathrm{wi}^{\\max}", "WindINERTIA up rate limit"},
              {WndtgeParameters::drlwi, "p.u./s", "R_\\mathrm{wi}^{\\min}", "WindINERTIA down rate limit"},
              {WndtgeParameters::Pmxwi, "p.u.", "P_\\mathrm{wi}^{\\max}", "WindINERTIA maximum power"},
              {WndtgeParameters::Pmnwi, "p.u.", "P_\\mathrm{wi}^{\\min}", "WindINERTIA minimum power"},
              {WndtgeParameters::wfflg, "integer", "\\mathit{wfflg}", "WindFREE flag"},
              {WndtgeParameters::Td1, "s", "T_{d1}", "Delay of the active power control output"},
              {WndtgeParameters::Tpset, "s", "T_\\mathrm{pset}", "Filter time constant of the power setpoint"},
          }},
          .buses          = {},
          .inputs         = {{
              {WndtgeSignalInputs::pelec, "Electrical power, system base"},
              {WndtgeSignalInputs::pdbr, "Power of the dynamic braking resistor, system base"},
              {WndtgeSignalInputs::vwind, "Wind speed"},
          }},
          .outputs        = {{
              {WndtgeSignalOutputs::pord, "Active-power order output"},
              {WndtgeSignalOutputs::speedt, "Turbine speed output, absolute per unit"},
              {WndtgeSignalOutputs::speedg, "Generator speed output, absolute per unit"},
          }},
          .monitors       = {{
              {WndtgeMonitorableVariables::pord, "p.u.", "Active-power order, system base"},
              {WndtgeMonitorableVariables::pmech, "p.u.", "Mechanical power, system base"},
              {WndtgeMonitorableVariables::theta, "deg", "Blade pitch angle"},
              {WndtgeMonitorableVariables::speedt, "p.u.", "Turbine speed, absolute"},
              {WndtgeMonitorableVariables::speedg, "p.u.", "Generator speed, absolute"},
              {WndtgeMonitorableVariables::wref, "p.u.", "Speed reference, absolute"},
              {WndtgeMonitorableVariables::twist, "rad", "Shaft angle"},
          }},
          .initial_values = {{
              {WndtgeInitialValues::pord, "p.u.", "Active-power order output"},
              {WndtgeInitialValues::speedt, "p.u.", "Turbine speed output, absolute per unit"},
              {WndtgeInitialValues::speedg, "p.u.", "Generator speed output, absolute per unit"},
              {WndtgeInitialValues::pelec, "p.u.", "Electrical power"},
              {WndtgeInitialValues::pdbr, "p.u.", "Power of the dynamic braking resistor"},
              {WndtgeInitialValues::vwind, "m/s", "Wind speed"},
              {WndtgeInitialValues::theta, "deg", "Blade pitch angle"},
          }},
      };

      static_assert(WNDTGE_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
