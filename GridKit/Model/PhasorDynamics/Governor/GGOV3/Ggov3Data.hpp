/**
 * @file Ggov3Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the GGOV3 governor model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the GGOV3 governor model.
      enum class Ggov3Parameters : size_t
      {
        Trate,   ///< \f$P^\mathrm{rate}\f$ Turbine-rating power base
        Rselect, ///< \f$I_R\f$ Droop feedback selector
        Flag,    ///< \f$s_\mathrm{flag}\f$ Turbine-speed multiplier selector
        R,       ///< \f$R\f$ Permanent droop
        Tpelec,  ///< \f$T_\mathrm{pelec}\f$ Electrical-power measurement time constant
        Maxerr,  ///< \f$e^{\max}\f$ Upper limit on the governor error
        Minerr,  ///< \f$e^{\min}\f$ Lower limit on the governor error
        Kpgov,   ///< \f$K_\mathrm{pgov}\f$ Governor proportional gain
        Kigov,   ///< \f$K_\mathrm{igov}\f$ Governor integral gain
        Kdgov,   ///< \f$K_\mathrm{dgov}\f$ Governor derivative gain
        Tdgov,   ///< \f$T_\mathrm{dgov}\f$ Governor derivative time constant
        Vmax,    ///< \f$V^{\max}\f$ Maximum governor output before actuator
        Vmin,    ///< \f$V^{\min}\f$ Minimum governor output before actuator
        Tact,    ///< \f$T_\mathrm{act}\f$ Turbine actuator time constant
        Kturb,   ///< \f$K_\mathrm{turb}\f$ Turbine gain
        Wfnl,    ///< \f$W_\mathrm{fnl}\f$ No-load fuel flow
        Tb,      ///< \f$T_B\f$ Turbine lead-lag denominator time constant
        Tc,      ///< \f$T_C\f$ Turbine lead-lag numerator time constant
        Teng,    ///< \f$T_\mathrm{eng}\f$ Engine transport delay
        Tfload,  ///< \f$T_\mathrm{fload}\f$ Load-limiter lag time constant
        Kpload,  ///< \f$K_\mathrm{pload}\f$ Load-limiter proportional gain
        Kiload,  ///< \f$K_\mathrm{iload}\f$ Load-limiter integral gain
        Ldref,   ///< \f$L_\mathrm{dref}\f$ Load reference
        Dm,      ///< \f$D_\mathrm{m}\f$ Speed sensitivity coefficient
        Ropen,   ///< \f$R_\mathrm{open}\f$ Maximum actuator opening rate
        Rclose,  ///< \f$R_\mathrm{close}\f$ Maximum actuator closing rate
        Kimw,    ///< \f$K_\mathrm{imw}\f$ Supervisory load-control integral gain
        Aset,    ///< \f$A_\mathrm{set}\f$ Acceleration-control reference
        Ka,      ///< \f$K_A\f$ Acceleration-control gain
        Ta,      ///< \f$T_A\f$ Acceleration-control time constant
        Db,      ///< \f$D_B\f$ Governor error deadband half-width
        Tsa,     ///< \f$T_\mathrm{sa}\f$ Temperature-detection numerator time constant
        Tsb,     ///< \f$T_\mathrm{sb}\f$ Temperature-detection denominator time constant
        Rup,     ///< \f$R_\mathrm{up}\f$ Upward ramp of the load limit
        Rdown,   ///< \f$R_\mathrm{down}\f$ Downward ramp of the load limit
        Tbd,     ///< \f$T_\mathrm{bd}\f$ Undocumented lag time constant
        Tcd,     ///< \f$T_\mathrm{cd}\f$ Undocumented lead time constant
        ffa,     ///< \f$a_f\f$ Lower breakpoint of the speed filter
        ffb,     ///< \f$b_f\f$ Upper breakpoint of the speed filter
        ffc,     ///< \f$c_f\f$ Slope of the speed filter between the breakpoints
        dnrate,  ///< \f$R_n\f$ Rate limit of the perceived speed
        dnhi,    ///< \f$n^{\max}\f$ Upper limit of the perceived speed
        dnlo,    ///< \f$n^{\min}\f$ Lower limit of the perceived speed
        t1,      ///< \f$t^{(1)}\f$ Breakpoint time 1 of the speed playback
        t2,      ///< \f$t^{(2)}\f$ Breakpoint time 2 of the speed playback
        t3,      ///< \f$t^{(3)}\f$ Breakpoint time 3 of the speed playback
        t4,      ///< \f$t^{(4)}\f$ Breakpoint time 4 of the speed playback
        t5,      ///< \f$t^{(5)}\f$ Breakpoint time 5 of the speed playback
        n1,      ///< \f$n^{(1)}\f$ Perceived speed at breakpoint time 1
        n2,      ///< \f$n^{(2)}\f$ Perceived speed at breakpoint time 2
        n3,      ///< \f$n^{(3)}\f$ Perceived speed at breakpoint time 3
        n4,      ///< \f$n^{(4)}\f$ Perceived speed at breakpoint time 4
        n5,      ///< \f$n^{(5)}\f$ Perceived speed at breakpoint time 5
      };

      /// Buses for the GGOV3 governor model.
      enum class Ggov3Buses : size_t
      {
      };

      /// Signal inputs for the GGOV3 governor model.
      enum class Ggov3SignalInputs : size_t
      {
        pref,   ///< Optional governor reference signal ID
        paux,   ///< Optional auxiliary power input signal ID
        pmwset, ///< Optional supervisory MW setpoint signal ID
        pelec,  ///< Optional electrical active power signal ID
        ldref,  ///< Optional external load reference signal ID
        speed,  ///< Optional machine speed deviation signal ID
      };

      /// Signal outputs for the GGOV3 governor model.
      enum class Ggov3SignalOutputs : size_t
      {
        pmech, ///< Required mechanical-power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Ggov3MonitorableVariables : size_t
      {
        pmech,         ///< Mechanical-power output (system base)
        pelec_meas,    ///< Measured electrical power (component base)
        xd,            ///< Governor differential-control state
        xi,            ///< Governor integral-control state (component base)
        valve,         ///< Turbine actuator or valve stroke (component base)
        turbine_ll,    ///< Turbine lead-lag state (component base)
        load_limiter,  ///< Turbine load-limiter state (component base)
        load_int,      ///< Turbine load integral-control state (component base)
        mw_control,    ///< Supervisory load-control state
        accel_control, ///< Acceleration-control state
        temp_ll,       ///< Temperature-detection lead-lag state (component base)
        fsrn,          ///< Normal governor request (component base)
        fsra,          ///< Acceleration-control request (component base)
        fsrt,          ///< Temperature/load request (component base)
        fsr,           ///< Selected governor request (component base)
      };

      /// Initial values for the GGOV3 governor model.
      enum class Ggov3InitialValues : size_t
      {
        pmech,  ///< Mechanical-power output
        paux,   ///< Auxiliary power input
        pelec,  ///< Electrical active power
        ldref,  ///< External load reference
        speed,  ///< Machine speed deviation
        pref,   ///< Governor reference
        pmwset, ///< Supervisory MW setpoint
      };

      /**
       * @brief Model data for GGOV3: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Ggov3
       */
      template <typename real_type, typename index_type>
      using Ggov3Data =
          ComponentData<real_type,
                        index_type,
                        Ggov3Parameters,
                        Ggov3Buses,
                        Ggov3SignalInputs,
                        Ggov3SignalOutputs,
                        Ggov3MonitorableVariables,
                        Ggov3InitialValues>;

      /// Type of the manifest of the GGOV3 data
      using Ggov3Manifest = ComponentManifest<Ggov3Parameters,
                                              Ggov3Buses,
                                              Ggov3SignalInputs,
                                              Ggov3SignalOutputs,
                                              Ggov3MonitorableVariables,
                                              Ggov3InitialValues>;

      /// Units, symbols and descriptions of the GGOV3 data
      inline constexpr Ggov3Manifest GGOV3_MANIFEST{
          .class_name     = "Ggov3",
          .description    = "General governor-turbine model with a nonlinear speed filter",
          .parameters     = {{
              {Ggov3Parameters::Trate, "MW", "P^\\mathrm{rate}", "Turbine-rating power base"},
              {Ggov3Parameters::Rselect, "integer", "I_R", "Droop feedback selector"},
              {Ggov3Parameters::Flag, "integer", "s_\\mathrm{flag}", "Turbine-speed multiplier selector"},
              {Ggov3Parameters::R, "p.u.", "R", "Permanent droop"},
              {Ggov3Parameters::Tpelec, "s", "T_\\mathrm{pelec}", "Electrical-power measurement time constant"},
              {Ggov3Parameters::Maxerr, "p.u.", "e^{\\max}", "Upper limit on the governor error"},
              {Ggov3Parameters::Minerr, "p.u.", "e^{\\min}", "Lower limit on the governor error"},
              {Ggov3Parameters::Kpgov, "p.u.", "K_\\mathrm{pgov}", "Governor proportional gain"},
              {Ggov3Parameters::Kigov, "p.u./s", "K_\\mathrm{igov}", "Governor integral gain"},
              {Ggov3Parameters::Kdgov, "s", "K_\\mathrm{dgov}", "Governor derivative gain"},
              {Ggov3Parameters::Tdgov, "s", "T_\\mathrm{dgov}", "Governor derivative time constant"},
              {Ggov3Parameters::Vmax, "p.u.", "V^{\\max}", "Maximum governor output before actuator"},
              {Ggov3Parameters::Vmin, "p.u.", "V^{\\min}", "Minimum governor output before actuator"},
              {Ggov3Parameters::Tact, "s", "T_\\mathrm{act}", "Turbine actuator time constant"},
              {Ggov3Parameters::Kturb, "p.u.", "K_\\mathrm{turb}", "Turbine gain"},
              {Ggov3Parameters::Wfnl, "p.u.", "W_\\mathrm{fnl}", "No-load fuel flow"},
              {Ggov3Parameters::Tb, "s", "T_B", "Turbine lead-lag denominator time constant"},
              {Ggov3Parameters::Tc, "s", "T_C", "Turbine lead-lag numerator time constant"},
              {Ggov3Parameters::Teng, "s", "T_\\mathrm{eng}", "Engine transport delay"},
              {Ggov3Parameters::Tfload, "s", "T_\\mathrm{fload}", "Load-limiter lag time constant"},
              {Ggov3Parameters::Kpload, "p.u.", "K_\\mathrm{pload}", "Load-limiter proportional gain"},
              {Ggov3Parameters::Kiload, "p.u./s", "K_\\mathrm{iload}", "Load-limiter integral gain"},
              {Ggov3Parameters::Ldref, "p.u.", "L_\\mathrm{dref}", "Load reference"},
              {Ggov3Parameters::Dm, "p.u.", "D_\\mathrm{m}", "Speed sensitivity coefficient"},
              {Ggov3Parameters::Ropen, "p.u./s", "R_\\mathrm{open}", "Maximum actuator opening rate"},
              {Ggov3Parameters::Rclose, "p.u./s", "R_\\mathrm{close}", "Maximum actuator closing rate"},
              {Ggov3Parameters::Kimw, "p.u./s", "K_\\mathrm{imw}", "Supervisory load-control integral gain"},
              {Ggov3Parameters::Aset, "p.u./s", "A_\\mathrm{set}", "Acceleration-control reference"},
              {Ggov3Parameters::Ka, "p.u.", "K_A", "Acceleration-control gain"},
              {Ggov3Parameters::Ta, "s", "T_A", "Acceleration-control time constant"},
              {Ggov3Parameters::Db, "p.u.", "D_B", "Governor error deadband half-width"},
              {Ggov3Parameters::Tsa, "s", "T_\\mathrm{sa}", "Temperature-detection numerator time constant"},
              {Ggov3Parameters::Tsb, "s", "T_\\mathrm{sb}", "Temperature-detection denominator time constant"},
              {Ggov3Parameters::Rup, "p.u./s", "R_\\mathrm{up}", "Upward ramp of the load limit"},
              {Ggov3Parameters::Rdown, "p.u./s", "R_\\mathrm{down}", "Downward ramp of the load limit"},
              {Ggov3Parameters::Tbd, "s", "T_\\mathrm{bd}", "Undocumented lag time constant"},
              {Ggov3Parameters::Tcd, "s", "T_\\mathrm{cd}", "Undocumented lead time constant"},
              {Ggov3Parameters::ffa, "p.u.", "a_f", "Lower breakpoint of the speed filter"},
              {Ggov3Parameters::ffb, "p.u.", "b_f", "Upper breakpoint of the speed filter"},
              {Ggov3Parameters::ffc, "p.u.", "c_f", "Slope of the speed filter between the breakpoints"},
              {Ggov3Parameters::dnrate, "p.u./s", "R_n", "Rate limit of the perceived speed"},
              {Ggov3Parameters::dnhi, "p.u.", "n^{\\max}", "Upper limit of the perceived speed"},
              {Ggov3Parameters::dnlo, "p.u.", "n^{\\min}", "Lower limit of the perceived speed"},
              {Ggov3Parameters::t1, "s", "t^{(1)}", "Breakpoint time 1 of the speed playback"},
              {Ggov3Parameters::t2, "s", "t^{(2)}", "Breakpoint time 2 of the speed playback"},
              {Ggov3Parameters::t3, "s", "t^{(3)}", "Breakpoint time 3 of the speed playback"},
              {Ggov3Parameters::t4, "s", "t^{(4)}", "Breakpoint time 4 of the speed playback"},
              {Ggov3Parameters::t5, "s", "t^{(5)}", "Breakpoint time 5 of the speed playback"},
              {Ggov3Parameters::n1, "p.u.", "n^{(1)}", "Perceived speed at breakpoint time 1"},
              {Ggov3Parameters::n2, "p.u.", "n^{(2)}", "Perceived speed at breakpoint time 2"},
              {Ggov3Parameters::n3, "p.u.", "n^{(3)}", "Perceived speed at breakpoint time 3"},
              {Ggov3Parameters::n4, "p.u.", "n^{(4)}", "Perceived speed at breakpoint time 4"},
              {Ggov3Parameters::n5, "p.u.", "n^{(5)}", "Perceived speed at breakpoint time 5"},
          }},
          .buses          = {},
          .inputs         = {{
              {Ggov3SignalInputs::pref, "Governor reference, system base"},
              {Ggov3SignalInputs::paux, "Auxiliary power input, system base"},
              {Ggov3SignalInputs::pmwset, "Supervisory MW setpoint, system base"},
              {Ggov3SignalInputs::pelec, "Electrical active power, system base"},
              {Ggov3SignalInputs::ldref, "External load reference, system base"},
              {Ggov3SignalInputs::speed, "Machine speed deviation"},
          }},
          .outputs        = {{
              {Ggov3SignalOutputs::pmech, "Mechanical-power output"},
          }},
          .monitors       = {{
              {Ggov3MonitorableVariables::pmech, "p.u.", "Mechanical-power output, system base"},
              {Ggov3MonitorableVariables::pelec_meas, "p.u.", "Measured electrical power, component base"},
              {Ggov3MonitorableVariables::xd, "p.u.", "Governor differential-control state"},
              {Ggov3MonitorableVariables::xi, "p.u.", "Governor integral-control state, component base"},
              {Ggov3MonitorableVariables::valve, "p.u.", "Turbine actuator or valve stroke, component base"},
              {Ggov3MonitorableVariables::turbine_ll, "p.u.", "Turbine lead-lag state, component base"},
              {Ggov3MonitorableVariables::load_limiter, "p.u.", "Turbine load-limiter state, component base"},
              {Ggov3MonitorableVariables::load_int, "p.u.", "Turbine load integral-control state, component base"},
              {Ggov3MonitorableVariables::mw_control, "p.u.", "Supervisory load-control state"},
              {Ggov3MonitorableVariables::accel_control, "p.u.", "Acceleration-control state"},
              {Ggov3MonitorableVariables::temp_ll, "p.u.", "Temperature-detection lead-lag state, component base"},
              {Ggov3MonitorableVariables::fsrn, "p.u.", "Normal governor request, component base"},
              {Ggov3MonitorableVariables::fsra, "p.u.", "Acceleration-control request, component base"},
              {Ggov3MonitorableVariables::fsrt, "p.u.", "Temperature/load request, component base"},
              {Ggov3MonitorableVariables::fsr, "p.u.", "Selected governor request, component base"},
          }},
          .initial_values = {{
              {Ggov3InitialValues::pmech, "p.u.", "Mechanical-power output"},
              {Ggov3InitialValues::paux, "p.u.", "Auxiliary power input"},
              {Ggov3InitialValues::pelec, "p.u.", "Electrical active power"},
              {Ggov3InitialValues::ldref, "p.u.", "External load reference"},
              {Ggov3InitialValues::speed, "p.u.", "Machine speed deviation"},
              {Ggov3InitialValues::pref, "p.u.", "Governor reference"},
              {Ggov3InitialValues::pmwset, "p.u.", "Supervisory MW setpoint"},
          }},
      };

      static_assert(GGOV3_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
