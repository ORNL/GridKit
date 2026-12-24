/**
 * @file Ggov1Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the GGOV1 governor model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the GGOV1 governor model.
      enum class Ggov1Parameters : size_t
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
        dbH,     ///< \f$D_H\f$ Upper speed deadband
        dbL,     ///< \f$D_L\f$ Lower speed deadband
      };

      /// Buses for the GGOV1 governor model.
      enum class Ggov1Buses : size_t
      {
      };

      /// Signal inputs for the GGOV1 governor model.
      enum class Ggov1SignalInputs : size_t
      {
        pref,   ///< Optional governor reference signal ID
        paux,   ///< Optional auxiliary power input signal ID
        pmwset, ///< Optional supervisory MW setpoint signal ID
        pelec,  ///< Optional electrical active power signal ID
        ldref,  ///< Optional external load reference signal ID
        speed,  ///< Optional machine speed deviation signal ID
      };

      /// Signal outputs for the GGOV1 governor model.
      enum class Ggov1SignalOutputs : size_t
      {
        pmech, ///< Required mechanical-power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Ggov1MonitorableVariables : size_t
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

      /// Initial values for the GGOV1 governor model.
      enum class Ggov1InitialValues : size_t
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
       * @brief Model data for GGOV1: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Ggov1
       */
      template <typename real_type, typename index_type>
      using Ggov1Data =
          ComponentData<real_type,
                        index_type,
                        Ggov1Parameters,
                        Ggov1Buses,
                        Ggov1SignalInputs,
                        Ggov1SignalOutputs,
                        Ggov1MonitorableVariables,
                        Ggov1InitialValues>;

      /// Type of the manifest of the GGOV1 data
      using Ggov1Manifest = ComponentManifest<Ggov1Parameters,
                                              Ggov1Buses,
                                              Ggov1SignalInputs,
                                              Ggov1SignalOutputs,
                                              Ggov1MonitorableVariables,
                                              Ggov1InitialValues>;

      /// Units, symbols and descriptions of the GGOV1 data
      inline constexpr Ggov1Manifest GGOV1_MANIFEST{
          .class_name     = "Ggov1",
          .description    = "General governor-turbine model with load, acceleration and temperature limiting",
          .parameters     = {{
              {Ggov1Parameters::Trate, "MW", "P^\\mathrm{rate}", "Turbine-rating power base"},
              {Ggov1Parameters::Rselect, "integer", "I_R", "Droop feedback selector"},
              {Ggov1Parameters::Flag, "integer", "s_\\mathrm{flag}", "Turbine-speed multiplier selector"},
              {Ggov1Parameters::R, "p.u.", "R", "Permanent droop"},
              {Ggov1Parameters::Tpelec, "s", "T_\\mathrm{pelec}", "Electrical-power measurement time constant"},
              {Ggov1Parameters::Maxerr, "p.u.", "e^{\\max}", "Upper limit on the governor error"},
              {Ggov1Parameters::Minerr, "p.u.", "e^{\\min}", "Lower limit on the governor error"},
              {Ggov1Parameters::Kpgov, "p.u.", "K_\\mathrm{pgov}", "Governor proportional gain"},
              {Ggov1Parameters::Kigov, "p.u./s", "K_\\mathrm{igov}", "Governor integral gain"},
              {Ggov1Parameters::Kdgov, "s", "K_\\mathrm{dgov}", "Governor derivative gain"},
              {Ggov1Parameters::Tdgov, "s", "T_\\mathrm{dgov}", "Governor derivative time constant"},
              {Ggov1Parameters::Vmax, "p.u.", "V^{\\max}", "Maximum governor output before actuator"},
              {Ggov1Parameters::Vmin, "p.u.", "V^{\\min}", "Minimum governor output before actuator"},
              {Ggov1Parameters::Tact, "s", "T_\\mathrm{act}", "Turbine actuator time constant"},
              {Ggov1Parameters::Kturb, "p.u.", "K_\\mathrm{turb}", "Turbine gain"},
              {Ggov1Parameters::Wfnl, "p.u.", "W_\\mathrm{fnl}", "No-load fuel flow"},
              {Ggov1Parameters::Tb, "s", "T_B", "Turbine lead-lag denominator time constant"},
              {Ggov1Parameters::Tc, "s", "T_C", "Turbine lead-lag numerator time constant"},
              {Ggov1Parameters::Teng, "s", "T_\\mathrm{eng}", "Engine transport delay"},
              {Ggov1Parameters::Tfload, "s", "T_\\mathrm{fload}", "Load-limiter lag time constant"},
              {Ggov1Parameters::Kpload, "p.u.", "K_\\mathrm{pload}", "Load-limiter proportional gain"},
              {Ggov1Parameters::Kiload, "p.u./s", "K_\\mathrm{iload}", "Load-limiter integral gain"},
              {Ggov1Parameters::Ldref, "p.u.", "L_\\mathrm{dref}", "Load reference"},
              {Ggov1Parameters::Dm, "p.u.", "D_\\mathrm{m}", "Speed sensitivity coefficient"},
              {Ggov1Parameters::Ropen, "p.u./s", "R_\\mathrm{open}", "Maximum actuator opening rate"},
              {Ggov1Parameters::Rclose, "p.u./s", "R_\\mathrm{close}", "Maximum actuator closing rate"},
              {Ggov1Parameters::Kimw, "p.u./s", "K_\\mathrm{imw}", "Supervisory load-control integral gain"},
              {Ggov1Parameters::Aset, "p.u./s", "A_\\mathrm{set}", "Acceleration-control reference"},
              {Ggov1Parameters::Ka, "p.u.", "K_A", "Acceleration-control gain"},
              {Ggov1Parameters::Ta, "s", "T_A", "Acceleration-control time constant"},
              {Ggov1Parameters::Db, "p.u.", "D_B", "Governor error deadband half-width"},
              {Ggov1Parameters::Tsa, "s", "T_\\mathrm{sa}", "Temperature-detection numerator time constant"},
              {Ggov1Parameters::Tsb, "s", "T_\\mathrm{sb}", "Temperature-detection denominator time constant"},
              {Ggov1Parameters::Rup, "p.u./s", "R_\\mathrm{up}", "Upward ramp of the load limit"},
              {Ggov1Parameters::Rdown, "p.u./s", "R_\\mathrm{down}", "Downward ramp of the load limit"},
              {Ggov1Parameters::dbH, "p.u.", "D_H", "Upper speed deadband"},
              {Ggov1Parameters::dbL, "p.u.", "D_L", "Lower speed deadband"},
          }},
          .buses          = {},
          .inputs         = {{
              {Ggov1SignalInputs::pref, "Governor reference, system base"},
              {Ggov1SignalInputs::paux, "Auxiliary power input, system base"},
              {Ggov1SignalInputs::pmwset, "Supervisory MW setpoint, system base"},
              {Ggov1SignalInputs::pelec, "Electrical active power, system base"},
              {Ggov1SignalInputs::ldref, "External load reference, system base"},
              {Ggov1SignalInputs::speed, "Machine speed deviation"},
          }},
          .outputs        = {{
              {Ggov1SignalOutputs::pmech, "Mechanical-power output"},
          }},
          .monitors       = {{
              {Ggov1MonitorableVariables::pmech, "p.u.", "Mechanical-power output, system base"},
              {Ggov1MonitorableVariables::pelec_meas, "p.u.", "Measured electrical power, component base"},
              {Ggov1MonitorableVariables::xd, "p.u.", "Governor differential-control state"},
              {Ggov1MonitorableVariables::xi, "p.u.", "Governor integral-control state, component base"},
              {Ggov1MonitorableVariables::valve, "p.u.", "Turbine actuator or valve stroke, component base"},
              {Ggov1MonitorableVariables::turbine_ll, "p.u.", "Turbine lead-lag state, component base"},
              {Ggov1MonitorableVariables::load_limiter, "p.u.", "Turbine load-limiter state, component base"},
              {Ggov1MonitorableVariables::load_int, "p.u.", "Turbine load integral-control state, component base"},
              {Ggov1MonitorableVariables::mw_control, "p.u.", "Supervisory load-control state"},
              {Ggov1MonitorableVariables::accel_control, "p.u.", "Acceleration-control state"},
              {Ggov1MonitorableVariables::temp_ll, "p.u.", "Temperature-detection lead-lag state, component base"},
              {Ggov1MonitorableVariables::fsrn, "p.u.", "Normal governor request, component base"},
              {Ggov1MonitorableVariables::fsra, "p.u.", "Acceleration-control request, component base"},
              {Ggov1MonitorableVariables::fsrt, "p.u.", "Temperature/load request, component base"},
              {Ggov1MonitorableVariables::fsr, "p.u.", "Selected governor request, component base"},
          }},
          .initial_values = {{
              {Ggov1InitialValues::pmech, "p.u.", "Mechanical-power output"},
              {Ggov1InitialValues::paux, "p.u.", "Auxiliary power input"},
              {Ggov1InitialValues::pelec, "p.u.", "Electrical active power"},
              {Ggov1InitialValues::ldref, "p.u.", "External load reference"},
              {Ggov1InitialValues::speed, "p.u.", "Machine speed deviation"},
              {Ggov1InitialValues::pref, "p.u.", "Governor reference"},
              {Ggov1InitialValues::pmwset, "p.u.", "Supervisory MW setpoint"},
          }},
      };

      static_assert(GGOV1_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
