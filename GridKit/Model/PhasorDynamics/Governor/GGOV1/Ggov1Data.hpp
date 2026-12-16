/**
 * @file Ggov1Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief GGOV1 parameters, signal ports, and monitor metadata.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// GGOV1 parameter keys.
      enum class Ggov1Parameters : size_t
      {
        Trate,   ///< \f$P^{\mathrm{rate}}\f$ Optional turbine-rating power base [MW]
        Rselect, ///< \f$I_R\f$ Droop feedback selection [integer]
        Flag,    ///< \f$s_\mathrm{flag}\f$ Fuel-flow speed multiplier selector [binary]
        R,       ///< \f$R\f$ Permanent droop [p.u.]
        Tpelec,  ///< \f$T_\mathrm{pelec}\f$ Electrical-power measurement time constant [s]
        Maxerr,  ///< \f$e^{\max}\f$ Upper limit on the signed governor error [p.u.]
        Minerr,  ///< \f$e^{\min}\f$ Lower limit on the signed governor error [p.u.]
        Kpgov,   ///< \f$K_\mathrm{pgov}\f$ Governor proportional gain [p.u.]
        Kigov,   ///< \f$K_\mathrm{igov}\f$ Governor integral gain [p.u./s]
        Kdgov,   ///< \f$K_\mathrm{dgov}\f$ Governor differential gain [p.u.]
        Tdgov,   ///< \f$T_\mathrm{dgov}\f$ Governor differential time constant [s]
        Vmax,    ///< \f$V^{\max}\f$ Upper governor response limit [p.u.]
        Vmin,    ///< \f$V^{\min}\f$ Lower governor response limit [p.u.]
        Tact,    ///< \f$T_\mathrm{act}\f$ Turbine actuator time constant [s]
        Ropen,   ///< \f$R_\mathrm{open}\f$ Maximum actuator opening rate [p.u./s]
        Rclose,  ///< \f$R_\mathrm{close}\f$ Maximum actuator closing rate [p.u./s]
        Kturb,   ///< \f$K_\mathrm{turb}\f$ Turbine gain [p.u.]
        Wfnl,    ///< \f$W_\mathrm{fnl}\f$ No-load fuel flow [p.u.]
        Tb,      ///< \f$T_B\f$ Turbine lead–lag denominator time constant [s]
        Tc,      ///< \f$T_C\f$ Turbine lead–lag numerator time constant [s]
        Teng,    ///< \f$T_\mathrm{eng}\f$ Engine transport delay (unused in GridKit) [s]
        Tfload,  ///< \f$T_\mathrm{fload}\f$ Load-limiter lag time constant [s]
        Kpload,  ///< \f$K_\mathrm{pload}\f$ Load-limiter proportional gain [p.u.]
        Kiload,  ///< \f$K_\mathrm{iload}\f$ Load-limiter integral gain [p.u./s]
        Ldref,   ///< \f$L_\mathrm{dref}\f$ Load reference [p.u.]
        Dm,      ///< \f$D_\mathrm{m}\f$ Speed dependence of shaft damping or load-limit feedback [p.u.]
        Kimw,    ///< \f$K_\mathrm{imw}\f$ Supervisory load-control integral gain [p.u./s]
        Aset,    ///< \f$A_\mathrm{set}\f$ Acceleration-control reference [p.u./s]
        Ka,      ///< \f$K_A\f$ Acceleration-control gain [p.u.]
        Ta,      ///< \f$T_A\f$ Acceleration measurement time constant [s]
        Ttrack,  ///< \f$T_\mathrm{track}\f$ Fuel command tracking time [s]
        Tsa,     ///< \f$T_\mathrm{sa}\f$ Temperature-detection numerator time constant [s]
        Tsb,     ///< \f$T_\mathrm{sb}\f$ Temperature-detection denominator time constant [s]
        Rup,     ///< \f$R_\mathrm{up}\f$ Upward load-limit ramp rate (unused in PowerWorld) [p.u./s]
        Rdown,   ///< \f$R_\mathrm{down}\f$ Downward load-limit ramp rate (unused in PowerWorld) [p.u./s]
        Km,      ///< \f$K_m\f$ Gas mass flow on system base at unit fuel flow [p.u.]
      };

      /// GGOV1 has signal ports only.
      enum class Ggov1Buses : size_t
      {
      };

      /// Input signals in per unit on system base.
      enum class Ggov1SignalInputs : size_t
      {
        pref,   ///< Governor power reference on system base
        paux,   ///< Auxiliary power reference on system base
        pmwset, ///< Supervisory power setpoint on system base
        pelec,  ///< Electrical active power on system base
        ldref,  ///< Load-limiter reference on system base
        speed,  ///< Machine speed deviation
        m_gas,  ///< Delivered gas injection on system base
      };

      /// Output signals in per unit on system base.
      enum class Ggov1SignalOutputs : size_t
      {
        pmech, ///< Mechanical power on system base
        m_inj, ///< Requested gas injection on system base
      };

      /// Quantities available through the GGOV1 monitor.
      enum class Ggov1MonitorableVariables : size_t
      {
        m_inj,         ///< Requested mass flow on system base
        pmech,         ///< Mechanical-power output
        pelec_meas,    ///< Measured electrical power
        xd,            ///< Governor differential-control state
        xi,            ///< Governor integral-control state
        valve,         ///< Turbine actuator or valve stroke
        turbine_ll,    ///< Turbine lead–lag state
        load_limiter,  ///< Turbine load-limiter state
        load_int,      ///< Turbine load integral-control state
        mw_control,    ///< Supervisory load-control state
        accel_control, ///< Acceleration-control state
        temp_ll,       ///< Temperature-detection lead–lag state
        fsrn,          ///< Normal governor request
        fsra,          ///< Acceleration-control request
        fsrt,          ///< Temperature/load request
        fsr,           ///< Selected governor request
      };

      /// GGOV1 uses the mechanical-power seed from the machine.
      enum class Ggov1InitialValues : size_t
      {
      };

      /// Model data for the GGOV1 turbine-governor.
      template <typename real_type, typename index_type>
      using Ggov1Data = ComponentData<real_type,
                                      index_type,
                                      Ggov1Parameters,
                                      Ggov1Buses,
                                      Ggov1SignalInputs,
                                      Ggov1SignalOutputs,
                                      Ggov1MonitorableVariables,
                                      Ggov1InitialValues>;

      using Ggov1Manifest = ComponentManifest<Ggov1Parameters,
                                              Ggov1Buses,
                                              Ggov1SignalInputs,
                                              Ggov1SignalOutputs,
                                              Ggov1MonitorableVariables,
                                              Ggov1InitialValues>;

      /// Units, symbols, and descriptions for GGOV1 input data and monitors.
      inline constexpr Ggov1Manifest GGOV1_MANIFEST{
          .class_name     = "Ggov1",
          .description    = "General governor-turbine model",
          .parameters     = {{
              {Ggov1Parameters::Trate, "MW", "P^{\\mathrm{rate}}", "Optional turbine-rating power base"},
              {Ggov1Parameters::Rselect, "integer", "I_R", "Droop feedback (1 measured electrical power, 0 none, -1 valve stroke, -2 governor output)"},
              {Ggov1Parameters::Flag, "binary", "s_\\mathrm{flag}", "Fuel-flow speed multiplier selector"},
              {Ggov1Parameters::R, "p.u.", "R", "Permanent droop"},
              {Ggov1Parameters::Tpelec, "s", "T_\\mathrm{pelec}", "Electrical-power measurement time constant"},
              {Ggov1Parameters::Maxerr, "p.u.", "e^{\\max}", "Upper limit on the signed governor error"},
              {Ggov1Parameters::Minerr, "p.u.", "e^{\\min}", "Lower limit on the signed governor error"},
              {Ggov1Parameters::Kpgov, "p.u.", "K_\\mathrm{pgov}", "Governor proportional gain"},
              {Ggov1Parameters::Kigov, "p.u./s", "K_\\mathrm{igov}", "Governor integral gain"},
              {Ggov1Parameters::Kdgov, "p.u.", "K_\\mathrm{dgov}", "Governor differential gain"},
              {Ggov1Parameters::Tdgov, "s", "T_\\mathrm{dgov}", "Governor differential time constant"},
              {Ggov1Parameters::Vmax, "p.u.", "V^{\\max}", "Upper governor response limit"},
              {Ggov1Parameters::Vmin, "p.u.", "V^{\\min}", "Lower governor response limit"},
              {Ggov1Parameters::Tact, "s", "T_\\mathrm{act}", "Turbine actuator time constant"},
              {Ggov1Parameters::Ropen, "p.u./s", "R_\\mathrm{open}", "Maximum actuator opening rate"},
              {Ggov1Parameters::Rclose, "p.u./s", "R_\\mathrm{close}", "Maximum actuator closing rate"},
              {Ggov1Parameters::Kturb, "p.u.", "K_\\mathrm{turb}", "Turbine gain"},
              {Ggov1Parameters::Wfnl, "p.u.", "W_\\mathrm{fnl}", "No-load fuel flow"},
              {Ggov1Parameters::Tb, "s", "T_B", "Turbine lead–lag denominator time constant"},
              {Ggov1Parameters::Tc, "s", "T_C", "Turbine lead–lag numerator time constant"},
              {Ggov1Parameters::Teng, "s", "T_\\mathrm{eng}", "Engine transport delay (unused in GridKit)"},
              {Ggov1Parameters::Tfload, "s", "T_\\mathrm{fload}", "Load-limiter lag time constant"},
              {Ggov1Parameters::Kpload, "p.u.", "K_\\mathrm{pload}", "Load-limiter proportional gain"},
              {Ggov1Parameters::Kiload, "p.u./s", "K_\\mathrm{iload}", "Load-limiter integral gain"},
              {Ggov1Parameters::Ldref, "p.u.", "L_\\mathrm{dref}", "Load reference"},
              {Ggov1Parameters::Dm, "p.u.", "D_\\mathrm{m}", "Speed dependence of shaft damping or load-limit feedback"},
              {Ggov1Parameters::Kimw, "p.u./s", "K_\\mathrm{imw}", "Supervisory load-control integral gain"},
              {Ggov1Parameters::Aset, "p.u./s", "A_\\mathrm{set}", "Acceleration-control reference"},
              {Ggov1Parameters::Ka, "p.u.", "K_A", "Acceleration-control gain"},
              {Ggov1Parameters::Ta, "s", "T_A", "Acceleration measurement time constant"},
              {Ggov1Parameters::Ttrack, "s", "T_\\mathrm{track}", "Fuel command tracking time"},
              {Ggov1Parameters::Tsa, "s", "T_\\mathrm{sa}", "Temperature-detection numerator time constant"},
              {Ggov1Parameters::Tsb, "s", "T_\\mathrm{sb}", "Temperature-detection denominator time constant"},
              {Ggov1Parameters::Rup, "p.u./s", "R_\\mathrm{up}", "Upward load-limit ramp rate (unused in PowerWorld)"},
              {Ggov1Parameters::Rdown, "p.u./s", "R_\\mathrm{down}", "Downward load-limit ramp rate (unused in PowerWorld)"},
              {Ggov1Parameters::Km, "p.u.", "K_m", "Gas mass flow on system base at unit fuel flow"},
          }},
          .buses          = {},
          .inputs         = {{
              {Ggov1SignalInputs::pref, "Governor power reference on system base"},
              {Ggov1SignalInputs::paux, "Auxiliary power reference on system base"},
              {Ggov1SignalInputs::pmwset, "Supervisory power setpoint on system base"},
              {Ggov1SignalInputs::pelec, "Electrical active power on system base"},
              {Ggov1SignalInputs::ldref, "Load-limiter reference on system base"},
              {Ggov1SignalInputs::speed, "Machine speed deviation"},
              {Ggov1SignalInputs::m_gas, "Delivered gas injection on system base"},
          }},
          .outputs        = {{
              {Ggov1SignalOutputs::pmech, "Mechanical power on system base"},
              {Ggov1SignalOutputs::m_inj, "Requested gas injection on system base"},
          }},
          .monitors       = {{
              {Ggov1MonitorableVariables::m_inj, "p.u.", "Requested mass flow on system base"},
              {Ggov1MonitorableVariables::pmech, "p.u.", "Mechanical-power output"},
              {Ggov1MonitorableVariables::pelec_meas, "p.u.", "Measured electrical power"},
              {Ggov1MonitorableVariables::xd, "p.u.", "Governor differential-control state"},
              {Ggov1MonitorableVariables::xi, "p.u.", "Governor integral-control state"},
              {Ggov1MonitorableVariables::valve, "p.u.", "Turbine actuator or valve stroke"},
              {Ggov1MonitorableVariables::turbine_ll, "p.u.", "Turbine lead–lag state"},
              {Ggov1MonitorableVariables::load_limiter, "p.u.", "Turbine load-limiter state"},
              {Ggov1MonitorableVariables::load_int, "p.u.", "Turbine load integral-control state"},
              {Ggov1MonitorableVariables::mw_control, "p.u.", "Supervisory load-control state"},
              {Ggov1MonitorableVariables::accel_control, "p.u.", "Acceleration-control state"},
              {Ggov1MonitorableVariables::temp_ll, "p.u.", "Temperature-detection lead–lag state"},
              {Ggov1MonitorableVariables::fsrn, "p.u.", "Normal governor request"},
              {Ggov1MonitorableVariables::fsra, "p.u.", "Acceleration-control request"},
              {Ggov1MonitorableVariables::fsrt, "p.u.", "Temperature/load request"},
              {Ggov1MonitorableVariables::fsr, "p.u.", "Selected governor request"},
          }},
          .initial_values = {},
      };

      static_assert(GGOV1_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
