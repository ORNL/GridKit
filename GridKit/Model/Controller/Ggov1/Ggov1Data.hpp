/**
 * @file Ggov1Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enumerations and manifest of the GGOV1 turbine-governor data.
 */

#pragma once

#include <cstddef>

#include <GridKit/Model/ComponentManifest.hpp>

namespace GridKit
{
  namespace Model
  {
    namespace Controller
    {
      /// Parameters of a `Ggov1`
      enum class Ggov1Parameters : size_t
      {
        Trate,   ///< Turbine rating
        Rselect, ///< Droop feedback: 1 electrical power, -1 valve stroke, -2 fuel command, 0 none
        Flag,    ///< Fuel flow proportional to speed
        R,       ///< Permanent droop
        Tpelec,  ///< Electrical power measurement time constant
        Maxerr,  ///< Maximum governor error
        Minerr,  ///< Minimum governor error
        Kpgov,   ///< Governor proportional gain
        Kigov,   ///< Governor integral gain
        Kdgov,   ///< Governor derivative gain
        Tdgov,   ///< Governor derivative time constant
        Vmax,    ///< Maximum fuel command
        Vmin,    ///< Minimum fuel command
        Tact,    ///< Actuator time constant
        Kturb,   ///< Turbine gain
        Wfnl,    ///< No-load fuel flow
        Tb,      ///< Turbine lag time constant
        Tc,      ///< Turbine lead time constant
        Teng,    ///< Engine transport delay, which is not supported
        Tfload,  ///< Load limiter time constant
        Kpload,  ///< Load limiter proportional gain
        Kiload,  ///< Load limiter integral gain
        Ldref,   ///< Load limiter reference
        Dm,      ///< Speed sensitivity coefficient
        Ropen,   ///< Maximum valve opening rate
        Rclose,  ///< Maximum valve closing rate
        Kimw,    ///< Supervisory load controller integral gain
        Aset,    ///< Acceleration limiter setpoint
        Ka,      ///< Acceleration limiter gain
        Ta,      ///< Acceleration limiter time constant
        Db,      ///< Speed governor deadband
        Tsa,     ///< Temperature detection lead time constant
        Tsb,     ///< Temperature detection lag time constant
      };

      /// Buses of a `Ggov1`
      enum class Ggov1Buses : size_t
      {
      };

      /// Signal inputs of a `Ggov1`
      enum class Ggov1SignalInputs : size_t
      {
        speed,  ///< Machine speed deviation
        pelec,  ///< Electrical power on system base
        pref,   ///< Load reference on system base
        paux,   ///< Auxiliary power on system base
        pmwset, ///< Supervisory power reference on system base
      };

      /// Signal outputs of a `Ggov1`
      enum class Ggov1SignalOutputs : size_t
      {
        pmech, ///< Mechanical power on system base
      };

      /// Monitorable variables of a `Ggov1`
      enum class Ggov1MonitorableVariables : size_t
      {
        pmech,         ///< Mechanical power on system base
        pelec_meas,    ///< Measured electrical power on component base
        xd,            ///< Governor derivative state
        xi,            ///< Governor integral state
        valve,         ///< Valve stroke
        turbine_ll,    ///< Turbine lead-lag state
        load_limiter,  ///< Load limiter lag state
        load_int,      ///< Load limiter integral state
        mw_control,    ///< Supervisory load control state
        accel_control, ///< Acceleration limiter speed lag state
        temp_ll,       ///< Temperature detection lead-lag state
        fsrn,          ///< Governor fuel request
        fsrt,          ///< Load limiter fuel request
        fsr,           ///< Fuel command
      };

      /// Initial values of a `Ggov1`
      enum class Ggov1InitialValues : size_t
      {
        speed,  ///< Machine speed deviation
        pelec,  ///< Electrical power on system base
        pref,   ///< Load reference on system base
        paux,   ///< Auxiliary power on system base
        pmwset, ///< Supervisory power reference on system base
        pmech,  ///< Mechanical power on system base
      };

      /// Type of the manifest of a `Ggov1`
      using Ggov1Manifest = ComponentManifest<Ggov1Parameters,
                                              Ggov1Buses,
                                              Ggov1SignalInputs,
                                              Ggov1SignalOutputs,
                                              Ggov1MonitorableVariables,
                                              Ggov1InitialValues>;

      /// Units, symbols and descriptions of a `Ggov1`
      inline constexpr Ggov1Manifest GGOV1_MANIFEST{
          .class_name     = "Ggov1",
          .description    = "General purpose turbine-governor model",
          .parameters     = {{
              {Ggov1Parameters::Trate, "MW", "T^\\mathrm{rate}", "Turbine rating"},
              {Ggov1Parameters::Rselect, "-", "I_R", "Droop feedback: 1 electrical power, -1 valve stroke, -2 fuel command, 0 none"},
              {Ggov1Parameters::Flag, "boolean", "s_\\omega", "Fuel flow proportional to speed"},
              {Ggov1Parameters::R, "p.u.", "R", "Permanent droop"},
              {Ggov1Parameters::Tpelec, "s", "T_\\mathrm{pelec}", "Electrical power measurement time constant"},
              {Ggov1Parameters::Maxerr, "p.u.", "e^{\\max}", "Maximum governor error"},
              {Ggov1Parameters::Minerr, "p.u.", "e^{\\min}", "Minimum governor error"},
              {Ggov1Parameters::Kpgov, "p.u.", "K_\\mathrm{pgov}", "Governor proportional gain"},
              {Ggov1Parameters::Kigov, "p.u./s", "K_\\mathrm{igov}", "Governor integral gain"},
              {Ggov1Parameters::Kdgov, "p.u.", "K_\\mathrm{dgov}", "Governor derivative gain"},
              {Ggov1Parameters::Tdgov, "s", "T_\\mathrm{dgov}", "Governor derivative time constant"},
              {Ggov1Parameters::Vmax, "p.u.", "V^{\\max}", "Maximum fuel command"},
              {Ggov1Parameters::Vmin, "p.u.", "V^{\\min}", "Minimum fuel command"},
              {Ggov1Parameters::Tact, "s", "T_\\mathrm{act}", "Actuator time constant"},
              {Ggov1Parameters::Kturb, "p.u.", "K_\\mathrm{turb}", "Turbine gain"},
              {Ggov1Parameters::Wfnl, "p.u.", "W_\\mathrm{fnl}", "No-load fuel flow"},
              {Ggov1Parameters::Tb, "s", "T_B", "Turbine lag time constant"},
              {Ggov1Parameters::Tc, "s", "T_C", "Turbine lead time constant"},
              {Ggov1Parameters::Teng, "s", "T_\\mathrm{eng}", "Engine transport delay, which is not supported"},
              {Ggov1Parameters::Tfload, "s", "T_\\mathrm{fload}", "Load limiter time constant"},
              {Ggov1Parameters::Kpload, "p.u.", "K_\\mathrm{pload}", "Load limiter proportional gain"},
              {Ggov1Parameters::Kiload, "p.u./s", "K_\\mathrm{iload}", "Load limiter integral gain"},
              {Ggov1Parameters::Ldref, "p.u.", "L_\\mathrm{dref}", "Load limiter reference"},
              {Ggov1Parameters::Dm, "p.u.", "D_\\mathrm{m}", "Speed sensitivity coefficient"},
              {Ggov1Parameters::Ropen, "p.u./s", "R_\\mathrm{open}", "Maximum valve opening rate"},
              {Ggov1Parameters::Rclose, "p.u./s", "R_\\mathrm{close}", "Maximum valve closing rate"},
              {Ggov1Parameters::Kimw, "p.u./s", "K_\\mathrm{imw}", "Supervisory load controller integral gain"},
              {Ggov1Parameters::Aset, "p.u./s", "A_\\mathrm{set}", "Acceleration limiter setpoint"},
              {Ggov1Parameters::Ka, "p.u.", "K_A", "Acceleration limiter gain"},
              {Ggov1Parameters::Ta, "s", "T_A", "Acceleration limiter time constant"},
              {Ggov1Parameters::Db, "p.u.", "D_\\mathrm{b}", "Speed governor deadband"},
              {Ggov1Parameters::Tsa, "s", "T_\\mathrm{sa}", "Temperature detection lead time constant"},
              {Ggov1Parameters::Tsb, "s", "T_\\mathrm{sb}", "Temperature detection lag time constant"},
          }},
          .buses          = {},
          .inputs         = {{
              {Ggov1SignalInputs::speed, "Machine speed deviation"},
              {Ggov1SignalInputs::pelec, "Electrical power on system base"},
              {Ggov1SignalInputs::pref, "Load reference on system base"},
              {Ggov1SignalInputs::paux, "Auxiliary power on system base"},
              {Ggov1SignalInputs::pmwset, "Supervisory power reference on system base"},
          }},
          .outputs        = {{
              {Ggov1SignalOutputs::pmech, "Mechanical power on system base"},
          }},
          .monitors       = {{
              {Ggov1MonitorableVariables::pmech, "p.u.", "Mechanical power on system base"},
              {Ggov1MonitorableVariables::pelec_meas, "p.u.", "Measured electrical power on component base"},
              {Ggov1MonitorableVariables::xd, "p.u.", "Governor derivative state"},
              {Ggov1MonitorableVariables::xi, "p.u.", "Governor integral state"},
              {Ggov1MonitorableVariables::valve, "p.u.", "Valve stroke"},
              {Ggov1MonitorableVariables::turbine_ll, "p.u.", "Turbine lead-lag state"},
              {Ggov1MonitorableVariables::load_limiter, "p.u.", "Load limiter lag state"},
              {Ggov1MonitorableVariables::load_int, "p.u.", "Load limiter integral state"},
              {Ggov1MonitorableVariables::mw_control, "p.u.", "Supervisory load control state"},
              {Ggov1MonitorableVariables::accel_control, "p.u.", "Acceleration limiter speed lag state"},
              {Ggov1MonitorableVariables::temp_ll, "p.u.", "Temperature detection lead-lag state"},
              {Ggov1MonitorableVariables::fsrn, "p.u.", "Governor fuel request"},
              {Ggov1MonitorableVariables::fsrt, "p.u.", "Load limiter fuel request"},
              {Ggov1MonitorableVariables::fsr, "p.u.", "Fuel command"},
          }},
          .initial_values = {{
              {Ggov1InitialValues::speed, "p.u.", "Machine speed deviation"},
              {Ggov1InitialValues::pelec, "p.u.", "Electrical power on system base"},
              {Ggov1InitialValues::pref, "p.u.", "Load reference on system base"},
              {Ggov1InitialValues::paux, "p.u.", "Auxiliary power on system base"},
              {Ggov1InitialValues::pmwset, "p.u.", "Supervisory power reference on system base"},
              {Ggov1InitialValues::pmech, "p.u.", "Mechanical power on system base"},
          }},
      };

      static_assert(GGOV1_MANIFEST.complete());
    } // namespace Controller
  } // namespace Model
} // namespace GridKit
