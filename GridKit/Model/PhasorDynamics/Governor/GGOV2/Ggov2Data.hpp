/**
 * @file Ggov2Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the GGOV2 governor model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the GGOV2 governor model.
      enum class Ggov2Parameters : size_t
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
        Prate,   ///< \f$R_\mathrm{P}\f$ Ramp rate of the frequency-dependent limit
        Flim1,   ///< \f$F_\mathrm{lim}^{(1)}\f$ Frequency threshold 1
        Plim1,   ///< \f$P_\mathrm{lim}^{(1)}\f$ Limit below threshold 1
        Flim2,   ///< \f$F_\mathrm{lim}^{(2)}\f$ Frequency threshold 2
        Plim2,   ///< \f$P_\mathrm{lim}^{(2)}\f$ Limit below threshold 2
        Flim3,   ///< \f$F_\mathrm{lim}^{(3)}\f$ Frequency threshold 3
        Plim3,   ///< \f$P_\mathrm{lim}^{(3)}\f$ Limit below threshold 3
        Flim4,   ///< \f$F_\mathrm{lim}^{(4)}\f$ Frequency threshold 4
        Plim4,   ///< \f$P_\mathrm{lim}^{(4)}\f$ Limit below threshold 4
        Flim5,   ///< \f$F_\mathrm{lim}^{(5)}\f$ Frequency threshold 5
        Plim5,   ///< \f$P_\mathrm{lim}^{(5)}\f$ Limit below threshold 5
        Flim6,   ///< \f$F_\mathrm{lim}^{(6)}\f$ Frequency threshold 6
        Plim6,   ///< \f$P_\mathrm{lim}^{(6)}\f$ Limit below threshold 6
        Flim7,   ///< \f$F_\mathrm{lim}^{(7)}\f$ Frequency threshold 7
        Plim7,   ///< \f$P_\mathrm{lim}^{(7)}\f$ Limit below threshold 7
        Flim8,   ///< \f$F_\mathrm{lim}^{(8)}\f$ Frequency threshold 8
        Plim8,   ///< \f$P_\mathrm{lim}^{(8)}\f$ Limit below threshold 8
        Flim9,   ///< \f$F_\mathrm{lim}^{(9)}\f$ Frequency threshold 9
        Plim9,   ///< \f$P_\mathrm{lim}^{(9)}\f$ Limit below threshold 9
        Flim10,  ///< \f$F_\mathrm{lim}^{(10)}\f$ Frequency threshold 10
        Plim10,  ///< \f$P_\mathrm{lim}^{(10)}\f$ Limit below threshold 10
      };

      /// Buses for the GGOV2 governor model.
      enum class Ggov2Buses : size_t
      {
      };

      /// Signal inputs for the GGOV2 governor model.
      enum class Ggov2SignalInputs : size_t
      {
        pref,   ///< Optional governor reference signal ID
        paux,   ///< Optional auxiliary power input signal ID
        pmwset, ///< Optional supervisory MW setpoint signal ID
        pelec,  ///< Optional electrical active power signal ID
        ldref,  ///< Optional external load reference signal ID
        speed,  ///< Optional machine speed deviation signal ID
      };

      /// Signal outputs for the GGOV2 governor model.
      enum class Ggov2SignalOutputs : size_t
      {
        pmech, ///< Required mechanical-power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Ggov2MonitorableVariables : size_t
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
        vlim,          ///< Frequency-dependent valve limit (component base)
      };

      /// Initial values for the GGOV2 governor model.
      enum class Ggov2InitialValues : size_t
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
       * @brief Model data for GGOV2: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Ggov2
       */
      template <typename real_type, typename index_type>
      using Ggov2Data =
          ComponentData<real_type,
                        index_type,
                        Ggov2Parameters,
                        Ggov2Buses,
                        Ggov2SignalInputs,
                        Ggov2SignalOutputs,
                        Ggov2MonitorableVariables,
                        Ggov2InitialValues>;

      /// Type of the manifest of the GGOV2 data
      using Ggov2Manifest = ComponentManifest<Ggov2Parameters,
                                              Ggov2Buses,
                                              Ggov2SignalInputs,
                                              Ggov2SignalOutputs,
                                              Ggov2MonitorableVariables,
                                              Ggov2InitialValues>;

      /// Units, symbols and descriptions of the GGOV2 data
      inline constexpr Ggov2Manifest GGOV2_MANIFEST{
          .class_name     = "Ggov2",
          .description    = "General governor-turbine model with a frequency-dependent valve limit",
          .parameters     = {{
              {Ggov2Parameters::Trate, "MW", "P^\\mathrm{rate}", "Turbine-rating power base"},
              {Ggov2Parameters::Rselect, "integer", "I_R", "Droop feedback selector"},
              {Ggov2Parameters::Flag, "integer", "s_\\mathrm{flag}", "Turbine-speed multiplier selector"},
              {Ggov2Parameters::R, "p.u.", "R", "Permanent droop"},
              {Ggov2Parameters::Tpelec, "s", "T_\\mathrm{pelec}", "Electrical-power measurement time constant"},
              {Ggov2Parameters::Maxerr, "p.u.", "e^{\\max}", "Upper limit on the governor error"},
              {Ggov2Parameters::Minerr, "p.u.", "e^{\\min}", "Lower limit on the governor error"},
              {Ggov2Parameters::Kpgov, "p.u.", "K_\\mathrm{pgov}", "Governor proportional gain"},
              {Ggov2Parameters::Kigov, "p.u./s", "K_\\mathrm{igov}", "Governor integral gain"},
              {Ggov2Parameters::Kdgov, "s", "K_\\mathrm{dgov}", "Governor derivative gain"},
              {Ggov2Parameters::Tdgov, "s", "T_\\mathrm{dgov}", "Governor derivative time constant"},
              {Ggov2Parameters::Vmax, "p.u.", "V^{\\max}", "Maximum governor output before actuator"},
              {Ggov2Parameters::Vmin, "p.u.", "V^{\\min}", "Minimum governor output before actuator"},
              {Ggov2Parameters::Tact, "s", "T_\\mathrm{act}", "Turbine actuator time constant"},
              {Ggov2Parameters::Kturb, "p.u.", "K_\\mathrm{turb}", "Turbine gain"},
              {Ggov2Parameters::Wfnl, "p.u.", "W_\\mathrm{fnl}", "No-load fuel flow"},
              {Ggov2Parameters::Tb, "s", "T_B", "Turbine lead-lag denominator time constant"},
              {Ggov2Parameters::Tc, "s", "T_C", "Turbine lead-lag numerator time constant"},
              {Ggov2Parameters::Teng, "s", "T_\\mathrm{eng}", "Engine transport delay"},
              {Ggov2Parameters::Tfload, "s", "T_\\mathrm{fload}", "Load-limiter lag time constant"},
              {Ggov2Parameters::Kpload, "p.u.", "K_\\mathrm{pload}", "Load-limiter proportional gain"},
              {Ggov2Parameters::Kiload, "p.u./s", "K_\\mathrm{iload}", "Load-limiter integral gain"},
              {Ggov2Parameters::Ldref, "p.u.", "L_\\mathrm{dref}", "Load reference"},
              {Ggov2Parameters::Dm, "p.u.", "D_\\mathrm{m}", "Speed sensitivity coefficient"},
              {Ggov2Parameters::Ropen, "p.u./s", "R_\\mathrm{open}", "Maximum actuator opening rate"},
              {Ggov2Parameters::Rclose, "p.u./s", "R_\\mathrm{close}", "Maximum actuator closing rate"},
              {Ggov2Parameters::Kimw, "p.u./s", "K_\\mathrm{imw}", "Supervisory load-control integral gain"},
              {Ggov2Parameters::Aset, "p.u./s", "A_\\mathrm{set}", "Acceleration-control reference"},
              {Ggov2Parameters::Ka, "p.u.", "K_A", "Acceleration-control gain"},
              {Ggov2Parameters::Ta, "s", "T_A", "Acceleration-control time constant"},
              {Ggov2Parameters::Db, "p.u.", "D_B", "Governor error deadband half-width"},
              {Ggov2Parameters::Tsa, "s", "T_\\mathrm{sa}", "Temperature-detection numerator time constant"},
              {Ggov2Parameters::Tsb, "s", "T_\\mathrm{sb}", "Temperature-detection denominator time constant"},
              {Ggov2Parameters::Rup, "p.u./s", "R_\\mathrm{up}", "Upward ramp of the load limit"},
              {Ggov2Parameters::Rdown, "p.u./s", "R_\\mathrm{down}", "Downward ramp of the load limit"},
              {Ggov2Parameters::Prate, "p.u./s", "R_\\mathrm{P}", "Ramp rate of the frequency-dependent limit"},
              {Ggov2Parameters::Flim1, "Hz", "F_\\mathrm{lim}^{(1)}", "Frequency threshold 1"},
              {Ggov2Parameters::Plim1, "p.u.", "P_\\mathrm{lim}^{(1)}", "Limit below threshold 1"},
              {Ggov2Parameters::Flim2, "Hz", "F_\\mathrm{lim}^{(2)}", "Frequency threshold 2"},
              {Ggov2Parameters::Plim2, "p.u.", "P_\\mathrm{lim}^{(2)}", "Limit below threshold 2"},
              {Ggov2Parameters::Flim3, "Hz", "F_\\mathrm{lim}^{(3)}", "Frequency threshold 3"},
              {Ggov2Parameters::Plim3, "p.u.", "P_\\mathrm{lim}^{(3)}", "Limit below threshold 3"},
              {Ggov2Parameters::Flim4, "Hz", "F_\\mathrm{lim}^{(4)}", "Frequency threshold 4"},
              {Ggov2Parameters::Plim4, "p.u.", "P_\\mathrm{lim}^{(4)}", "Limit below threshold 4"},
              {Ggov2Parameters::Flim5, "Hz", "F_\\mathrm{lim}^{(5)}", "Frequency threshold 5"},
              {Ggov2Parameters::Plim5, "p.u.", "P_\\mathrm{lim}^{(5)}", "Limit below threshold 5"},
              {Ggov2Parameters::Flim6, "Hz", "F_\\mathrm{lim}^{(6)}", "Frequency threshold 6"},
              {Ggov2Parameters::Plim6, "p.u.", "P_\\mathrm{lim}^{(6)}", "Limit below threshold 6"},
              {Ggov2Parameters::Flim7, "Hz", "F_\\mathrm{lim}^{(7)}", "Frequency threshold 7"},
              {Ggov2Parameters::Plim7, "p.u.", "P_\\mathrm{lim}^{(7)}", "Limit below threshold 7"},
              {Ggov2Parameters::Flim8, "Hz", "F_\\mathrm{lim}^{(8)}", "Frequency threshold 8"},
              {Ggov2Parameters::Plim8, "p.u.", "P_\\mathrm{lim}^{(8)}", "Limit below threshold 8"},
              {Ggov2Parameters::Flim9, "Hz", "F_\\mathrm{lim}^{(9)}", "Frequency threshold 9"},
              {Ggov2Parameters::Plim9, "p.u.", "P_\\mathrm{lim}^{(9)}", "Limit below threshold 9"},
              {Ggov2Parameters::Flim10, "Hz", "F_\\mathrm{lim}^{(10)}", "Frequency threshold 10"},
              {Ggov2Parameters::Plim10, "p.u.", "P_\\mathrm{lim}^{(10)}", "Limit below threshold 10"},
          }},
          .buses          = {},
          .inputs         = {{
              {Ggov2SignalInputs::pref, "Governor reference, system base"},
              {Ggov2SignalInputs::paux, "Auxiliary power input, system base"},
              {Ggov2SignalInputs::pmwset, "Supervisory MW setpoint, system base"},
              {Ggov2SignalInputs::pelec, "Electrical active power, system base"},
              {Ggov2SignalInputs::ldref, "External load reference, system base"},
              {Ggov2SignalInputs::speed, "Machine speed deviation"},
          }},
          .outputs        = {{
              {Ggov2SignalOutputs::pmech, "Mechanical-power output"},
          }},
          .monitors       = {{
              {Ggov2MonitorableVariables::pmech, "p.u.", "Mechanical-power output, system base"},
              {Ggov2MonitorableVariables::pelec_meas, "p.u.", "Measured electrical power, component base"},
              {Ggov2MonitorableVariables::xd, "p.u.", "Governor differential-control state"},
              {Ggov2MonitorableVariables::xi, "p.u.", "Governor integral-control state, component base"},
              {Ggov2MonitorableVariables::valve, "p.u.", "Turbine actuator or valve stroke, component base"},
              {Ggov2MonitorableVariables::turbine_ll, "p.u.", "Turbine lead-lag state, component base"},
              {Ggov2MonitorableVariables::load_limiter, "p.u.", "Turbine load-limiter state, component base"},
              {Ggov2MonitorableVariables::load_int, "p.u.", "Turbine load integral-control state, component base"},
              {Ggov2MonitorableVariables::mw_control, "p.u.", "Supervisory load-control state"},
              {Ggov2MonitorableVariables::accel_control, "p.u.", "Acceleration-control state"},
              {Ggov2MonitorableVariables::temp_ll, "p.u.", "Temperature-detection lead-lag state, component base"},
              {Ggov2MonitorableVariables::fsrn, "p.u.", "Normal governor request, component base"},
              {Ggov2MonitorableVariables::fsra, "p.u.", "Acceleration-control request, component base"},
              {Ggov2MonitorableVariables::fsrt, "p.u.", "Temperature/load request, component base"},
              {Ggov2MonitorableVariables::fsr, "p.u.", "Selected governor request, component base"},
              {Ggov2MonitorableVariables::vlim, "p.u.", "Frequency-dependent valve limit, component base"},
          }},
          .initial_values = {{
              {Ggov2InitialValues::pmech, "p.u.", "Mechanical-power output"},
              {Ggov2InitialValues::paux, "p.u.", "Auxiliary power input"},
              {Ggov2InitialValues::pelec, "p.u.", "Electrical active power"},
              {Ggov2InitialValues::ldref, "p.u.", "External load reference"},
              {Ggov2InitialValues::speed, "p.u.", "Machine speed deviation"},
              {Ggov2InitialValues::pref, "p.u.", "Governor reference"},
              {Ggov2InitialValues::pmwset, "p.u.", "Supervisory MW setpoint"},
          }},
      };

      static_assert(GGOV2_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
