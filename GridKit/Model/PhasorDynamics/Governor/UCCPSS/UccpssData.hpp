/**
 * @file UccpssData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the UCCPSS governor model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the UCCPSS governor model.
      enum class UccpssParameters : size_t
      {
        Rp,      ///< \f$R_P\f$ Electrical power feedback droop
        Tp,      ///< \f$T_P\f$ Electrical power feedback time constant
        Rv,      ///< \f$R_V\f$ Governor feedback droop
        Kmwp,    ///< \f$K_\mathrm{MWP}\f$ Outer power loop proportional gain
        Kmwi,    ///< \f$K_\mathrm{MWI}\f$ Outer power loop integral gain
        rfmax,   ///< \f$r_f^{\max}\f$ Maximum outer power loop output
        rfmin,   ///< \f$r_f^{\min}\f$ Minimum outer power loop output
        Dbd,     ///< \f$D\f$ Speed error deadband half-width
        Err,     ///< \f$E\f$ Speed error limit
        Ta,      ///< \f$T_A\f$ Acceleration differentiator time constant
        aset,    ///< \f$a_\mathrm{set}\f$ Acceleration limit set-point
        Kpg,     ///< \f$K_\mathrm{PG}\f$ Speed governor proportional gain
        Kig,     ///< \f$K_\mathrm{IG}\f$ Speed governor integral gain
        Kdg,     ///< \f$K_\mathrm{DG}\f$ Speed governor derivative gain
        Tdg,     ///< \f$T_\mathrm{DG}\f$ Speed governor derivative time constant
        Kpa,     ///< \f$K_\mathrm{PA}\f$ Acceleration control proportional gain
        Kia,     ///< \f$K_\mathrm{IA}\f$ Acceleration control integral gain
        Kpt,     ///< \f$K_\mathrm{PT}\f$ Temperature control proportional gain
        Kit,     ///< \f$K_\mathrm{IT}\f$ Temperature control integral gain
        Fmax,    ///< \f$F^{\max}\f$ Maximum fuel flow demand
        FMin,    ///< \f$F^{\min}\f$ Minimum fuel flow demand
        Tlimit,  ///< \f$T_\mathrm{lim}\f$ Temperature limit
        Tthcp,   ///< \f$T_\mathrm{thcp}\f$ Thermocouple time constant
        TnGT,    ///< \f$T_N\f$ Heat transfer lead time constant
        TdGT,    ///< \f$T_D\f$ Heat transfer lag time constant
        TvGT,    ///< \f$T_V\f$ Fuel system time constant
        Vmax,    ///< \f$V^{\max}\f$ Maximum valve opening
        Vmin,    ///< \f$V^{\min}\f$ Minimum valve opening
        Fm,      ///< \f$F_\mathrm{m}\f$ Fuel flow multiplier
        Wfo,     ///< \f$W_\mathrm{fo}\f$ Full-speed no-load fuel flow
        Kt,      ///< \f$K_\mathrm{T}\f$ Turbine gain
        Ttn1,    ///< \f$T_\mathrm{n1}\f$ First turbine numerator coefficient
        Ttn2,    ///< \f$T_\mathrm{n2}\f$ Second turbine numerator coefficient
        Ttd1,    ///< \f$T_\mathrm{d1}\f$ First turbine denominator coefficient
        Ttd2,    ///< \f$T_\mathrm{d2}\f$ Second turbine denominator coefficient
        x1,      ///< \f$X^{(1)}\f$ Speed point 1 of the temperature curve
        Fx1,     ///< \f$F_X^{(1)}\f$ Output point 1 of the temperature curve
        x2,      ///< \f$X^{(2)}\f$ Speed point 2 of the temperature curve
        Fx2,     ///< \f$F_X^{(2)}\f$ Output point 2 of the temperature curve
        x3,      ///< \f$X^{(3)}\f$ Speed point 3 of the temperature curve
        Fx3,     ///< \f$F_X^{(3)}\f$ Output point 3 of the temperature curve
        TrateGT, ///< \f$T^\mathrm{rate}\f$ Gas turbine-rating power base
        Pgt1,    ///< \f$P_\mathrm{gt}^{(1)}\f$ Gas turbine power at point 1 of the heat curve
        Qgt1,    ///< \f$Q_\mathrm{gt}^{(1)}\f$ Heat at point 1 of the heat curve
        Pgt2,    ///< \f$P_\mathrm{gt}^{(2)}\f$ Gas turbine power at point 2 of the heat curve
        Qgt2,    ///< \f$Q_\mathrm{gt}^{(2)}\f$ Heat at point 2 of the heat curve
        Pgt3,    ///< \f$P_\mathrm{gt}^{(3)}\f$ Gas turbine power at point 3 of the heat curve
        Qgt3,    ///< \f$Q_\mathrm{gt}^{(3)}\f$ Heat at point 3 of the heat curve
        Pgt4,    ///< \f$P_\mathrm{gt}^{(4)}\f$ Gas turbine power at point 4 of the heat curve
        Qgt4,    ///< \f$Q_\mathrm{gt}^{(4)}\f$ Heat at point 4 of the heat curve
        Pgt5,    ///< \f$P_\mathrm{gt}^{(5)}\f$ Gas turbine power at point 5 of the heat curve
        Qgt5,    ///< \f$Q_\mathrm{gt}^{(5)}\f$ Heat at point 5 of the heat curve
        Pgt6,    ///< \f$P_\mathrm{gt}^{(6)}\f$ Gas turbine power at point 6 of the heat curve
        Qgt6,    ///< \f$Q_\mathrm{gt}^{(6)}\f$ Heat at point 6 of the heat curve
        Pgt7,    ///< \f$P_\mathrm{gt}^{(7)}\f$ Gas turbine power at point 7 of the heat curve
        Qgt7,    ///< \f$Q_\mathrm{gt}^{(7)}\f$ Heat at point 7 of the heat curve
        Tdrum,   ///< \f$T_\mathrm{drum}\f$ Drum time constant
        Km,      ///< \f$K_m\f$ Pressure loss coefficient of the boiler tubes
        TvST,    ///< \f$T_v^\mathrm{ST}\f$ Steam valve time constant
        Kp,      ///< \f$K_p\f$ Pressure controller proportional gain
        Ki,      ///< \f$K_i\f$ Pressure controller integral gain
        TnST,    ///< \f$T_n^\mathrm{ST}\f$ Steam turbine lead time constant
        TdST,    ///< \f$T_d^\mathrm{ST}\f$ Steam turbine lag time constant
        Qs,      ///< \f$Q_s\f$ Supplemental firing
        Bv,      ///< \f$B_v\f$ Bypass valve position
        Pref,    ///< \f$P^{\min}\f$ Minimum steam pressure reference
        TrateST, ///< \f$T^\mathrm{rate,ST}\f$ Steam turbine-rating power base
      };

      /// Buses for the UCCPSS governor model.
      enum class UccpssBuses : size_t
      {
      };

      /// Signal inputs for the UCCPSS governor model.
      enum class UccpssSignalInputs : size_t
      {
        speed,  ///< Optional machine speed deviation signal ID
        pelec,  ///< Optional machine electrical power signal ID
        pref,   ///< Optional active-power reference signal ID
        pmwset, ///< Optional outer loop power setpoint signal ID
        paux,   ///< Optional auxiliary pressure signal signal ID
      };

      /// Signal outputs for the UCCPSS governor model.
      enum class UccpssSignalOutputs : size_t
      {
        pmech, ///< Required mechanical power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class UccpssMonitorableVariables : size_t
      {
        pmech,       ///< Mechanical power output (system base)
        fueldemand,  ///< Selected fuel flow demand (component base)
        valve,       ///< Fuel valve position (component base)
        temperature, ///< Measured exhaust temperature (component base)
        gaspower,    ///< Gas turbine power (component base)
        drum,        ///< Drum pressure
        steamvalve,  ///< Steam valve position
      };

      /// Initial values for the UCCPSS governor model.
      enum class UccpssInitialValues : size_t
      {
        pmech,  ///< Mechanical power output
        speed,  ///< Machine speed deviation
        pelec,  ///< Machine electrical power
        paux,   ///< Auxiliary pressure signal
        pref,   ///< Active-power reference
        pmwset, ///< Outer loop power setpoint
        pgas,   ///< Gas turbine power on component base
      };

      /**
       * @brief Model data for UCCPSS: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Uccpss
       */
      template <typename real_type, typename index_type>
      using UccpssData =
          ComponentData<real_type,
                        index_type,
                        UccpssParameters,
                        UccpssBuses,
                        UccpssSignalInputs,
                        UccpssSignalOutputs,
                        UccpssMonitorableVariables,
                        UccpssInitialValues>;

      /// Type of the manifest of the UCCPSS data
      using UccpssManifest = ComponentManifest<UccpssParameters,
                                               UccpssBuses,
                                               UccpssSignalInputs,
                                               UccpssSignalOutputs,
                                               UccpssMonitorableVariables,
                                               UccpssInitialValues>;

      /// Units, symbols and descriptions of the UCCPSS data
      inline constexpr UccpssManifest UCCPSS_MANIFEST{
          .class_name     = "Uccpss",
          .description    = "CIGRE 238 single-shaft combined-cycle gas and steam turbine model",
          .parameters     = {{
              {UccpssParameters::Rp, "p.u.", "R_P", "Electrical power feedback droop"},
              {UccpssParameters::Tp, "s", "T_P", "Electrical power feedback time constant"},
              {UccpssParameters::Rv, "p.u.", "R_V", "Governor feedback droop"},
              {UccpssParameters::Kmwp, "p.u.", "K_\\mathrm{MWP}", "Outer power loop proportional gain"},
              {UccpssParameters::Kmwi, "p.u./s", "K_\\mathrm{MWI}", "Outer power loop integral gain"},
              {UccpssParameters::rfmax, "p.u.", "r_f^{\\max}", "Maximum outer power loop output"},
              {UccpssParameters::rfmin, "p.u.", "r_f^{\\min}", "Minimum outer power loop output"},
              {UccpssParameters::Dbd, "p.u.", "D", "Speed error deadband half-width"},
              {UccpssParameters::Err, "p.u.", "E", "Speed error limit"},
              {UccpssParameters::Ta, "s", "T_A", "Acceleration differentiator time constant"},
              {UccpssParameters::aset, "p.u./s", "a_\\mathrm{set}", "Acceleration limit set-point"},
              {UccpssParameters::Kpg, "p.u.", "K_\\mathrm{PG}", "Speed governor proportional gain"},
              {UccpssParameters::Kig, "p.u./s", "K_\\mathrm{IG}", "Speed governor integral gain"},
              {UccpssParameters::Kdg, "s", "K_\\mathrm{DG}", "Speed governor derivative gain"},
              {UccpssParameters::Tdg, "s", "T_\\mathrm{DG}", "Speed governor derivative time constant"},
              {UccpssParameters::Kpa, "s", "K_\\mathrm{PA}", "Acceleration control proportional gain"},
              {UccpssParameters::Kia, "p.u.", "K_\\mathrm{IA}", "Acceleration control integral gain"},
              {UccpssParameters::Kpt, "p.u.", "K_\\mathrm{PT}", "Temperature control proportional gain"},
              {UccpssParameters::Kit, "p.u./s", "K_\\mathrm{IT}", "Temperature control integral gain"},
              {UccpssParameters::Fmax, "p.u.", "F^{\\max}", "Maximum fuel flow demand"},
              {UccpssParameters::FMin, "p.u.", "F^{\\min}", "Minimum fuel flow demand"},
              {UccpssParameters::Tlimit, "p.u.", "T_\\mathrm{lim}", "Temperature limit"},
              {UccpssParameters::Tthcp, "s", "T_\\mathrm{thcp}", "Thermocouple time constant"},
              {UccpssParameters::TnGT, "s", "T_N", "Heat transfer lead time constant"},
              {UccpssParameters::TdGT, "s", "T_D", "Heat transfer lag time constant"},
              {UccpssParameters::TvGT, "s", "T_V", "Fuel system time constant"},
              {UccpssParameters::Vmax, "p.u.", "V^{\\max}", "Maximum valve opening"},
              {UccpssParameters::Vmin, "p.u.", "V^{\\min}", "Minimum valve opening"},
              {UccpssParameters::Fm, "p.u.", "F_\\mathrm{m}", "Fuel flow multiplier"},
              {UccpssParameters::Wfo, "p.u.", "W_\\mathrm{fo}", "Full-speed no-load fuel flow"},
              {UccpssParameters::Kt, "p.u.", "K_\\mathrm{T}", "Turbine gain"},
              {UccpssParameters::Ttn1, "s", "T_\\mathrm{n1}", "First turbine numerator coefficient"},
              {UccpssParameters::Ttn2, "s^2", "T_\\mathrm{n2}", "Second turbine numerator coefficient"},
              {UccpssParameters::Ttd1, "s", "T_\\mathrm{d1}", "First turbine denominator coefficient"},
              {UccpssParameters::Ttd2, "s^2", "T_\\mathrm{d2}", "Second turbine denominator coefficient"},
              {UccpssParameters::x1, "p.u.", "X^{(1)}", "Speed point 1 of the temperature curve"},
              {UccpssParameters::Fx1, "p.u.", "F_X^{(1)}", "Output point 1 of the temperature curve"},
              {UccpssParameters::x2, "p.u.", "X^{(2)}", "Speed point 2 of the temperature curve"},
              {UccpssParameters::Fx2, "p.u.", "F_X^{(2)}", "Output point 2 of the temperature curve"},
              {UccpssParameters::x3, "p.u.", "X^{(3)}", "Speed point 3 of the temperature curve"},
              {UccpssParameters::Fx3, "p.u.", "F_X^{(3)}", "Output point 3 of the temperature curve"},
              {UccpssParameters::TrateGT, "MW", "T^\\mathrm{rate}", "Gas turbine-rating power base"},
              {UccpssParameters::Pgt1, "p.u.", "P_\\mathrm{gt}^{(1)}", "Gas turbine power at point 1 of the heat curve"},
              {UccpssParameters::Qgt1, "p.u.", "Q_\\mathrm{gt}^{(1)}", "Heat at point 1 of the heat curve"},
              {UccpssParameters::Pgt2, "p.u.", "P_\\mathrm{gt}^{(2)}", "Gas turbine power at point 2 of the heat curve"},
              {UccpssParameters::Qgt2, "p.u.", "Q_\\mathrm{gt}^{(2)}", "Heat at point 2 of the heat curve"},
              {UccpssParameters::Pgt3, "p.u.", "P_\\mathrm{gt}^{(3)}", "Gas turbine power at point 3 of the heat curve"},
              {UccpssParameters::Qgt3, "p.u.", "Q_\\mathrm{gt}^{(3)}", "Heat at point 3 of the heat curve"},
              {UccpssParameters::Pgt4, "p.u.", "P_\\mathrm{gt}^{(4)}", "Gas turbine power at point 4 of the heat curve"},
              {UccpssParameters::Qgt4, "p.u.", "Q_\\mathrm{gt}^{(4)}", "Heat at point 4 of the heat curve"},
              {UccpssParameters::Pgt5, "p.u.", "P_\\mathrm{gt}^{(5)}", "Gas turbine power at point 5 of the heat curve"},
              {UccpssParameters::Qgt5, "p.u.", "Q_\\mathrm{gt}^{(5)}", "Heat at point 5 of the heat curve"},
              {UccpssParameters::Pgt6, "p.u.", "P_\\mathrm{gt}^{(6)}", "Gas turbine power at point 6 of the heat curve"},
              {UccpssParameters::Qgt6, "p.u.", "Q_\\mathrm{gt}^{(6)}", "Heat at point 6 of the heat curve"},
              {UccpssParameters::Pgt7, "p.u.", "P_\\mathrm{gt}^{(7)}", "Gas turbine power at point 7 of the heat curve"},
              {UccpssParameters::Qgt7, "p.u.", "Q_\\mathrm{gt}^{(7)}", "Heat at point 7 of the heat curve"},
              {UccpssParameters::Tdrum, "s", "T_\\mathrm{drum}", "Drum time constant"},
              {UccpssParameters::Km, "p.u.", "K_m", "Pressure loss coefficient of the boiler tubes"},
              {UccpssParameters::TvST, "s", "T_v^\\mathrm{ST}", "Steam valve time constant"},
              {UccpssParameters::Kp, "p.u.", "K_p", "Pressure controller proportional gain"},
              {UccpssParameters::Ki, "p.u./s", "K_i", "Pressure controller integral gain"},
              {UccpssParameters::TnST, "s", "T_n^\\mathrm{ST}", "Steam turbine lead time constant"},
              {UccpssParameters::TdST, "s", "T_d^\\mathrm{ST}", "Steam turbine lag time constant"},
              {UccpssParameters::Qs, "p.u.", "Q_s", "Supplemental firing"},
              {UccpssParameters::Bv, "p.u.", "B_v", "Bypass valve position"},
              {UccpssParameters::Pref, "p.u.", "P^{\\min}", "Minimum steam pressure reference"},
              {UccpssParameters::TrateST, "MW", "T^\\mathrm{rate,ST}", "Steam turbine-rating power base"},
          }},
          .buses          = {},
          .inputs         = {{
              {UccpssSignalInputs::speed, "Machine speed deviation"},
              {UccpssSignalInputs::pelec, "Machine electrical power, system base"},
              {UccpssSignalInputs::pref, "Active-power reference, system base"},
              {UccpssSignalInputs::pmwset, "Outer loop power setpoint, system base"},
              {UccpssSignalInputs::paux, "Auxiliary pressure signal, system base"},
          }},
          .outputs        = {{
              {UccpssSignalOutputs::pmech, "Mechanical power output"},
          }},
          .monitors       = {{
              {UccpssMonitorableVariables::pmech, "p.u.", "Mechanical power output, system base"},
              {UccpssMonitorableVariables::fueldemand, "p.u.", "Selected fuel flow demand, component base"},
              {UccpssMonitorableVariables::valve, "p.u.", "Fuel valve position, component base"},
              {UccpssMonitorableVariables::temperature, "p.u.", "Measured exhaust temperature, component base"},
              {UccpssMonitorableVariables::gaspower, "p.u.", "Gas turbine power, component base"},
              {UccpssMonitorableVariables::drum, "p.u.", "Drum pressure"},
              {UccpssMonitorableVariables::steamvalve, "p.u.", "Steam valve position"},
          }},
          .initial_values = {{
              {UccpssInitialValues::pmech, "p.u.", "Mechanical power output"},
              {UccpssInitialValues::speed, "p.u.", "Machine speed deviation"},
              {UccpssInitialValues::pelec, "p.u.", "Machine electrical power"},
              {UccpssInitialValues::paux, "p.u.", "Auxiliary pressure signal"},
              {UccpssInitialValues::pref, "p.u.", "Active-power reference"},
              {UccpssInitialValues::pmwset, "p.u.", "Outer loop power setpoint"},
              {UccpssInitialValues::pgas, "p.u.", "Gas turbine power on component base"},
          }},
      };

      static_assert(UCCPSS_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
