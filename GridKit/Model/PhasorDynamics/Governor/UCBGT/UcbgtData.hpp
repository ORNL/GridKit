/**
 * @file UcbgtData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the UCBGT governor model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the UCBGT governor model.
      enum class UcbgtParameters : size_t
      {
        Rp,     ///< \f$R_P\f$ Electrical power feedback droop
        Tp,     ///< \f$T_P\f$ Electrical power feedback time constant
        Rv,     ///< \f$R_V\f$ Governor feedback droop
        Kmwp,   ///< \f$K_\mathrm{MWP}\f$ Outer power loop proportional gain
        Kmwi,   ///< \f$K_\mathrm{MWI}\f$ Outer power loop integral gain
        rfmax,  ///< \f$r_f^{\max}\f$ Maximum outer power loop output
        rfmin,  ///< \f$r_f^{\min}\f$ Minimum outer power loop output
        Dbd,    ///< \f$D\f$ Speed error deadband half-width
        Err,    ///< \f$E\f$ Speed error limit
        Ta,     ///< \f$T_A\f$ Acceleration differentiator time constant
        aset,   ///< \f$a_\mathrm{set}\f$ Acceleration limit set-point
        Kpg,    ///< \f$K_\mathrm{PG}\f$ Speed governor proportional gain
        Kig,    ///< \f$K_\mathrm{IG}\f$ Speed governor integral gain
        Kdg,    ///< \f$K_\mathrm{DG}\f$ Speed governor derivative gain
        Tdg,    ///< \f$T_\mathrm{DG}\f$ Speed governor derivative time constant
        Kpa,    ///< \f$K_\mathrm{PA}\f$ Acceleration control proportional gain
        Kia,    ///< \f$K_\mathrm{IA}\f$ Acceleration control integral gain
        Kpt,    ///< \f$K_\mathrm{PT}\f$ Temperature control proportional gain
        Kit,    ///< \f$K_\mathrm{IT}\f$ Temperature control integral gain
        Fmax,   ///< \f$F^{\max}\f$ Maximum fuel flow demand
        FMin,   ///< \f$F^{\min}\f$ Minimum fuel flow demand
        Tlimit, ///< \f$T_\mathrm{lim}\f$ Temperature limit
        Tthcp,  ///< \f$T_\mathrm{thcp}\f$ Thermocouple time constant
        Tn,     ///< \f$T_N\f$ Heat transfer lead time constant
        Td,     ///< \f$T_D\f$ Heat transfer lag time constant
        Tv,     ///< \f$T_V\f$ Fuel system time constant
        Vmax,   ///< \f$V^{\max}\f$ Maximum valve opening
        Vmin,   ///< \f$V^{\min}\f$ Minimum valve opening
        Fm,     ///< \f$F_\mathrm{m}\f$ Fuel flow multiplier
        Wfo,    ///< \f$W_\mathrm{fo}\f$ Full-speed no-load fuel flow
        Kt,     ///< \f$K_\mathrm{T}\f$ Turbine gain
        Ttn1,   ///< \f$T_\mathrm{n1}\f$ First turbine numerator coefficient
        Ttn2,   ///< \f$T_\mathrm{n2}\f$ Second turbine numerator coefficient
        Ttd1,   ///< \f$T_\mathrm{d1}\f$ First turbine denominator coefficient
        Ttd2,   ///< \f$T_\mathrm{d2}\f$ Second turbine denominator coefficient
        x1,     ///< \f$X^{(1)}\f$ Speed point 1 of the temperature curve
        Fx1,    ///< \f$F_X^{(1)}\f$ Output point 1 of the temperature curve
        x2,     ///< \f$X^{(2)}\f$ Speed point 2 of the temperature curve
        Fx2,    ///< \f$F_X^{(2)}\f$ Output point 2 of the temperature curve
        x3,     ///< \f$X^{(3)}\f$ Speed point 3 of the temperature curve
        Fx3,    ///< \f$F_X^{(3)}\f$ Output point 3 of the temperature curve
        Trate,  ///< \f$T^\mathrm{rate}\f$ Turbine-rating power base
      };

      /// Buses for the UCBGT governor model.
      enum class UcbgtBuses : size_t
      {
      };

      /// Signal inputs for the UCBGT governor model.
      enum class UcbgtSignalInputs : size_t
      {
        speed,  ///< Optional machine speed deviation signal ID
        pelec,  ///< Optional machine electrical power signal ID
        pref,   ///< Optional active-power reference signal ID
        pmwset, ///< Optional outer loop power setpoint signal ID
      };

      /// Signal outputs for the UCBGT governor model.
      enum class UcbgtSignalOutputs : size_t
      {
        pmech, ///< Required mechanical power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class UcbgtMonitorableVariables : size_t
      {
        pmech,       ///< Mechanical power output (system base)
        fueldemand,  ///< Selected fuel flow demand (component base)
        valve,       ///< Fuel valve position (component base)
        temperature, ///< Measured exhaust temperature (component base)
      };

      /// Initial values for the UCBGT governor model.
      enum class UcbgtInitialValues : size_t
      {
        pmech,  ///< Mechanical power output
        speed,  ///< Machine speed deviation
        pelec,  ///< Machine electrical power
        pref,   ///< Active-power reference
        pmwset, ///< Outer loop power setpoint
      };

      /**
       * @brief Model data for UCBGT: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Ucbgt
       */
      template <typename real_type, typename index_type>
      using UcbgtData =
          ComponentData<real_type,
                        index_type,
                        UcbgtParameters,
                        UcbgtBuses,
                        UcbgtSignalInputs,
                        UcbgtSignalOutputs,
                        UcbgtMonitorableVariables,
                        UcbgtInitialValues>;

      /// Type of the manifest of the UCBGT data
      using UcbgtManifest = ComponentManifest<UcbgtParameters,
                                              UcbgtBuses,
                                              UcbgtSignalInputs,
                                              UcbgtSignalOutputs,
                                              UcbgtMonitorableVariables,
                                              UcbgtInitialValues>;

      /// Units, symbols and descriptions of the UCBGT data
      inline constexpr UcbgtManifest UCBGT_MANIFEST{
          .class_name     = "Ucbgt",
          .description    = "CIGRE 238 gas turbine-governor model with speed, acceleration and temperature control",
          .parameters     = {{
              {UcbgtParameters::Rp, "p.u.", "R_P", "Electrical power feedback droop"},
              {UcbgtParameters::Tp, "s", "T_P", "Electrical power feedback time constant"},
              {UcbgtParameters::Rv, "p.u.", "R_V", "Governor feedback droop"},
              {UcbgtParameters::Kmwp, "p.u.", "K_\\mathrm{MWP}", "Outer power loop proportional gain"},
              {UcbgtParameters::Kmwi, "p.u./s", "K_\\mathrm{MWI}", "Outer power loop integral gain"},
              {UcbgtParameters::rfmax, "p.u.", "r_f^{\\max}", "Maximum outer power loop output"},
              {UcbgtParameters::rfmin, "p.u.", "r_f^{\\min}", "Minimum outer power loop output"},
              {UcbgtParameters::Dbd, "p.u.", "D", "Speed error deadband half-width"},
              {UcbgtParameters::Err, "p.u.", "E", "Speed error limit"},
              {UcbgtParameters::Ta, "s", "T_A", "Acceleration differentiator time constant"},
              {UcbgtParameters::aset, "p.u./s", "a_\\mathrm{set}", "Acceleration limit set-point"},
              {UcbgtParameters::Kpg, "p.u.", "K_\\mathrm{PG}", "Speed governor proportional gain"},
              {UcbgtParameters::Kig, "p.u./s", "K_\\mathrm{IG}", "Speed governor integral gain"},
              {UcbgtParameters::Kdg, "s", "K_\\mathrm{DG}", "Speed governor derivative gain"},
              {UcbgtParameters::Tdg, "s", "T_\\mathrm{DG}", "Speed governor derivative time constant"},
              {UcbgtParameters::Kpa, "s", "K_\\mathrm{PA}", "Acceleration control proportional gain"},
              {UcbgtParameters::Kia, "p.u.", "K_\\mathrm{IA}", "Acceleration control integral gain"},
              {UcbgtParameters::Kpt, "p.u.", "K_\\mathrm{PT}", "Temperature control proportional gain"},
              {UcbgtParameters::Kit, "p.u./s", "K_\\mathrm{IT}", "Temperature control integral gain"},
              {UcbgtParameters::Fmax, "p.u.", "F^{\\max}", "Maximum fuel flow demand"},
              {UcbgtParameters::FMin, "p.u.", "F^{\\min}", "Minimum fuel flow demand"},
              {UcbgtParameters::Tlimit, "p.u.", "T_\\mathrm{lim}", "Temperature limit"},
              {UcbgtParameters::Tthcp, "s", "T_\\mathrm{thcp}", "Thermocouple time constant"},
              {UcbgtParameters::Tn, "s", "T_N", "Heat transfer lead time constant"},
              {UcbgtParameters::Td, "s", "T_D", "Heat transfer lag time constant"},
              {UcbgtParameters::Tv, "s", "T_V", "Fuel system time constant"},
              {UcbgtParameters::Vmax, "p.u.", "V^{\\max}", "Maximum valve opening"},
              {UcbgtParameters::Vmin, "p.u.", "V^{\\min}", "Minimum valve opening"},
              {UcbgtParameters::Fm, "p.u.", "F_\\mathrm{m}", "Fuel flow multiplier"},
              {UcbgtParameters::Wfo, "p.u.", "W_\\mathrm{fo}", "Full-speed no-load fuel flow"},
              {UcbgtParameters::Kt, "p.u.", "K_\\mathrm{T}", "Turbine gain"},
              {UcbgtParameters::Ttn1, "s", "T_\\mathrm{n1}", "First turbine numerator coefficient"},
              {UcbgtParameters::Ttn2, "s^2", "T_\\mathrm{n2}", "Second turbine numerator coefficient"},
              {UcbgtParameters::Ttd1, "s", "T_\\mathrm{d1}", "First turbine denominator coefficient"},
              {UcbgtParameters::Ttd2, "s^2", "T_\\mathrm{d2}", "Second turbine denominator coefficient"},
              {UcbgtParameters::x1, "p.u.", "X^{(1)}", "Speed point 1 of the temperature curve"},
              {UcbgtParameters::Fx1, "p.u.", "F_X^{(1)}", "Output point 1 of the temperature curve"},
              {UcbgtParameters::x2, "p.u.", "X^{(2)}", "Speed point 2 of the temperature curve"},
              {UcbgtParameters::Fx2, "p.u.", "F_X^{(2)}", "Output point 2 of the temperature curve"},
              {UcbgtParameters::x3, "p.u.", "X^{(3)}", "Speed point 3 of the temperature curve"},
              {UcbgtParameters::Fx3, "p.u.", "F_X^{(3)}", "Output point 3 of the temperature curve"},
              {UcbgtParameters::Trate, "MW", "T^\\mathrm{rate}", "Turbine-rating power base"},
          }},
          .buses          = {},
          .inputs         = {{
              {UcbgtSignalInputs::speed, "Machine speed deviation"},
              {UcbgtSignalInputs::pelec, "Machine electrical power, system base"},
              {UcbgtSignalInputs::pref, "Active-power reference, system base"},
              {UcbgtSignalInputs::pmwset, "Outer loop power setpoint, system base"},
          }},
          .outputs        = {{
              {UcbgtSignalOutputs::pmech, "Mechanical power output"},
          }},
          .monitors       = {{
              {UcbgtMonitorableVariables::pmech, "p.u.", "Mechanical power output, system base"},
              {UcbgtMonitorableVariables::fueldemand, "p.u.", "Selected fuel flow demand, component base"},
              {UcbgtMonitorableVariables::valve, "p.u.", "Fuel valve position, component base"},
              {UcbgtMonitorableVariables::temperature, "p.u.", "Measured exhaust temperature, component base"},
          }},
          .initial_values = {{
              {UcbgtInitialValues::pmech, "p.u.", "Mechanical power output"},
              {UcbgtInitialValues::speed, "p.u.", "Machine speed deviation"},
              {UcbgtInitialValues::pelec, "p.u.", "Machine electrical power"},
              {UcbgtInitialValues::pref, "p.u.", "Active-power reference"},
              {UcbgtInitialValues::pmwset, "p.u.", "Outer loop power setpoint"},
          }},
      };

      static_assert(UCBGT_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
