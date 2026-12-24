/**
 * @file Ieeeg1pidData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the IEEEG1PID governor model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the IEEEG1PID governor model.
      enum class Ieeeg1pidParameters : size_t
      {
        Droop,   ///< \f$R\f$ Droop on electrical power
        Tdc,     ///< \f$T_\mathrm{dc}\f$ Droop time constant
        Kp,      ///< \f$K_p\f$ Proportional gain
        Ki,      ///< \f$K_i\f$ Integral gain
        Kd,      ///< \f$K_d\f$ Derivative gain
        Td,      ///< \f$T_d\f$ Derivative time constant
        Tcv,     ///< \f$T_\mathrm{cv}\f$ Valve positioner time constant
        Uo,      ///< \f$U_\mathrm{o}\f$ Maximum valve opening velocity
        Uc,      ///< \f$U_\mathrm{c}\f$ Maximum valve closing velocity
        Pmax,    ///< \f$P^{\max}\f$ Maximum valve opening
        Pmin,    ///< \f$P^{\min}\f$ Minimum valve opening
        Pthrot,  ///< \f$P_\mathrm{throt}\f$ Throttle pressure
        Tb,      ///< \f$T_b\f$ High-pressure turbine bowl time constant
        K1,      ///< \f$K_1\f$ High-pressure power fraction of the bowl
        K2,      ///< \f$K_2\f$ Low-pressure power fraction of the bowl
        Trh,     ///< \f$T_\mathrm{rh}\f$ Reheater time constant
        K3,      ///< \f$K_3\f$ High-pressure power fraction of the reheater
        K4,      ///< \f$K_4\f$ Low-pressure power fraction of the reheater
        Tco,     ///< \f$T_\mathrm{co}\f$ Crossover time constant
        K5,      ///< \f$K_5\f$ High-pressure power fraction of the crossover
        K6,      ///< \f$K_6\f$ Low-pressure power fraction of the crossover
        Trhd,    ///< \f$T_\mathrm{rhd}\f$ Double reheat time constant
        K7,      ///< \f$K_7\f$ High-pressure power fraction of the double reheat
        K8,      ///< \f$K_8\f$ Low-pressure power fraction of the double reheat
        Plosshp, ///< \f$P_\mathrm{loss}^\mathrm{HP}\f$ High-pressure turbine power loss
        Plosslp, ///< \f$P_\mathrm{loss}^\mathrm{LP}\f$ Low-pressure turbine power loss
        MBaseH,  ///< \f$S^\mathrm{HP}\f$ High-pressure machine base
        MBaseL,  ///< \f$S^\mathrm{LP}\f$ Low-pressure machine base
        Dlim,    ///< \f$D_\mathrm{lim}\f$ Integrator margin beyond the valve limits
        dbH,     ///< \f$D_\mathrm{H}\f$ Speed deadband upper limit
        dbL,     ///< \f$D_\mathrm{L}\f$ Speed deadband lower limit
        Trate,   ///< \f$T^\mathrm{rate}\f$ Turbine-rating power base
      };

      /// Buses for the IEEEG1PID governor model.
      enum class Ieeeg1pidBuses : size_t
      {
      };

      /// Signal inputs for the IEEEG1PID governor model.
      enum class Ieeeg1pidSignalInputs : size_t
      {
        speed,   ///< Optional high-pressure machine speed deviation signal ID
        pelec,   ///< Required high-pressure machine electrical power signal ID
        peleclp, ///< Optional low-pressure machine electrical power signal ID
        pref,    ///< Optional speed-load reference signal ID
        paux,    ///< Optional auxiliary power input signal ID
      };

      /// Signal outputs for the IEEEG1PID governor model.
      enum class Ieeeg1pidSignalOutputs : size_t
      {
        pmech,   ///< Required high-pressure mechanical power output signal ID
        pmechlp, ///< Optional low-pressure mechanical power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Ieeeg1pidMonitorableVariables : size_t
      {
        pmech,    ///< High-pressure mechanical power output (system base)
        pmechlp,  ///< Low-pressure mechanical power output (system base)
        valve,    ///< Valve opening (component base)
        integral, ///< Controller integrator (component base)
      };

      /// Initial values for the IEEEG1PID governor model.
      enum class Ieeeg1pidInitialValues : size_t
      {
        pmech,   ///< High-pressure mechanical power output
        pmechlp, ///< Low-pressure mechanical power output
        speed,   ///< High-pressure machine speed deviation
        pelec,   ///< High-pressure machine electrical power
        peleclp, ///< Low-pressure machine electrical power
        paux,    ///< Auxiliary power input
        pref,    ///< Speed-load reference
      };

      /**
       * @brief Model data for IEEEG1PID: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Ieeeg1pid
       */
      template <typename real_type, typename index_type>
      using Ieeeg1pidData =
          ComponentData<real_type,
                        index_type,
                        Ieeeg1pidParameters,
                        Ieeeg1pidBuses,
                        Ieeeg1pidSignalInputs,
                        Ieeeg1pidSignalOutputs,
                        Ieeeg1pidMonitorableVariables,
                        Ieeeg1pidInitialValues>;

      /// Type of the manifest of the IEEEG1PID data
      using Ieeeg1pidManifest = ComponentManifest<Ieeeg1pidParameters,
                                                  Ieeeg1pidBuses,
                                                  Ieeeg1pidSignalInputs,
                                                  Ieeeg1pidSignalOutputs,
                                                  Ieeeg1pidMonitorableVariables,
                                                  Ieeeg1pidInitialValues>;

      /// Units, symbols and descriptions of the IEEEG1PID data
      inline constexpr Ieeeg1pidManifest IEEEG1PID_MANIFEST{
          .class_name     = "Ieeeg1pid",
          .description    = "IEEE type 1 steam turbine-governor model with a PID controller and two shaft outputs",
          .parameters     = {{
              {Ieeeg1pidParameters::Droop, "p.u.", "R", "Droop on electrical power"},
              {Ieeeg1pidParameters::Tdc, "s", "T_\\mathrm{dc}", "Droop time constant"},
              {Ieeeg1pidParameters::Kp, "p.u.", "K_p", "Proportional gain"},
              {Ieeeg1pidParameters::Ki, "p.u./s", "K_i", "Integral gain"},
              {Ieeeg1pidParameters::Kd, "s", "K_d", "Derivative gain"},
              {Ieeeg1pidParameters::Td, "s", "T_d", "Derivative time constant"},
              {Ieeeg1pidParameters::Tcv, "s", "T_\\mathrm{cv}", "Valve positioner time constant"},
              {Ieeeg1pidParameters::Uo, "p.u./s", "U_\\mathrm{o}", "Maximum valve opening velocity"},
              {Ieeeg1pidParameters::Uc, "p.u./s", "U_\\mathrm{c}", "Maximum valve closing velocity"},
              {Ieeeg1pidParameters::Pmax, "p.u.", "P^{\\max}", "Maximum valve opening"},
              {Ieeeg1pidParameters::Pmin, "p.u.", "P^{\\min}", "Minimum valve opening"},
              {Ieeeg1pidParameters::Pthrot, "p.u.", "P_\\mathrm{throt}", "Throttle pressure"},
              {Ieeeg1pidParameters::Tb, "s", "T_b", "High-pressure turbine bowl time constant"},
              {Ieeeg1pidParameters::K1, "p.u.", "K_1", "High-pressure power fraction of the bowl"},
              {Ieeeg1pidParameters::K2, "p.u.", "K_2", "Low-pressure power fraction of the bowl"},
              {Ieeeg1pidParameters::Trh, "s", "T_\\mathrm{rh}", "Reheater time constant"},
              {Ieeeg1pidParameters::K3, "p.u.", "K_3", "High-pressure power fraction of the reheater"},
              {Ieeeg1pidParameters::K4, "p.u.", "K_4", "Low-pressure power fraction of the reheater"},
              {Ieeeg1pidParameters::Tco, "s", "T_\\mathrm{co}", "Crossover time constant"},
              {Ieeeg1pidParameters::K5, "p.u.", "K_5", "High-pressure power fraction of the crossover"},
              {Ieeeg1pidParameters::K6, "p.u.", "K_6", "Low-pressure power fraction of the crossover"},
              {Ieeeg1pidParameters::Trhd, "s", "T_\\mathrm{rhd}", "Double reheat time constant"},
              {Ieeeg1pidParameters::K7, "p.u.", "K_7", "High-pressure power fraction of the double reheat"},
              {Ieeeg1pidParameters::K8, "p.u.", "K_8", "Low-pressure power fraction of the double reheat"},
              {Ieeeg1pidParameters::Plosshp, "p.u.", "P_\\mathrm{loss}^\\mathrm{HP}", "High-pressure turbine power loss"},
              {Ieeeg1pidParameters::Plosslp, "p.u.", "P_\\mathrm{loss}^\\mathrm{LP}", "Low-pressure turbine power loss"},
              {Ieeeg1pidParameters::MBaseH, "MVA", "S^\\mathrm{HP}", "High-pressure machine base"},
              {Ieeeg1pidParameters::MBaseL, "MVA", "S^\\mathrm{LP}", "Low-pressure machine base"},
              {Ieeeg1pidParameters::Dlim, "p.u.", "D_\\mathrm{lim}", "Integrator margin beyond the valve limits"},
              {Ieeeg1pidParameters::dbH, "p.u.", "D_\\mathrm{H}", "Speed deadband upper limit"},
              {Ieeeg1pidParameters::dbL, "p.u.", "D_\\mathrm{L}", "Speed deadband lower limit"},
              {Ieeeg1pidParameters::Trate, "MW", "T^\\mathrm{rate}", "Turbine-rating power base"},
          }},
          .buses          = {},
          .inputs         = {{
              {Ieeeg1pidSignalInputs::speed, "High-pressure machine speed deviation"},
              {Ieeeg1pidSignalInputs::pelec, "High-pressure machine electrical power, system base"},
              {Ieeeg1pidSignalInputs::peleclp, "Low-pressure machine electrical power, system base"},
              {Ieeeg1pidSignalInputs::pref, "Speed-load reference, system base"},
              {Ieeeg1pidSignalInputs::paux, "Auxiliary power input, system base"},
          }},
          .outputs        = {{
              {Ieeeg1pidSignalOutputs::pmech, "High-pressure mechanical power output"},
              {Ieeeg1pidSignalOutputs::pmechlp, "Low-pressure mechanical power output"},
          }},
          .monitors       = {{
              {Ieeeg1pidMonitorableVariables::pmech, "p.u.", "High-pressure mechanical power output, system base"},
              {Ieeeg1pidMonitorableVariables::pmechlp, "p.u.", "Low-pressure mechanical power output, system base"},
              {Ieeeg1pidMonitorableVariables::valve, "p.u.", "Valve opening, component base"},
              {Ieeeg1pidMonitorableVariables::integral, "p.u.", "Controller integrator, component base"},
          }},
          .initial_values = {{
              {Ieeeg1pidInitialValues::pmech, "p.u.", "High-pressure mechanical power output"},
              {Ieeeg1pidInitialValues::pmechlp, "p.u.", "Low-pressure mechanical power output"},
              {Ieeeg1pidInitialValues::speed, "p.u.", "High-pressure machine speed deviation"},
              {Ieeeg1pidInitialValues::pelec, "p.u.", "High-pressure machine electrical power"},
              {Ieeeg1pidInitialValues::peleclp, "p.u.", "Low-pressure machine electrical power"},
              {Ieeeg1pidInitialValues::paux, "p.u.", "Auxiliary power input"},
              {Ieeeg1pidInitialValues::pref, "p.u.", "Speed-load reference"},
          }},
      };

      static_assert(IEEEG1PID_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
