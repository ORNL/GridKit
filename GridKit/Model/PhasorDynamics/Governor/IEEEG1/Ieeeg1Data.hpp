/**
 * @file Ieeeg1Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the IEEEG1 governor model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the IEEEG1 governor model.
      enum class Ieeeg1Parameters : size_t
      {
        K,     ///< \f$K\f$ Governor speed-control gain
        T1,    ///< \f$T_1\f$ Governor lead-lag denominator time constant
        T2,    ///< \f$T_2\f$ Governor lead-lag numerator time constant
        T3,    ///< \f$T_3\f$ Governor output servo time constant
        Uo,    ///< \f$U_\mathrm{o}\f$ Maximum opening rate
        Uc,    ///< \f$U_\mathrm{c}\f$ Maximum closing rate
        Pmax,  ///< \f$P^{\max}\f$ Maximum governor output
        Pmin,  ///< \f$P^{\min}\f$ Minimum governor output
        T4,    ///< \f$T_4\f$ Turbine bowl time constant
        K1,    ///< \f$K_1\f$ High-pressure fraction from turbine bowl
        K2,    ///< \f$K_2\f$ Low-pressure fraction from turbine bowl
        T5,    ///< \f$T_5\f$ Reheater time constant
        K3,    ///< \f$K_3\f$ High-pressure fraction from reheater
        K4,    ///< \f$K_4\f$ Low-pressure fraction from reheater
        T6,    ///< \f$T_6\f$ Crossover time constant
        K5,    ///< \f$K_5\f$ High-pressure fraction from crossover
        K6,    ///< \f$K_6\f$ Low-pressure fraction from crossover
        T7,    ///< \f$T_7\f$ Double-reheat time constant
        K7,    ///< \f$K_7\f$ High-pressure fraction from double reheat
        K8,    ///< \f$K_8\f$ Low-pressure fraction from double reheat
        dbH,   ///< \f$D_\mathrm{H}\f$ IEEEG1D speed deadband upper limit
        dbL,   ///< \f$D_\mathrm{L}\f$ IEEEG1D speed deadband lower limit
        db1,   ///< \f$D_\omega\f$ Speed deadband half-width
        Eps,   ///< \f$\epsilon\f$ Speed deadband hysteresis
        db2,   ///< \f$D_\mathrm{gv}\f$ Governor-output backlash width
        Trate, ///< \f$T^\mathrm{rate}\f$ Turbine-rating power base
        Gv1,   ///< \f$G_V^{(1)}\f$ Governor-output curve input point 1
        Pgv1,  ///< \f$P_\mathrm{GV}^{(1)}\f$ Governor-output curve value point 1
        Gv2,   ///< \f$G_V^{(2)}\f$ Governor-output curve input point 2
        Pgv2,  ///< \f$P_\mathrm{GV}^{(2)}\f$ Governor-output curve value point 2
        Gv3,   ///< \f$G_V^{(3)}\f$ Governor-output curve input point 3
        Pgv3,  ///< \f$P_\mathrm{GV}^{(3)}\f$ Governor-output curve value point 3
        Gv4,   ///< \f$G_V^{(4)}\f$ Governor-output curve input point 4
        Pgv4,  ///< \f$P_\mathrm{GV}^{(4)}\f$ Governor-output curve value point 4
        Gv5,   ///< \f$G_V^{(5)}\f$ Governor-output curve input point 5
        Pgv5,  ///< \f$P_\mathrm{GV}^{(5)}\f$ Governor-output curve value point 5
        Gv6,   ///< \f$G_V^{(6)}\f$ Governor-output curve input point 6
        Pgv6,  ///< \f$P_\mathrm{GV}^{(6)}\f$ Governor-output curve value point 6
      };

      /// Buses for the IEEEG1 governor model.
      enum class Ieeeg1Buses : size_t
      {
      };

      /// Signal inputs for the IEEEG1 governor model.
      enum class Ieeeg1SignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        pref,  ///< Optional governor reference signal ID
        paux,  ///< Optional auxiliary power input signal ID
      };

      /// Signal outputs for the IEEEG1 governor model.
      enum class Ieeeg1SignalOutputs : size_t
      {
        pmech_hp, ///< Required high-pressure mechanical-power output signal ID
        pmech_lp, ///< Optional low-pressure mechanical-power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Ieeeg1MonitorableVariables : size_t
      {
        pmech_hp,      ///< High-pressure mechanical-power output (system base)
        pmech_lp,      ///< Low-pressure mechanical-power output (system base)
        pgv,           ///< Governor output (component base)
        leadlag,       ///< Governor lead-lag state (component base)
        bowl,          ///< Turbine bowl state (component base)
        reheater,      ///< Reheater state (component base)
        crossover,     ///< Crossover state (component base)
        double_reheat, ///< Double-reheat state (component base)
      };

      /// Initial values for the IEEEG1 governor model.
      enum class Ieeeg1InitialValues : size_t
      {
        pmech_hp, ///< High-pressure mechanical-power output
        pmech_lp, ///< Low-pressure mechanical-power output
        speed,    ///< Machine speed deviation
        paux,     ///< Auxiliary power input
        pref,     ///< Governor reference
      };

      /**
       * @brief Model data for IEEEG1: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Ieeeg1
       */
      template <typename real_type, typename index_type>
      using Ieeeg1Data =
          ComponentData<real_type,
                        index_type,
                        Ieeeg1Parameters,
                        Ieeeg1Buses,
                        Ieeeg1SignalInputs,
                        Ieeeg1SignalOutputs,
                        Ieeeg1MonitorableVariables,
                        Ieeeg1InitialValues>;

      /// Type of the manifest of the IEEEG1 data
      using Ieeeg1Manifest = ComponentManifest<Ieeeg1Parameters,
                                               Ieeeg1Buses,
                                               Ieeeg1SignalInputs,
                                               Ieeeg1SignalOutputs,
                                               Ieeeg1MonitorableVariables,
                                               Ieeeg1InitialValues>;

      /// Units, symbols and descriptions of the IEEEG1 data
      inline constexpr Ieeeg1Manifest IEEEG1_MANIFEST{
          .class_name     = "Ieeeg1",
          .description    = "IEEE type 1 steam turbine-governor model with two shaft outputs",
          .parameters     = {{
              {Ieeeg1Parameters::K, "p.u.", "K", "Governor speed-control gain"},
              {Ieeeg1Parameters::T1, "s", "T_1", "Governor lead-lag denominator time constant"},
              {Ieeeg1Parameters::T2, "s", "T_2", "Governor lead-lag numerator time constant"},
              {Ieeeg1Parameters::T3, "s", "T_3", "Governor output servo time constant"},
              {Ieeeg1Parameters::Uo, "p.u./s", "U_\\mathrm{o}", "Maximum opening rate"},
              {Ieeeg1Parameters::Uc, "p.u./s", "U_\\mathrm{c}", "Maximum closing rate"},
              {Ieeeg1Parameters::Pmax, "p.u.", "P^{\\max}", "Maximum governor output"},
              {Ieeeg1Parameters::Pmin, "p.u.", "P^{\\min}", "Minimum governor output"},
              {Ieeeg1Parameters::T4, "s", "T_4", "Turbine bowl time constant"},
              {Ieeeg1Parameters::K1, "p.u.", "K_1", "High-pressure fraction from turbine bowl"},
              {Ieeeg1Parameters::K2, "p.u.", "K_2", "Low-pressure fraction from turbine bowl"},
              {Ieeeg1Parameters::T5, "s", "T_5", "Reheater time constant"},
              {Ieeeg1Parameters::K3, "p.u.", "K_3", "High-pressure fraction from reheater"},
              {Ieeeg1Parameters::K4, "p.u.", "K_4", "Low-pressure fraction from reheater"},
              {Ieeeg1Parameters::T6, "s", "T_6", "Crossover time constant"},
              {Ieeeg1Parameters::K5, "p.u.", "K_5", "High-pressure fraction from crossover"},
              {Ieeeg1Parameters::K6, "p.u.", "K_6", "Low-pressure fraction from crossover"},
              {Ieeeg1Parameters::T7, "s", "T_7", "Double-reheat time constant"},
              {Ieeeg1Parameters::K7, "p.u.", "K_7", "High-pressure fraction from double reheat"},
              {Ieeeg1Parameters::K8, "p.u.", "K_8", "Low-pressure fraction from double reheat"},
              {Ieeeg1Parameters::dbH, "p.u.", "D_\\mathrm{H}", "IEEEG1D speed deadband upper limit"},
              {Ieeeg1Parameters::dbL, "p.u.", "D_\\mathrm{L}", "IEEEG1D speed deadband lower limit"},
              {Ieeeg1Parameters::db1, "p.u.", "D_\\omega", "Speed deadband half-width"},
              {Ieeeg1Parameters::Eps, "p.u.", "\\epsilon", "Speed deadband hysteresis"},
              {Ieeeg1Parameters::db2, "p.u.", "D_\\mathrm{gv}", "Governor-output backlash width"},
              {Ieeeg1Parameters::Trate, "MW", "T^\\mathrm{rate}", "Turbine-rating power base"},
              {Ieeeg1Parameters::Gv1, "p.u.", "G_V^{(1)}", "Governor-output curve input point 1"},
              {Ieeeg1Parameters::Pgv1, "p.u.", "P_\\mathrm{GV}^{(1)}", "Governor-output curve value point 1"},
              {Ieeeg1Parameters::Gv2, "p.u.", "G_V^{(2)}", "Governor-output curve input point 2"},
              {Ieeeg1Parameters::Pgv2, "p.u.", "P_\\mathrm{GV}^{(2)}", "Governor-output curve value point 2"},
              {Ieeeg1Parameters::Gv3, "p.u.", "G_V^{(3)}", "Governor-output curve input point 3"},
              {Ieeeg1Parameters::Pgv3, "p.u.", "P_\\mathrm{GV}^{(3)}", "Governor-output curve value point 3"},
              {Ieeeg1Parameters::Gv4, "p.u.", "G_V^{(4)}", "Governor-output curve input point 4"},
              {Ieeeg1Parameters::Pgv4, "p.u.", "P_\\mathrm{GV}^{(4)}", "Governor-output curve value point 4"},
              {Ieeeg1Parameters::Gv5, "p.u.", "G_V^{(5)}", "Governor-output curve input point 5"},
              {Ieeeg1Parameters::Pgv5, "p.u.", "P_\\mathrm{GV}^{(5)}", "Governor-output curve value point 5"},
              {Ieeeg1Parameters::Gv6, "p.u.", "G_V^{(6)}", "Governor-output curve input point 6"},
              {Ieeeg1Parameters::Pgv6, "p.u.", "P_\\mathrm{GV}^{(6)}", "Governor-output curve value point 6"},
          }},
          .buses          = {},
          .inputs         = {{
              {Ieeeg1SignalInputs::speed, "Machine speed deviation"},
              {Ieeeg1SignalInputs::pref, "Governor reference, system base"},
              {Ieeeg1SignalInputs::paux, "Auxiliary power input, system base"},
          }},
          .outputs        = {{
              {Ieeeg1SignalOutputs::pmech_hp, "High-pressure mechanical-power output"},
              {Ieeeg1SignalOutputs::pmech_lp, "Low-pressure mechanical-power output"},
          }},
          .monitors       = {{
              {Ieeeg1MonitorableVariables::pmech_hp, "p.u.", "High-pressure mechanical-power output, system base"},
              {Ieeeg1MonitorableVariables::pmech_lp, "p.u.", "Low-pressure mechanical-power output, system base"},
              {Ieeeg1MonitorableVariables::pgv, "p.u.", "Governor output, component base"},
              {Ieeeg1MonitorableVariables::leadlag, "p.u.", "Governor lead-lag state, component base"},
              {Ieeeg1MonitorableVariables::bowl, "p.u.", "Turbine bowl state, component base"},
              {Ieeeg1MonitorableVariables::reheater, "p.u.", "Reheater state, component base"},
              {Ieeeg1MonitorableVariables::crossover, "p.u.", "Crossover state, component base"},
              {Ieeeg1MonitorableVariables::double_reheat, "p.u.", "Double-reheat state, component base"},
          }},
          .initial_values = {{
              {Ieeeg1InitialValues::pmech_hp, "p.u.", "High-pressure mechanical-power output"},
              {Ieeeg1InitialValues::pmech_lp, "p.u.", "Low-pressure mechanical-power output"},
              {Ieeeg1InitialValues::speed, "p.u.", "Machine speed deviation"},
              {Ieeeg1InitialValues::paux, "p.u.", "Auxiliary power input"},
              {Ieeeg1InitialValues::pref, "p.u.", "Governor reference"},
          }},
      };

      static_assert(IEEEG1_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
