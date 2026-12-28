/**
 * @file Ieeeg1Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enumerations and manifest of the IEEEG1 turbine-governor data.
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
      /// Parameters of an `Ieeeg1`
      enum class Ieeeg1Parameters : size_t
      {
        Trate, ///< Turbine rating
        K,     ///< Governor speed-control gain
        T1,    ///< Governor lead-lag denominator time constant
        T2,    ///< Governor lead-lag numerator time constant
        T3,    ///< Governor output servo time constant
        Uo,    ///< Maximum opening rate
        Uc,    ///< Maximum closing rate
        Pmax,  ///< Maximum governor output
        Pmin,  ///< Minimum governor output
        T4,    ///< Turbine bowl time constant
        K1,    ///< High-pressure fraction from the turbine bowl
        K2,    ///< Low-pressure fraction from the turbine bowl
        T5,    ///< Reheater time constant
        K3,    ///< High-pressure fraction from the reheater
        K4,    ///< Low-pressure fraction from the reheater
        T6,    ///< Crossover time constant
        K5,    ///< High-pressure fraction from the crossover
        K6,    ///< Low-pressure fraction from the crossover
        T7,    ///< Double-reheat time constant
        K7,    ///< High-pressure fraction from the double reheat
        K8,    ///< Low-pressure fraction from the double reheat
        db1,   ///< Type 1 speed deadband threshold
        Eps,   ///< Deadband hysteresis, which is not supported
        db2,   ///< Governor-output backlash, which is not supported
        Gv1,   ///< Governor-output point 1 of the gain curve
        Gv2,   ///< Governor-output point 2 of the gain curve
        Gv3,   ///< Governor-output point 3 of the gain curve
        Gv4,   ///< Governor-output point 4 of the gain curve
        Gv5,   ///< Governor-output point 5 of the gain curve
        Gv6,   ///< Governor-output point 6 of the gain curve
        Pgv1,  ///< Flow point 1 of the gain curve
        Pgv2,  ///< Flow point 2 of the gain curve
        Pgv3,  ///< Flow point 3 of the gain curve
        Pgv4,  ///< Flow point 4 of the gain curve
        Pgv5,  ///< Flow point 5 of the gain curve
        Pgv6,  ///< Flow point 6 of the gain curve
      };

      /// Buses of an `Ieeeg1`
      enum class Ieeeg1Buses : size_t
      {
      };

      /// Signal inputs of an `Ieeeg1`
      enum class Ieeeg1SignalInputs : size_t
      {
        speed, ///< Machine speed deviation
        pref,  ///< Load reference on system base
        paux,  ///< Auxiliary power on system base
      };

      /// Signal outputs of an `Ieeeg1`
      enum class Ieeeg1SignalOutputs : size_t
      {
        pmech_hp, ///< High-pressure mechanical power on system base
        pmech_lp, ///< Low-pressure mechanical power on system base
      };

      /// Monitorable variables of an `Ieeeg1`
      enum class Ieeeg1MonitorableVariables : size_t
      {
        pmech_hp,      ///< High-pressure mechanical power on system base
        pmech_lp,      ///< Low-pressure mechanical power on system base
        pgv,           ///< Governor output on component base
        leadlag,       ///< Governor lead-lag state
        bowl,          ///< Turbine bowl state on component base
        reheater,      ///< Reheater state on component base
        crossover,     ///< Crossover state on component base
        double_reheat, ///< Double-reheat state on component base
      };

      /// Initial values of an `Ieeeg1`
      enum class Ieeeg1InitialValues : size_t
      {
        speed,    ///< Machine speed deviation
        pref,     ///< Load reference on system base
        paux,     ///< Auxiliary power on system base
        pmech_hp, ///< High-pressure mechanical power on system base
        pmech_lp, ///< Low-pressure mechanical power on system base
      };

      /// Type of the manifest of an `Ieeeg1`
      using Ieeeg1Manifest = ComponentManifest<Ieeeg1Parameters,
                                               Ieeeg1Buses,
                                               Ieeeg1SignalInputs,
                                               Ieeeg1SignalOutputs,
                                               Ieeeg1MonitorableVariables,
                                               Ieeeg1InitialValues>;

      /// Units, symbols and descriptions of an `Ieeeg1`
      inline constexpr Ieeeg1Manifest IEEEG1_MANIFEST{
          .class_name     = "Ieeeg1",
          .description    = "IEEE type 1 steam turbine-governor model",
          .parameters     = {{
              {Ieeeg1Parameters::Trate, "MW", "T^\\mathrm{rate}", "Turbine rating"},
              {Ieeeg1Parameters::K, "p.u.", "K", "Governor speed-control gain"},
              {Ieeeg1Parameters::T1, "s", "T_1", "Governor lead-lag denominator time constant"},
              {Ieeeg1Parameters::T2, "s", "T_2", "Governor lead-lag numerator time constant"},
              {Ieeeg1Parameters::T3, "s", "T_3", "Governor output servo time constant"},
              {Ieeeg1Parameters::Uo, "p.u./s", "U_\\mathrm{o}", "Maximum opening rate"},
              {Ieeeg1Parameters::Uc, "p.u./s", "U_\\mathrm{c}", "Maximum closing rate"},
              {Ieeeg1Parameters::Pmax, "p.u.", "P^{\\max}", "Maximum governor output"},
              {Ieeeg1Parameters::Pmin, "p.u.", "P^{\\min}", "Minimum governor output"},
              {Ieeeg1Parameters::T4, "s", "T_4", "Turbine bowl time constant"},
              {Ieeeg1Parameters::K1, "p.u.", "K_1", "High-pressure fraction from the turbine bowl"},
              {Ieeeg1Parameters::K2, "p.u.", "K_2", "Low-pressure fraction from the turbine bowl"},
              {Ieeeg1Parameters::T5, "s", "T_5", "Reheater time constant"},
              {Ieeeg1Parameters::K3, "p.u.", "K_3", "High-pressure fraction from the reheater"},
              {Ieeeg1Parameters::K4, "p.u.", "K_4", "Low-pressure fraction from the reheater"},
              {Ieeeg1Parameters::T6, "s", "T_6", "Crossover time constant"},
              {Ieeeg1Parameters::K5, "p.u.", "K_5", "High-pressure fraction from the crossover"},
              {Ieeeg1Parameters::K6, "p.u.", "K_6", "Low-pressure fraction from the crossover"},
              {Ieeeg1Parameters::T7, "s", "T_7", "Double-reheat time constant"},
              {Ieeeg1Parameters::K7, "p.u.", "K_7", "High-pressure fraction from the double reheat"},
              {Ieeeg1Parameters::K8, "p.u.", "K_8", "Low-pressure fraction from the double reheat"},
              {Ieeeg1Parameters::db1, "p.u.", "D_{\\omega}", "Type 1 speed deadband threshold"},
              {Ieeeg1Parameters::Eps, "p.u.", "\\epsilon", "Deadband hysteresis, which is not supported"},
              {Ieeeg1Parameters::db2, "p.u.", "D_{\\mathrm{gv}}", "Governor-output backlash, which is not supported"},
              {Ieeeg1Parameters::Gv1, "p.u.", "G_V^{(1)}", "Governor-output point 1 of the gain curve"},
              {Ieeeg1Parameters::Gv2, "p.u.", "G_V^{(2)}", "Governor-output point 2 of the gain curve"},
              {Ieeeg1Parameters::Gv3, "p.u.", "G_V^{(3)}", "Governor-output point 3 of the gain curve"},
              {Ieeeg1Parameters::Gv4, "p.u.", "G_V^{(4)}", "Governor-output point 4 of the gain curve"},
              {Ieeeg1Parameters::Gv5, "p.u.", "G_V^{(5)}", "Governor-output point 5 of the gain curve"},
              {Ieeeg1Parameters::Gv6, "p.u.", "G_V^{(6)}", "Governor-output point 6 of the gain curve"},
              {Ieeeg1Parameters::Pgv1, "p.u.", "P_{\\mathrm{GV}}^{(1)}", "Flow point 1 of the gain curve"},
              {Ieeeg1Parameters::Pgv2, "p.u.", "P_{\\mathrm{GV}}^{(2)}", "Flow point 2 of the gain curve"},
              {Ieeeg1Parameters::Pgv3, "p.u.", "P_{\\mathrm{GV}}^{(3)}", "Flow point 3 of the gain curve"},
              {Ieeeg1Parameters::Pgv4, "p.u.", "P_{\\mathrm{GV}}^{(4)}", "Flow point 4 of the gain curve"},
              {Ieeeg1Parameters::Pgv5, "p.u.", "P_{\\mathrm{GV}}^{(5)}", "Flow point 5 of the gain curve"},
              {Ieeeg1Parameters::Pgv6, "p.u.", "P_{\\mathrm{GV}}^{(6)}", "Flow point 6 of the gain curve"},
          }},
          .buses          = {},
          .inputs         = {{
              {Ieeeg1SignalInputs::speed, "Machine speed deviation"},
              {Ieeeg1SignalInputs::pref, "Load reference on system base"},
              {Ieeeg1SignalInputs::paux, "Auxiliary power on system base"},
          }},
          .outputs        = {{
              {Ieeeg1SignalOutputs::pmech_hp, "High-pressure mechanical power on system base"},
              {Ieeeg1SignalOutputs::pmech_lp, "Low-pressure mechanical power on system base"},
          }},
          .monitors       = {{
              {Ieeeg1MonitorableVariables::pmech_hp, "p.u.", "High-pressure mechanical power on system base"},
              {Ieeeg1MonitorableVariables::pmech_lp, "p.u.", "Low-pressure mechanical power on system base"},
              {Ieeeg1MonitorableVariables::pgv, "p.u.", "Governor output on component base"},
              {Ieeeg1MonitorableVariables::leadlag, "p.u.", "Governor lead-lag state"},
              {Ieeeg1MonitorableVariables::bowl, "p.u.", "Turbine bowl state on component base"},
              {Ieeeg1MonitorableVariables::reheater, "p.u.", "Reheater state on component base"},
              {Ieeeg1MonitorableVariables::crossover, "p.u.", "Crossover state on component base"},
              {Ieeeg1MonitorableVariables::double_reheat, "p.u.", "Double-reheat state on component base"},
          }},
          .initial_values = {{
              {Ieeeg1InitialValues::speed, "p.u.", "Machine speed deviation"},
              {Ieeeg1InitialValues::pref, "p.u.", "Load reference on system base"},
              {Ieeeg1InitialValues::paux, "p.u.", "Auxiliary power on system base"},
              {Ieeeg1InitialValues::pmech_hp, "p.u.", "High-pressure mechanical power on system base"},
              {Ieeeg1InitialValues::pmech_lp, "p.u.", "Low-pressure mechanical power on system base"},
          }},
      };

      static_assert(IEEEG1_MANIFEST.complete());
    } // namespace Controller
  } // namespace Model
} // namespace GridKit
