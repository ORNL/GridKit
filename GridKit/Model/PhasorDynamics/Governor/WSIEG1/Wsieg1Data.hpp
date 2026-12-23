/**
 * @file Wsieg1Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the WSIEG1 governor model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the WSIEG1 governor model.
      enum class Wsieg1Parameters : size_t
      {
        Trate,  ///< \f$T^\mathrm{rate}\f$ Turbine-rating power base
        K,      ///< \f$K\f$ Governor gain, reciprocal of droop
        T1,     ///< \f$T_1\f$ Governor lag time constant
        T2,     ///< \f$T_2\f$ Governor lead time constant
        T3,     ///< \f$T_3\f$ Valve positioner time constant
        Uo,     ///< \f$U_\mathrm{o}\f$ Maximum valve opening velocity
        Uc,     ///< \f$U_\mathrm{c}\f$ Maximum valve closing velocity
        Pmax,   ///< \f$P^{\max}\f$ Maximum valve opening
        Pmin,   ///< \f$P^{\min}\f$ Minimum valve opening
        T4,     ///< \f$T_4\f$ Steam bowl time constant
        K1,     ///< \f$K_1\f$ High-pressure power fraction of stage 1
        K2,     ///< \f$K_2\f$ Low-pressure power fraction of stage 1
        T5,     ///< \f$T_5\f$ Reheater time constant
        K3,     ///< \f$K_3\f$ High-pressure power fraction of stage 2
        K4,     ///< \f$K_4\f$ Low-pressure power fraction of stage 2
        T6,     ///< \f$T_6\f$ Crossover time constant
        K5,     ///< \f$K_5\f$ High-pressure power fraction of stage 3
        K6,     ///< \f$K_6\f$ Low-pressure power fraction of stage 3
        T7,     ///< \f$T_7\f$ Double-reheat time constant
        K7,     ///< \f$K_7\f$ High-pressure power fraction of stage 4
        K8,     ///< \f$K_8\f$ Low-pressure power fraction of stage 4
        db1pu,  ///< \f$D_1\f$ Speed deadband half-width
        Err,    ///< \f$\epsilon\f$ Deadband hysteresis
        db2pu,  ///< \f$D_2\f$ Valve backlash width
        Gv1,    ///< \f$G_V^{(1)}\f$ Valve opening of gain curve point 1
        Pgv1,   ///< \f$P_\mathrm{GV}^{(1)}\f$ Power of gain curve point 1
        Gv2,    ///< \f$G_V^{(2)}\f$ Valve opening of gain curve point 2
        Pgv2,   ///< \f$P_\mathrm{GV}^{(2)}\f$ Power of gain curve point 2
        Gv3,    ///< \f$G_V^{(3)}\f$ Valve opening of gain curve point 3
        Pgv3,   ///< \f$P_\mathrm{GV}^{(3)}\f$ Power of gain curve point 3
        Gv4,    ///< \f$G_V^{(4)}\f$ Valve opening of gain curve point 4
        Pgv4,   ///< \f$P_\mathrm{GV}^{(4)}\f$ Power of gain curve point 4
        Gv5,    ///< \f$G_V^{(5)}\f$ Valve opening of gain curve point 5
        Pgv5,   ///< \f$P_\mathrm{GV}^{(5)}\f$ Power of gain curve point 5
        Iblock, ///< \f$I_\mathrm{block}\f$ Valve limit initialization option
      };

      /// Buses for the WSIEG1 governor model.
      enum class Wsieg1Buses : size_t
      {
      };

      /// Signal inputs for the WSIEG1 governor model.
      enum class Wsieg1SignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        pref,  ///< Optional active-power reference signal ID
        paux,  ///< Optional auxiliary power input signal ID
      };

      /// Signal outputs for the WSIEG1 governor model.
      enum class Wsieg1SignalOutputs : size_t
      {
        pmech,   ///< Required high-pressure mechanical power output signal ID
        pmechlp, ///< Optional low-pressure mechanical power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Wsieg1MonitorableVariables : size_t
      {
        pmech,   ///< High-pressure mechanical power output (system base)
        pmechlp, ///< Low-pressure mechanical power output (system base)
        valve,   ///< Valve opening (component base)
      };

      /// Initial values for the WSIEG1 governor model.
      enum class Wsieg1InitialValues : size_t
      {
        pmech,   ///< High-pressure mechanical power output
        pmechlp, ///< Low-pressure mechanical power output
        speed,   ///< Machine speed deviation
        paux,    ///< Auxiliary power input
        pref,    ///< Active-power reference
      };

      /**
       * @brief Model data for WSIEG1: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Wsieg1
       */
      template <typename real_type, typename index_type>
      using Wsieg1Data =
          ComponentData<real_type,
                        index_type,
                        Wsieg1Parameters,
                        Wsieg1Buses,
                        Wsieg1SignalInputs,
                        Wsieg1SignalOutputs,
                        Wsieg1MonitorableVariables,
                        Wsieg1InitialValues>;

      /// Type of the manifest of the WSIEG1 data
      using Wsieg1Manifest = ComponentManifest<Wsieg1Parameters,
                                               Wsieg1Buses,
                                               Wsieg1SignalInputs,
                                               Wsieg1SignalOutputs,
                                               Wsieg1MonitorableVariables,
                                               Wsieg1InitialValues>;

      /// Units, symbols and descriptions of the WSIEG1 data
      inline constexpr Wsieg1Manifest WSIEG1_MANIFEST{
          .class_name     = "Wsieg1",
          .description    = "WECC modified IEEE type 1 steam turbine-governor model with two shaft outputs",
          .parameters     = {{
              {Wsieg1Parameters::Trate, "MW", "T^\\mathrm{rate}", "Turbine-rating power base"},
              {Wsieg1Parameters::K, "p.u.", "K", "Governor gain, reciprocal of droop"},
              {Wsieg1Parameters::T1, "s", "T_1", "Governor lag time constant"},
              {Wsieg1Parameters::T2, "s", "T_2", "Governor lead time constant"},
              {Wsieg1Parameters::T3, "s", "T_3", "Valve positioner time constant"},
              {Wsieg1Parameters::Uo, "p.u./s", "U_\\mathrm{o}", "Maximum valve opening velocity"},
              {Wsieg1Parameters::Uc, "p.u./s", "U_\\mathrm{c}", "Maximum valve closing velocity"},
              {Wsieg1Parameters::Pmax, "p.u.", "P^{\\max}", "Maximum valve opening"},
              {Wsieg1Parameters::Pmin, "p.u.", "P^{\\min}", "Minimum valve opening"},
              {Wsieg1Parameters::T4, "s", "T_4", "Steam bowl time constant"},
              {Wsieg1Parameters::K1, "p.u.", "K_1", "High-pressure power fraction of stage 1"},
              {Wsieg1Parameters::K2, "p.u.", "K_2", "Low-pressure power fraction of stage 1"},
              {Wsieg1Parameters::T5, "s", "T_5", "Reheater time constant"},
              {Wsieg1Parameters::K3, "p.u.", "K_3", "High-pressure power fraction of stage 2"},
              {Wsieg1Parameters::K4, "p.u.", "K_4", "Low-pressure power fraction of stage 2"},
              {Wsieg1Parameters::T6, "s", "T_6", "Crossover time constant"},
              {Wsieg1Parameters::K5, "p.u.", "K_5", "High-pressure power fraction of stage 3"},
              {Wsieg1Parameters::K6, "p.u.", "K_6", "Low-pressure power fraction of stage 3"},
              {Wsieg1Parameters::T7, "s", "T_7", "Double-reheat time constant"},
              {Wsieg1Parameters::K7, "p.u.", "K_7", "High-pressure power fraction of stage 4"},
              {Wsieg1Parameters::K8, "p.u.", "K_8", "Low-pressure power fraction of stage 4"},
              {Wsieg1Parameters::db1pu, "p.u.", "D_1", "Speed deadband half-width"},
              {Wsieg1Parameters::Err, "p.u.", "\\epsilon", "Deadband hysteresis"},
              {Wsieg1Parameters::db2pu, "p.u.", "D_2", "Valve backlash width"},
              {Wsieg1Parameters::Gv1, "p.u.", "G_V^{(1)}", "Valve opening of gain curve point 1"},
              {Wsieg1Parameters::Pgv1, "p.u.", "P_\\mathrm{GV}^{(1)}", "Power of gain curve point 1"},
              {Wsieg1Parameters::Gv2, "p.u.", "G_V^{(2)}", "Valve opening of gain curve point 2"},
              {Wsieg1Parameters::Pgv2, "p.u.", "P_\\mathrm{GV}^{(2)}", "Power of gain curve point 2"},
              {Wsieg1Parameters::Gv3, "p.u.", "G_V^{(3)}", "Valve opening of gain curve point 3"},
              {Wsieg1Parameters::Pgv3, "p.u.", "P_\\mathrm{GV}^{(3)}", "Power of gain curve point 3"},
              {Wsieg1Parameters::Gv4, "p.u.", "G_V^{(4)}", "Valve opening of gain curve point 4"},
              {Wsieg1Parameters::Pgv4, "p.u.", "P_\\mathrm{GV}^{(4)}", "Power of gain curve point 4"},
              {Wsieg1Parameters::Gv5, "p.u.", "G_V^{(5)}", "Valve opening of gain curve point 5"},
              {Wsieg1Parameters::Pgv5, "p.u.", "P_\\mathrm{GV}^{(5)}", "Power of gain curve point 5"},
              {Wsieg1Parameters::Iblock, "integer", "I_\\mathrm{block}", "Valve limit initialization option"},
          }},
          .buses          = {},
          .inputs         = {{
              {Wsieg1SignalInputs::speed, "Machine speed deviation"},
              {Wsieg1SignalInputs::pref, "Active-power reference, system base"},
              {Wsieg1SignalInputs::paux, "Auxiliary power input, system base"},
          }},
          .outputs        = {{
              {Wsieg1SignalOutputs::pmech, "High-pressure mechanical power output"},
              {Wsieg1SignalOutputs::pmechlp, "Low-pressure mechanical power output"},
          }},
          .monitors       = {{
              {Wsieg1MonitorableVariables::pmech, "p.u.", "High-pressure mechanical power output, system base"},
              {Wsieg1MonitorableVariables::pmechlp, "p.u.", "Low-pressure mechanical power output, system base"},
              {Wsieg1MonitorableVariables::valve, "p.u.", "Valve opening, component base"},
          }},
          .initial_values = {{
              {Wsieg1InitialValues::pmech, "p.u.", "High-pressure mechanical power output"},
              {Wsieg1InitialValues::pmechlp, "p.u.", "Low-pressure mechanical power output"},
              {Wsieg1InitialValues::speed, "p.u.", "Machine speed deviation"},
              {Wsieg1InitialValues::paux, "p.u.", "Auxiliary power input"},
              {Wsieg1InitialValues::pref, "p.u.", "Active-power reference"},
          }},
      };

      static_assert(WSIEG1_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
