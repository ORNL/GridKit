/**
 * @file Tgov3Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the TGOV3 governor model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the TGOV3 governor model.
      enum class Tgov3Parameters : size_t
      {
        Trate, ///< \f$T^\mathrm{rate}\f$ Turbine-rating power base
        K,     ///< \f$K\f$ Governor gain, reciprocal of droop
        T1,    ///< \f$T_1\f$ Governor lag time constant
        T2,    ///< \f$T_2\f$ Governor lead time constant
        T3,    ///< \f$T_3\f$ Valve positioner time constant
        Uo,    ///< \f$U_\mathrm{o}\f$ Maximum valve opening velocity
        Uc,    ///< \f$U_\mathrm{c}\f$ Maximum valve closing velocity
        Pmax,  ///< \f$P^{\max}\f$ Maximum valve opening
        Pmin,  ///< \f$P^{\min}\f$ Minimum valve opening
        T4,    ///< \f$T_4\f$ Steam bowl time constant
        K1,    ///< \f$K_1\f$ Power fraction of the steam bowl
        T5,    ///< \f$T_5\f$ Reheater time constant
        K2,    ///< \f$K_2\f$ Power fraction of the intercept valve flow
        T6,    ///< \f$T_6\f$ Crossover time constant
        K3,    ///< \f$K_3\f$ Power fraction of the crossover
        Prmax, ///< \f$P_\mathrm{R}^{\max}\f$ Maximum reheater pressure
        Gv1,   ///< \f$G_V^{(1)}\f$ Intercept valve curve position point 1
        Pgv1,  ///< \f$P_\mathrm{GV}^{(1)}\f$ Intercept valve curve flow point 1
        Gv2,   ///< \f$G_V^{(2)}\f$ Intercept valve curve position point 2
        Pgv2,  ///< \f$P_\mathrm{GV}^{(2)}\f$ Intercept valve curve flow point 2
        Gv3,   ///< \f$G_V^{(3)}\f$ Intercept valve curve position point 3
        Pgv3,  ///< \f$P_\mathrm{GV}^{(3)}\f$ Intercept valve curve flow point 3
        Gv4,   ///< \f$G_V^{(4)}\f$ Intercept valve curve position point 4
        Pgv4,  ///< \f$P_\mathrm{GV}^{(4)}\f$ Intercept valve curve flow point 4
        Gv5,   ///< \f$G_V^{(5)}\f$ Intercept valve curve position point 5
        Pgv5,  ///< \f$P_\mathrm{GV}^{(5)}\f$ Intercept valve curve flow point 5
        Gv6,   ///< \f$G_V^{(6)}\f$ Intercept valve curve position point 6
        Pgv6,  ///< \f$P_\mathrm{GV}^{(6)}\f$ Intercept valve curve flow point 6
        dbH,   ///< \f$D_\mathrm{H}\f$ Speed deadband upper limit
        dbL,   ///< \f$D_\mathrm{L}\f$ Speed deadband lower limit
      };

      /// Buses for the TGOV3 governor model.
      enum class Tgov3Buses : size_t
      {
      };

      /// Signal inputs for the TGOV3 governor model.
      enum class Tgov3SignalInputs : size_t
      {
        speed,  ///< Optional machine speed deviation signal ID
        ivalve, ///< Optional intercept valve position signal ID
        pref,   ///< Optional active-power reference signal ID
        paux,   ///< Optional auxiliary power input signal ID
      };

      /// Signal outputs for the TGOV3 governor model.
      enum class Tgov3SignalOutputs : size_t
      {
        pmech, ///< Required mechanical power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Tgov3MonitorableVariables : size_t
      {
        pmech,  ///< Mechanical power output (system base)
        valve,  ///< Valve opening (component base)
        reheat, ///< Reheater pressure (component base)
      };

      /// Initial values for the TGOV3 governor model.
      enum class Tgov3InitialValues : size_t
      {
        pmech,  ///< Mechanical power output
        speed,  ///< Machine speed deviation
        ivalve, ///< Intercept valve position
        paux,   ///< Auxiliary power input
        pref,   ///< Active-power reference
      };

      /**
       * @brief Model data for TGOV3: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Tgov3
       */
      template <typename real_type, typename index_type>
      using Tgov3Data =
          ComponentData<real_type,
                        index_type,
                        Tgov3Parameters,
                        Tgov3Buses,
                        Tgov3SignalInputs,
                        Tgov3SignalOutputs,
                        Tgov3MonitorableVariables,
                        Tgov3InitialValues>;

      /// Type of the manifest of the TGOV3 data
      using Tgov3Manifest = ComponentManifest<Tgov3Parameters,
                                              Tgov3Buses,
                                              Tgov3SignalInputs,
                                              Tgov3SignalOutputs,
                                              Tgov3MonitorableVariables,
                                              Tgov3InitialValues>;

      /// Units, symbols and descriptions of the TGOV3 data
      inline constexpr Tgov3Manifest TGOV3_MANIFEST{
          .class_name     = "Tgov3",
          .description    = "Modified IEEE type 1 steam turbine-governor model with an intercept valve for fast valving",
          .parameters     = {{
              {Tgov3Parameters::Trate, "MW", "T^\\mathrm{rate}", "Turbine-rating power base"},
              {Tgov3Parameters::K, "p.u.", "K", "Governor gain, reciprocal of droop"},
              {Tgov3Parameters::T1, "s", "T_1", "Governor lag time constant"},
              {Tgov3Parameters::T2, "s", "T_2", "Governor lead time constant"},
              {Tgov3Parameters::T3, "s", "T_3", "Valve positioner time constant"},
              {Tgov3Parameters::Uo, "p.u./s", "U_\\mathrm{o}", "Maximum valve opening velocity"},
              {Tgov3Parameters::Uc, "p.u./s", "U_\\mathrm{c}", "Maximum valve closing velocity"},
              {Tgov3Parameters::Pmax, "p.u.", "P^{\\max}", "Maximum valve opening"},
              {Tgov3Parameters::Pmin, "p.u.", "P^{\\min}", "Minimum valve opening"},
              {Tgov3Parameters::T4, "s", "T_4", "Steam bowl time constant"},
              {Tgov3Parameters::K1, "p.u.", "K_1", "Power fraction of the steam bowl"},
              {Tgov3Parameters::T5, "s", "T_5", "Reheater time constant"},
              {Tgov3Parameters::K2, "p.u.", "K_2", "Power fraction of the intercept valve flow"},
              {Tgov3Parameters::T6, "s", "T_6", "Crossover time constant"},
              {Tgov3Parameters::K3, "p.u.", "K_3", "Power fraction of the crossover"},
              {Tgov3Parameters::Prmax, "p.u.", "P_\\mathrm{R}^{\\max}", "Maximum reheater pressure"},
              {Tgov3Parameters::Gv1, "p.u.", "G_V^{(1)}", "Intercept valve curve position point 1"},
              {Tgov3Parameters::Pgv1, "p.u.", "P_\\mathrm{GV}^{(1)}", "Intercept valve curve flow point 1"},
              {Tgov3Parameters::Gv2, "p.u.", "G_V^{(2)}", "Intercept valve curve position point 2"},
              {Tgov3Parameters::Pgv2, "p.u.", "P_\\mathrm{GV}^{(2)}", "Intercept valve curve flow point 2"},
              {Tgov3Parameters::Gv3, "p.u.", "G_V^{(3)}", "Intercept valve curve position point 3"},
              {Tgov3Parameters::Pgv3, "p.u.", "P_\\mathrm{GV}^{(3)}", "Intercept valve curve flow point 3"},
              {Tgov3Parameters::Gv4, "p.u.", "G_V^{(4)}", "Intercept valve curve position point 4"},
              {Tgov3Parameters::Pgv4, "p.u.", "P_\\mathrm{GV}^{(4)}", "Intercept valve curve flow point 4"},
              {Tgov3Parameters::Gv5, "p.u.", "G_V^{(5)}", "Intercept valve curve position point 5"},
              {Tgov3Parameters::Pgv5, "p.u.", "P_\\mathrm{GV}^{(5)}", "Intercept valve curve flow point 5"},
              {Tgov3Parameters::Gv6, "p.u.", "G_V^{(6)}", "Intercept valve curve position point 6"},
              {Tgov3Parameters::Pgv6, "p.u.", "P_\\mathrm{GV}^{(6)}", "Intercept valve curve flow point 6"},
              {Tgov3Parameters::dbH, "p.u.", "D_\\mathrm{H}", "Speed deadband upper limit"},
              {Tgov3Parameters::dbL, "p.u.", "D_\\mathrm{L}", "Speed deadband lower limit"},
          }},
          .buses          = {},
          .inputs         = {{
              {Tgov3SignalInputs::speed, "Machine speed deviation"},
              {Tgov3SignalInputs::ivalve, "Intercept valve position"},
              {Tgov3SignalInputs::pref, "Active-power reference, system base"},
              {Tgov3SignalInputs::paux, "Auxiliary power input, system base"},
          }},
          .outputs        = {{
              {Tgov3SignalOutputs::pmech, "Mechanical power output"},
          }},
          .monitors       = {{
              {Tgov3MonitorableVariables::pmech, "p.u.", "Mechanical power output, system base"},
              {Tgov3MonitorableVariables::valve, "p.u.", "Valve opening, component base"},
              {Tgov3MonitorableVariables::reheat, "p.u.", "Reheater pressure, component base"},
          }},
          .initial_values = {{
              {Tgov3InitialValues::pmech, "p.u.", "Mechanical power output"},
              {Tgov3InitialValues::speed, "p.u.", "Machine speed deviation"},
              {Tgov3InitialValues::ivalve, "p.u.", "Intercept valve position"},
              {Tgov3InitialValues::paux, "p.u.", "Auxiliary power input"},
              {Tgov3InitialValues::pref, "p.u.", "Active-power reference"},
          }},
      };

      static_assert(TGOV3_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
