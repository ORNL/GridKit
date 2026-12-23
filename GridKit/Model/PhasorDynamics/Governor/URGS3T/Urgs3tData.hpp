/**
 * @file Urgs3tData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the URGS3T governor model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the URGS3T governor model.
      enum class Urgs3tParameters : size_t
      {
        MWCap, ///< \f$P^\mathrm{cap}\f$ Turbine-rating power base
        R,     ///< \f$R\f$ Permanent droop
        T1,    ///< \f$T_1\f$ Governor mechanism time constant
        T2,    ///< \f$T_2\f$ Turbine power time constant
        T3,    ///< \f$T_3\f$ Turbine exhaust temperature time constant
        Lmax,  ///< \f$L^{\max}\f$ Ambient temperature load limit
        Kt,    ///< \f$K_T\f$ Temperature limiter gain
        Vmax,  ///< \f$V^{\max}\f$ Maximum valve position
        Vmin,  ///< \f$V^{\min}\f$ Minimum valve position
        Dturb, ///< \f$D_\mathrm{turb}\f$ Turbine damping coefficient
        Fidle, ///< \f$F_\mathrm{idle}\f$ Fuel flow at zero power output
        Rmax,  ///< \f$R^{\max}\f$ Maximum valve opening rate
        Linc,  ///< \f$L_\mathrm{inc}\f$ Valve position change allowed at the fast rate
        Tltr,  ///< \f$T_\mathrm{ltr}\f$ Valve position averaging time constant
        Ltrat, ///< \f$L_\mathrm{trat}\f$ Maximum long-term valve opening rate
        A,     ///< \f$A\f$ Turbine lead scale factor
        B,     ///< \f$B\f$ Turbine lag scale factor
        db1pu, ///< \f$D_1\f$ Power-error deadband half-width
        Err,   ///< \f$\epsilon\f$ Deadband hysteresis
        db2pu, ///< \f$D_2\f$ Valve backlash width
        Gv1,   ///< \f$G_V^{(1)}\f$ Valve opening of gain curve point 1
        Pgv1,  ///< \f$P_\mathrm{GV}^{(1)}\f$ Power of gain curve point 1
        Gv2,   ///< \f$G_V^{(2)}\f$ Valve opening of gain curve point 2
        Pgv2,  ///< \f$P_\mathrm{GV}^{(2)}\f$ Power of gain curve point 2
        Gv3,   ///< \f$G_V^{(3)}\f$ Valve opening of gain curve point 3
        Pgv3,  ///< \f$P_\mathrm{GV}^{(3)}\f$ Power of gain curve point 3
        Gv4,   ///< \f$G_V^{(4)}\f$ Valve opening of gain curve point 4
        Pgv4,  ///< \f$P_\mathrm{GV}^{(4)}\f$ Power of gain curve point 4
        Gv5,   ///< \f$G_V^{(5)}\f$ Valve opening of gain curve point 5
        Pgv5,  ///< \f$P_\mathrm{GV}^{(5)}\f$ Power of gain curve point 5
        Ka,    ///< \f$K_a\f$ Governor gain
        T4,    ///< \f$T_4\f$ Governor lead time constant
        T5,    ///< \f$T_5\f$ Governor lag time constant
      };

      /// Buses for the URGS3T governor model.
      enum class Urgs3tBuses : size_t
      {
      };

      /// Signal inputs for the URGS3T governor model.
      enum class Urgs3tSignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        pref,  ///< Optional active-power reference signal ID
        paux,  ///< Optional auxiliary power input signal ID
      };

      /// Signal outputs for the URGS3T governor model.
      enum class Urgs3tSignalOutputs : size_t
      {
        pmech, ///< Required mechanical power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Urgs3tMonitorableVariables : size_t
      {
        pmech,       ///< Mechanical power output (system base)
        valve,       ///< Valve position (component base)
        temperature, ///< Exhaust temperature (component base)
      };

      /// Initial values for the URGS3T governor model.
      enum class Urgs3tInitialValues : size_t
      {
        pmech, ///< Mechanical power output
        speed, ///< Machine speed deviation
        paux,  ///< Auxiliary power input
        pref,  ///< Active-power reference
      };

      /**
       * @brief Model data for URGS3T: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Urgs3t
       */
      template <typename real_type, typename index_type>
      using Urgs3tData =
          ComponentData<real_type,
                        index_type,
                        Urgs3tParameters,
                        Urgs3tBuses,
                        Urgs3tSignalInputs,
                        Urgs3tSignalOutputs,
                        Urgs3tMonitorableVariables,
                        Urgs3tInitialValues>;

      /// Type of the manifest of the URGS3T data
      using Urgs3tManifest = ComponentManifest<Urgs3tParameters,
                                               Urgs3tBuses,
                                               Urgs3tSignalInputs,
                                               Urgs3tSignalOutputs,
                                               Urgs3tMonitorableVariables,
                                               Urgs3tInitialValues>;

      /// Units, symbols and descriptions of the URGS3T data
      inline constexpr Urgs3tManifest URGS3T_MANIFEST{
          .class_name     = "Urgs3t",
          .description    = "WECC gas turbine-governor model with a temperature load limit and a two-level valve rate limit",
          .parameters     = {{
              {Urgs3tParameters::MWCap, "MW", "P^\\mathrm{cap}", "Turbine-rating power base"},
              {Urgs3tParameters::R, "p.u.", "R", "Permanent droop"},
              {Urgs3tParameters::T1, "s", "T_1", "Governor mechanism time constant"},
              {Urgs3tParameters::T2, "s", "T_2", "Turbine power time constant"},
              {Urgs3tParameters::T3, "s", "T_3", "Turbine exhaust temperature time constant"},
              {Urgs3tParameters::Lmax, "p.u.", "L^{\\max}", "Ambient temperature load limit"},
              {Urgs3tParameters::Kt, "p.u.", "K_T", "Temperature limiter gain"},
              {Urgs3tParameters::Vmax, "p.u.", "V^{\\max}", "Maximum valve position"},
              {Urgs3tParameters::Vmin, "p.u.", "V^{\\min}", "Minimum valve position"},
              {Urgs3tParameters::Dturb, "p.u.", "D_\\mathrm{turb}", "Turbine damping coefficient"},
              {Urgs3tParameters::Fidle, "p.u.", "F_\\mathrm{idle}", "Fuel flow at zero power output"},
              {Urgs3tParameters::Rmax, "p.u./s", "R^{\\max}", "Maximum valve opening rate"},
              {Urgs3tParameters::Linc, "p.u.", "L_\\mathrm{inc}", "Valve position change allowed at the fast rate"},
              {Urgs3tParameters::Tltr, "s", "T_\\mathrm{ltr}", "Valve position averaging time constant"},
              {Urgs3tParameters::Ltrat, "p.u./s", "L_\\mathrm{trat}", "Maximum long-term valve opening rate"},
              {Urgs3tParameters::A, "-", "A", "Turbine lead scale factor"},
              {Urgs3tParameters::B, "-", "B", "Turbine lag scale factor"},
              {Urgs3tParameters::db1pu, "p.u.", "D_1", "Power-error deadband half-width"},
              {Urgs3tParameters::Err, "p.u.", "\\epsilon", "Deadband hysteresis"},
              {Urgs3tParameters::db2pu, "p.u.", "D_2", "Valve backlash width"},
              {Urgs3tParameters::Gv1, "p.u.", "G_V^{(1)}", "Valve opening of gain curve point 1"},
              {Urgs3tParameters::Pgv1, "p.u.", "P_\\mathrm{GV}^{(1)}", "Power of gain curve point 1"},
              {Urgs3tParameters::Gv2, "p.u.", "G_V^{(2)}", "Valve opening of gain curve point 2"},
              {Urgs3tParameters::Pgv2, "p.u.", "P_\\mathrm{GV}^{(2)}", "Power of gain curve point 2"},
              {Urgs3tParameters::Gv3, "p.u.", "G_V^{(3)}", "Valve opening of gain curve point 3"},
              {Urgs3tParameters::Pgv3, "p.u.", "P_\\mathrm{GV}^{(3)}", "Power of gain curve point 3"},
              {Urgs3tParameters::Gv4, "p.u.", "G_V^{(4)}", "Valve opening of gain curve point 4"},
              {Urgs3tParameters::Pgv4, "p.u.", "P_\\mathrm{GV}^{(4)}", "Power of gain curve point 4"},
              {Urgs3tParameters::Gv5, "p.u.", "G_V^{(5)}", "Valve opening of gain curve point 5"},
              {Urgs3tParameters::Pgv5, "p.u.", "P_\\mathrm{GV}^{(5)}", "Power of gain curve point 5"},
              {Urgs3tParameters::Ka, "p.u.", "K_a", "Governor gain"},
              {Urgs3tParameters::T4, "s", "T_4", "Governor lead time constant"},
              {Urgs3tParameters::T5, "s", "T_5", "Governor lag time constant"},
          }},
          .buses          = {},
          .inputs         = {{
              {Urgs3tSignalInputs::speed, "Machine speed deviation"},
              {Urgs3tSignalInputs::pref, "Active-power reference, system base"},
              {Urgs3tSignalInputs::paux, "Auxiliary power input, system base"},
          }},
          .outputs        = {{
              {Urgs3tSignalOutputs::pmech, "Mechanical power output"},
          }},
          .monitors       = {{
              {Urgs3tMonitorableVariables::pmech, "p.u.", "Mechanical power output, system base"},
              {Urgs3tMonitorableVariables::valve, "p.u.", "Valve position, component base"},
              {Urgs3tMonitorableVariables::temperature, "p.u.", "Exhaust temperature, component base"},
          }},
          .initial_values = {{
              {Urgs3tInitialValues::pmech, "p.u.", "Mechanical power output"},
              {Urgs3tInitialValues::speed, "p.u.", "Machine speed deviation"},
              {Urgs3tInitialValues::paux, "p.u.", "Auxiliary power input"},
              {Urgs3tInitialValues::pref, "p.u.", "Active-power reference"},
          }},
      };

      static_assert(URGS3T_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
