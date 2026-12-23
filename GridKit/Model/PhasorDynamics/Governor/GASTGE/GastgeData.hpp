/**
 * @file GastgeData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the GASTGE governor model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the GASTGE governor model.
      enum class GastgeParameters : size_t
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
        db1pu, ///< \f$D_1\f$ Speed deadband half-width
        Err,   ///< \f$\epsilon\f$ Deadband hysteresis
        db2pu, ///< \f$D_2\f$ Valve backlash width
        Gv1,   ///< \f$G_V^{(1)}\f$ Fuel flow above idle of gain curve point 1
        Pgv1,  ///< \f$P_\mathrm{GV}^{(1)}\f$ Power of gain curve point 1
        Gv2,   ///< \f$G_V^{(2)}\f$ Fuel flow above idle of gain curve point 2
        Pgv2,  ///< \f$P_\mathrm{GV}^{(2)}\f$ Power of gain curve point 2
        Gv3,   ///< \f$G_V^{(3)}\f$ Fuel flow above idle of gain curve point 3
        Pgv3,  ///< \f$P_\mathrm{GV}^{(3)}\f$ Power of gain curve point 3
        Gv4,   ///< \f$G_V^{(4)}\f$ Fuel flow above idle of gain curve point 4
        Pgv4,  ///< \f$P_\mathrm{GV}^{(4)}\f$ Power of gain curve point 4
        Gv5,   ///< \f$G_V^{(5)}\f$ Fuel flow above idle of gain curve point 5
        Pgv5,  ///< \f$P_\mathrm{GV}^{(5)}\f$ Power of gain curve point 5
        Gv6,   ///< \f$G_V^{(6)}\f$ Fuel flow above idle of gain curve point 6
        Pgv6,  ///< \f$P_\mathrm{GV}^{(6)}\f$ Power of gain curve point 6
        Ka,    ///< \f$K_a\f$ Governor gain
        T4,    ///< \f$T_4\f$ Governor lead time constant
        T5,    ///< \f$T_5\f$ Governor lag time constant
      };

      /// Buses for the GASTGE governor model.
      enum class GastgeBuses : size_t
      {
      };

      /// Signal inputs for the GASTGE governor model.
      enum class GastgeSignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        pref,  ///< Optional active-power reference signal ID
        paux,  ///< Optional auxiliary power input signal ID
      };

      /// Signal outputs for the GASTGE governor model.
      enum class GastgeSignalOutputs : size_t
      {
        pmech, ///< Required mechanical power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class GastgeMonitorableVariables : size_t
      {
        pmech,       ///< Mechanical power output (system base)
        valve,       ///< Valve position (component base)
        temperature, ///< Exhaust temperature (component base)
      };

      /// Initial values for the GASTGE governor model.
      enum class GastgeInitialValues : size_t
      {
        pmech, ///< Mechanical power output
        speed, ///< Machine speed deviation
        paux,  ///< Auxiliary power input
        pref,  ///< Active-power reference
      };

      /**
       * @brief Model data for GASTGE: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Gastge
       */
      template <typename real_type, typename index_type>
      using GastgeData =
          ComponentData<real_type,
                        index_type,
                        GastgeParameters,
                        GastgeBuses,
                        GastgeSignalInputs,
                        GastgeSignalOutputs,
                        GastgeMonitorableVariables,
                        GastgeInitialValues>;

      /// Type of the manifest of the GASTGE data
      using GastgeManifest = ComponentManifest<GastgeParameters,
                                               GastgeBuses,
                                               GastgeSignalInputs,
                                               GastgeSignalOutputs,
                                               GastgeMonitorableVariables,
                                               GastgeInitialValues>;

      /// Units, symbols and descriptions of the GASTGE data
      inline constexpr GastgeManifest GASTGE_MANIFEST{
          .class_name     = "Gastge",
          .description    = "Gas turbine-governor model with a temperature load limit and a two-level valve rate limit",
          .parameters     = {{
              {GastgeParameters::MWCap, "MW", "P^\\mathrm{cap}", "Turbine-rating power base"},
              {GastgeParameters::R, "p.u.", "R", "Permanent droop"},
              {GastgeParameters::T1, "s", "T_1", "Governor mechanism time constant"},
              {GastgeParameters::T2, "s", "T_2", "Turbine power time constant"},
              {GastgeParameters::T3, "s", "T_3", "Turbine exhaust temperature time constant"},
              {GastgeParameters::Lmax, "p.u.", "L^{\\max}", "Ambient temperature load limit"},
              {GastgeParameters::Kt, "p.u.", "K_T", "Temperature limiter gain"},
              {GastgeParameters::Vmax, "p.u.", "V^{\\max}", "Maximum valve position"},
              {GastgeParameters::Vmin, "p.u.", "V^{\\min}", "Minimum valve position"},
              {GastgeParameters::Dturb, "p.u.", "D_\\mathrm{turb}", "Turbine damping coefficient"},
              {GastgeParameters::Fidle, "p.u.", "F_\\mathrm{idle}", "Fuel flow at zero power output"},
              {GastgeParameters::Rmax, "p.u./s", "R^{\\max}", "Maximum valve opening rate"},
              {GastgeParameters::Linc, "p.u.", "L_\\mathrm{inc}", "Valve position change allowed at the fast rate"},
              {GastgeParameters::Tltr, "s", "T_\\mathrm{ltr}", "Valve position averaging time constant"},
              {GastgeParameters::Ltrat, "p.u./s", "L_\\mathrm{trat}", "Maximum long-term valve opening rate"},
              {GastgeParameters::A, "-", "A", "Turbine lead scale factor"},
              {GastgeParameters::B, "-", "B", "Turbine lag scale factor"},
              {GastgeParameters::db1pu, "p.u.", "D_1", "Speed deadband half-width"},
              {GastgeParameters::Err, "p.u.", "\\epsilon", "Deadband hysteresis"},
              {GastgeParameters::db2pu, "p.u.", "D_2", "Valve backlash width"},
              {GastgeParameters::Gv1, "p.u.", "G_V^{(1)}", "Fuel flow above idle of gain curve point 1"},
              {GastgeParameters::Pgv1, "p.u.", "P_\\mathrm{GV}^{(1)}", "Power of gain curve point 1"},
              {GastgeParameters::Gv2, "p.u.", "G_V^{(2)}", "Fuel flow above idle of gain curve point 2"},
              {GastgeParameters::Pgv2, "p.u.", "P_\\mathrm{GV}^{(2)}", "Power of gain curve point 2"},
              {GastgeParameters::Gv3, "p.u.", "G_V^{(3)}", "Fuel flow above idle of gain curve point 3"},
              {GastgeParameters::Pgv3, "p.u.", "P_\\mathrm{GV}^{(3)}", "Power of gain curve point 3"},
              {GastgeParameters::Gv4, "p.u.", "G_V^{(4)}", "Fuel flow above idle of gain curve point 4"},
              {GastgeParameters::Pgv4, "p.u.", "P_\\mathrm{GV}^{(4)}", "Power of gain curve point 4"},
              {GastgeParameters::Gv5, "p.u.", "G_V^{(5)}", "Fuel flow above idle of gain curve point 5"},
              {GastgeParameters::Pgv5, "p.u.", "P_\\mathrm{GV}^{(5)}", "Power of gain curve point 5"},
              {GastgeParameters::Gv6, "p.u.", "G_V^{(6)}", "Fuel flow above idle of gain curve point 6"},
              {GastgeParameters::Pgv6, "p.u.", "P_\\mathrm{GV}^{(6)}", "Power of gain curve point 6"},
              {GastgeParameters::Ka, "p.u.", "K_a", "Governor gain"},
              {GastgeParameters::T4, "s", "T_4", "Governor lead time constant"},
              {GastgeParameters::T5, "s", "T_5", "Governor lag time constant"},
          }},
          .buses          = {},
          .inputs         = {{
              {GastgeSignalInputs::speed, "Machine speed deviation"},
              {GastgeSignalInputs::pref, "Active-power reference, system base"},
              {GastgeSignalInputs::paux, "Auxiliary power input, system base"},
          }},
          .outputs        = {{
              {GastgeSignalOutputs::pmech, "Mechanical power output"},
          }},
          .monitors       = {{
              {GastgeMonitorableVariables::pmech, "p.u.", "Mechanical power output, system base"},
              {GastgeMonitorableVariables::valve, "p.u.", "Valve position, component base"},
              {GastgeMonitorableVariables::temperature, "p.u.", "Exhaust temperature, component base"},
          }},
          .initial_values = {{
              {GastgeInitialValues::pmech, "p.u.", "Mechanical power output"},
              {GastgeInitialValues::speed, "p.u.", "Machine speed deviation"},
              {GastgeInitialValues::paux, "p.u.", "Auxiliary power input"},
              {GastgeInitialValues::pref, "p.u.", "Active-power reference"},
          }},
      };

      static_assert(GASTGE_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
