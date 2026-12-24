/**
 * @file G2wsccData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the G2WSCC governor model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the G2WSCC governor model.
      enum class G2wsccParameters : size_t
      {
        MWCap,    ///< \f$P^\mathrm{cap}\f$ Turbine-rating power base
        Pmax,     ///< \f$P^{\max}\f$ Maximum gate opening
        Pmin,     ///< \f$P^{\min}\f$ Minimum gate opening
        R,        ///< \f$R\f$ Permanent droop
        Td,       ///< \f$T_D\f$ Input filter time constant
        Tf,       ///< \f$T_F\f$ Derivative filter time constant
        Tp,       ///< \f$T_P\f$ Gate servo time constant
        Velopen,  ///< \f$V_\mathrm{open}\f$ Maximum gate opening velocity
        Velclose, ///< \f$V_\mathrm{close}\f$ Maximum gate closing velocity, negative
        K1,       ///< \f$K_1\f$ First derivative gain
        K2,       ///< \f$K_2\f$ Double derivative gain
        Ki,       ///< \f$K_I\f$ Integral gain
        Kg,       ///< \f$K_G\f$ Gate servo gain
        Tturb,    ///< \f$T_\mathrm{turb}\f$ Turbine time constant
        Aturb,    ///< \f$A_\mathrm{turb}\f$ Turbine lead factor
        Bturb,    ///< \f$B_\mathrm{turb}\f$ Turbine lag factor
        Tt,       ///< \f$T_T\f$ Power feedback time constant
        db1,      ///< \f$D_1\f$ Speed deadband half-width
        Eps,      ///< \f$\epsilon\f$ Deadband hysteresis
        db2,      ///< \f$D_2\f$ Gate backlash width
        Gv1,      ///< \f$G_V^{(1)}\f$ Gate position of gain curve point 1
        Pgv1,     ///< \f$P_\mathrm{GV}^{(1)}\f$ Power of gain curve point 1
        Gv2,      ///< \f$G_V^{(2)}\f$ Gate position of gain curve point 2
        Pgv2,     ///< \f$P_\mathrm{GV}^{(2)}\f$ Power of gain curve point 2
        Gv3,      ///< \f$G_V^{(3)}\f$ Gate position of gain curve point 3
        Pgv3,     ///< \f$P_\mathrm{GV}^{(3)}\f$ Power of gain curve point 3
        Gv4,      ///< \f$G_V^{(4)}\f$ Gate position of gain curve point 4
        Pgv4,     ///< \f$P_\mathrm{GV}^{(4)}\f$ Power of gain curve point 4
        Gv5,      ///< \f$G_V^{(5)}\f$ Gate position of gain curve point 5
        Pgv5,     ///< \f$P_\mathrm{GV}^{(5)}\f$ Power of gain curve point 5
        Gv6,      ///< \f$G_V^{(6)}\f$ Gate position of gain curve point 6
        Pgv6,     ///< \f$P_\mathrm{GV}^{(6)}\f$ Power of gain curve point 6
      };

      /// Buses for the G2WSCC governor model.
      enum class G2wsccBuses : size_t
      {
      };

      /// Signal inputs for the G2WSCC governor model.
      enum class G2wsccSignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        pelec, ///< Optional machine electrical power signal ID
        pref,  ///< Optional active-power reference signal ID
        paux,  ///< Optional auxiliary power input signal ID
      };

      /// Signal outputs for the G2WSCC governor model.
      enum class G2wsccSignalOutputs : size_t
      {
        pmech, ///< Required mechanical power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class G2wsccMonitorableVariables : size_t
      {
        pmech,          ///< Mechanical power output (system base)
        governoroutput, ///< Governor output (component base)
        gate,           ///< Gate position (component base)
      };

      /// Initial values for the G2WSCC governor model.
      enum class G2wsccInitialValues : size_t
      {
        pmech, ///< Mechanical power output
        speed, ///< Machine speed deviation
        pelec, ///< Machine electrical power
        paux,  ///< Auxiliary power input
        pref,  ///< Active-power reference
        gate,  ///< Gate position
      };

      /**
       * @brief Model data for G2WSCC: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see G2wscc
       */
      template <typename real_type, typename index_type>
      using G2wsccData =
          ComponentData<real_type,
                        index_type,
                        G2wsccParameters,
                        G2wsccBuses,
                        G2wsccSignalInputs,
                        G2wsccSignalOutputs,
                        G2wsccMonitorableVariables,
                        G2wsccInitialValues>;

      /// Type of the manifest of the G2WSCC data
      using G2wsccManifest = ComponentManifest<G2wsccParameters,
                                               G2wsccBuses,
                                               G2wsccSignalInputs,
                                               G2wsccSignalOutputs,
                                               G2wsccMonitorableVariables,
                                               G2wsccInitialValues>;

      /// Units, symbols and descriptions of the G2WSCC data
      inline constexpr G2wsccManifest G2WSCC_MANIFEST{
          .class_name     = "G2wscc",
          .description    = "WECC G2 double-derivative hydro turbine-governor model with a linear penstock",
          .parameters     = {{
              {G2wsccParameters::MWCap, "MW", "P^\\mathrm{cap}", "Turbine-rating power base"},
              {G2wsccParameters::Pmax, "p.u.", "P^{\\max}", "Maximum gate opening"},
              {G2wsccParameters::Pmin, "p.u.", "P^{\\min}", "Minimum gate opening"},
              {G2wsccParameters::R, "p.u.", "R", "Permanent droop"},
              {G2wsccParameters::Td, "s", "T_D", "Input filter time constant"},
              {G2wsccParameters::Tf, "s", "T_F", "Derivative filter time constant"},
              {G2wsccParameters::Tp, "s", "T_P", "Gate servo time constant"},
              {G2wsccParameters::Velopen, "p.u./s", "V_\\mathrm{open}", "Maximum gate opening velocity"},
              {G2wsccParameters::Velclose, "p.u./s", "V_\\mathrm{close}", "Maximum gate closing velocity, negative"},
              {G2wsccParameters::K1, "s", "K_1", "First derivative gain"},
              {G2wsccParameters::K2, "s^2", "K_2", "Double derivative gain"},
              {G2wsccParameters::Ki, "p.u./s", "K_I", "Integral gain"},
              {G2wsccParameters::Kg, "p.u./s", "K_G", "Gate servo gain"},
              {G2wsccParameters::Tturb, "s", "T_\\mathrm{turb}", "Turbine time constant"},
              {G2wsccParameters::Aturb, "-", "A_\\mathrm{turb}", "Turbine lead factor"},
              {G2wsccParameters::Bturb, "-", "B_\\mathrm{turb}", "Turbine lag factor"},
              {G2wsccParameters::Tt, "s", "T_T", "Power feedback time constant"},
              {G2wsccParameters::db1, "Hz", "D_1", "Speed deadband half-width"},
              {G2wsccParameters::Eps, "Hz", "\\epsilon", "Deadband hysteresis"},
              {G2wsccParameters::db2, "MW", "D_2", "Gate backlash width"},
              {G2wsccParameters::Gv1, "p.u.", "G_V^{(1)}", "Gate position of gain curve point 1"},
              {G2wsccParameters::Pgv1, "p.u.", "P_\\mathrm{GV}^{(1)}", "Power of gain curve point 1"},
              {G2wsccParameters::Gv2, "p.u.", "G_V^{(2)}", "Gate position of gain curve point 2"},
              {G2wsccParameters::Pgv2, "p.u.", "P_\\mathrm{GV}^{(2)}", "Power of gain curve point 2"},
              {G2wsccParameters::Gv3, "p.u.", "G_V^{(3)}", "Gate position of gain curve point 3"},
              {G2wsccParameters::Pgv3, "p.u.", "P_\\mathrm{GV}^{(3)}", "Power of gain curve point 3"},
              {G2wsccParameters::Gv4, "p.u.", "G_V^{(4)}", "Gate position of gain curve point 4"},
              {G2wsccParameters::Pgv4, "p.u.", "P_\\mathrm{GV}^{(4)}", "Power of gain curve point 4"},
              {G2wsccParameters::Gv5, "p.u.", "G_V^{(5)}", "Gate position of gain curve point 5"},
              {G2wsccParameters::Pgv5, "p.u.", "P_\\mathrm{GV}^{(5)}", "Power of gain curve point 5"},
              {G2wsccParameters::Gv6, "p.u.", "G_V^{(6)}", "Gate position of gain curve point 6"},
              {G2wsccParameters::Pgv6, "p.u.", "P_\\mathrm{GV}^{(6)}", "Power of gain curve point 6"},
          }},
          .buses          = {},
          .inputs         = {{
              {G2wsccSignalInputs::speed, "Machine speed deviation"},
              {G2wsccSignalInputs::pelec, "Machine electrical power, system base"},
              {G2wsccSignalInputs::pref, "Active-power reference, system base"},
              {G2wsccSignalInputs::paux, "Auxiliary power input, system base"},
          }},
          .outputs        = {{
              {G2wsccSignalOutputs::pmech, "Mechanical power output"},
          }},
          .monitors       = {{
              {G2wsccMonitorableVariables::pmech, "p.u.", "Mechanical power output, system base"},
              {G2wsccMonitorableVariables::governoroutput, "p.u.", "Governor output, component base"},
              {G2wsccMonitorableVariables::gate, "p.u.", "Gate position, component base"},
          }},
          .initial_values = {{
              {G2wsccInitialValues::pmech, "p.u.", "Mechanical power output"},
              {G2wsccInitialValues::speed, "p.u.", "Machine speed deviation"},
              {G2wsccInitialValues::pelec, "p.u.", "Machine electrical power"},
              {G2wsccInitialValues::paux, "p.u.", "Auxiliary power input"},
              {G2wsccInitialValues::pref, "p.u.", "Active-power reference"},
              {G2wsccInitialValues::gate, "p.u.", "Gate position"},
          }},
      };

      static_assert(G2WSCC_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
