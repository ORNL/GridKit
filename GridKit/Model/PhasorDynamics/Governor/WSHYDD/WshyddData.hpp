/**
 * @file WshyddData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the WSHYDD governor model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the WSHYDD governor model.
      enum class WshyddParameters : size_t
      {
        Trate,    ///< \f$T^\mathrm{rate}\f$ Turbine-rating power base
        db1pu,    ///< \f$D_1\f$ Speed deadband half-width
        Err,      ///< \f$\epsilon\f$ Deadband hysteresis
        Td,       ///< \f$T_D\f$ Input filter time constant
        K1,       ///< \f$K_1\f$ First derivative gain
        Tf,       ///< \f$T_F\f$ Derivative filter time constant
        K2,       ///< \f$K_2\f$ Double derivative gain
        Ki,       ///< \f$K_I\f$ Integral gain
        R,        ///< \f$R\f$ Permanent droop
        Tt,       ///< \f$T_T\f$ Power feedback time constant
        Kg,       ///< \f$K_G\f$ Gate servo gain
        Tp,       ///< \f$T_P\f$ Gate servo time constant
        Velopen,  ///< \f$V_\mathrm{open}\f$ Maximum gate opening velocity
        Velclose, ///< \f$V_\mathrm{close}\f$ Maximum gate closing velocity, negative
        Pmax,     ///< \f$P^{\max}\f$ Maximum gate opening
        Pmin,     ///< \f$P^{\min}\f$ Minimum gate opening
        db2pu,    ///< \f$D_2\f$ Gate backlash width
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
        Aturb,    ///< \f$A_\mathrm{turb}\f$ Turbine lead factor
        Bturb,    ///< \f$B_\mathrm{turb}\f$ Turbine lag factor
        Tturb,    ///< \f$T_\mathrm{turb}\f$ Turbine time constant
      };

      /// Buses for the WSHYDD governor model.
      enum class WshyddBuses : size_t
      {
      };

      /// Signal inputs for the WSHYDD governor model.
      enum class WshyddSignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        pelec, ///< Optional machine electrical power signal ID
        pref,  ///< Optional active-power reference signal ID
        paux,  ///< Optional auxiliary power input signal ID
      };

      /// Signal outputs for the WSHYDD governor model.
      enum class WshyddSignalOutputs : size_t
      {
        pmech, ///< Required mechanical power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class WshyddMonitorableVariables : size_t
      {
        pmech,          ///< Mechanical power output (system base)
        governoroutput, ///< Governor output (component base)
        gate,           ///< Gate position (component base)
      };

      /// Initial values for the WSHYDD governor model.
      enum class WshyddInitialValues : size_t
      {
        pmech, ///< Mechanical power output
        speed, ///< Machine speed deviation
        pelec, ///< Machine electrical power
        paux,  ///< Auxiliary power input
        pref,  ///< Active-power reference
        gate,  ///< Gate position
      };

      /**
       * @brief Model data for WSHYDD: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Wshydd
       */
      template <typename real_type, typename index_type>
      using WshyddData =
          ComponentData<real_type,
                        index_type,
                        WshyddParameters,
                        WshyddBuses,
                        WshyddSignalInputs,
                        WshyddSignalOutputs,
                        WshyddMonitorableVariables,
                        WshyddInitialValues>;

      /// Type of the manifest of the WSHYDD data
      using WshyddManifest = ComponentManifest<WshyddParameters,
                                               WshyddBuses,
                                               WshyddSignalInputs,
                                               WshyddSignalOutputs,
                                               WshyddMonitorableVariables,
                                               WshyddInitialValues>;

      /// Units, symbols and descriptions of the WSHYDD data
      inline constexpr WshyddManifest WSHYDD_MANIFEST{
          .class_name     = "Wshydd",
          .description    = "WECC double-derivative hydro turbine-governor model with a linear penstock",
          .parameters     = {{
              {WshyddParameters::Trate, "MW", "T^\\mathrm{rate}", "Turbine-rating power base"},
              {WshyddParameters::db1pu, "p.u.", "D_1", "Speed deadband half-width"},
              {WshyddParameters::Err, "p.u.", "\\epsilon", "Deadband hysteresis"},
              {WshyddParameters::Td, "s", "T_D", "Input filter time constant"},
              {WshyddParameters::K1, "s", "K_1", "First derivative gain"},
              {WshyddParameters::Tf, "s", "T_F", "Derivative filter time constant"},
              {WshyddParameters::K2, "s^2", "K_2", "Double derivative gain"},
              {WshyddParameters::Ki, "p.u./s", "K_I", "Integral gain"},
              {WshyddParameters::R, "p.u.", "R", "Permanent droop"},
              {WshyddParameters::Tt, "s", "T_T", "Power feedback time constant"},
              {WshyddParameters::Kg, "p.u./s", "K_G", "Gate servo gain"},
              {WshyddParameters::Tp, "s", "T_P", "Gate servo time constant"},
              {WshyddParameters::Velopen, "p.u./s", "V_\\mathrm{open}", "Maximum gate opening velocity"},
              {WshyddParameters::Velclose, "p.u./s", "V_\\mathrm{close}", "Maximum gate closing velocity, negative"},
              {WshyddParameters::Pmax, "p.u.", "P^{\\max}", "Maximum gate opening"},
              {WshyddParameters::Pmin, "p.u.", "P^{\\min}", "Minimum gate opening"},
              {WshyddParameters::db2pu, "p.u.", "D_2", "Gate backlash width"},
              {WshyddParameters::Gv1, "p.u.", "G_V^{(1)}", "Gate position of gain curve point 1"},
              {WshyddParameters::Pgv1, "p.u.", "P_\\mathrm{GV}^{(1)}", "Power of gain curve point 1"},
              {WshyddParameters::Gv2, "p.u.", "G_V^{(2)}", "Gate position of gain curve point 2"},
              {WshyddParameters::Pgv2, "p.u.", "P_\\mathrm{GV}^{(2)}", "Power of gain curve point 2"},
              {WshyddParameters::Gv3, "p.u.", "G_V^{(3)}", "Gate position of gain curve point 3"},
              {WshyddParameters::Pgv3, "p.u.", "P_\\mathrm{GV}^{(3)}", "Power of gain curve point 3"},
              {WshyddParameters::Gv4, "p.u.", "G_V^{(4)}", "Gate position of gain curve point 4"},
              {WshyddParameters::Pgv4, "p.u.", "P_\\mathrm{GV}^{(4)}", "Power of gain curve point 4"},
              {WshyddParameters::Gv5, "p.u.", "G_V^{(5)}", "Gate position of gain curve point 5"},
              {WshyddParameters::Pgv5, "p.u.", "P_\\mathrm{GV}^{(5)}", "Power of gain curve point 5"},
              {WshyddParameters::Aturb, "-", "A_\\mathrm{turb}", "Turbine lead factor"},
              {WshyddParameters::Bturb, "-", "B_\\mathrm{turb}", "Turbine lag factor"},
              {WshyddParameters::Tturb, "s", "T_\\mathrm{turb}", "Turbine time constant"},
          }},
          .buses          = {},
          .inputs         = {{
              {WshyddSignalInputs::speed, "Machine speed deviation"},
              {WshyddSignalInputs::pelec, "Machine electrical power, system base"},
              {WshyddSignalInputs::pref, "Active-power reference, system base"},
              {WshyddSignalInputs::paux, "Auxiliary power input, system base"},
          }},
          .outputs        = {{
              {WshyddSignalOutputs::pmech, "Mechanical power output"},
          }},
          .monitors       = {{
              {WshyddMonitorableVariables::pmech, "p.u.", "Mechanical power output, system base"},
              {WshyddMonitorableVariables::governoroutput, "p.u.", "Governor output, component base"},
              {WshyddMonitorableVariables::gate, "p.u.", "Gate position, component base"},
          }},
          .initial_values = {{
              {WshyddInitialValues::pmech, "p.u.", "Mechanical power output"},
              {WshyddInitialValues::speed, "p.u.", "Machine speed deviation"},
              {WshyddInitialValues::pelec, "p.u.", "Machine electrical power"},
              {WshyddInitialValues::paux, "p.u.", "Auxiliary power input"},
              {WshyddInitialValues::pref, "p.u.", "Active-power reference"},
              {WshyddInitialValues::gate, "p.u.", "Gate position"},
          }},
      };

      static_assert(WSHYDD_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
