/**
 * @file GpwsccData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the GPWSCC governor model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the GPWSCC governor model.
      enum class GpwsccParameters : size_t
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
        Kp,       ///< \f$K_P\f$ Proportional gain
        Kd,       ///< \f$K_D\f$ Derivative gain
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

      /// Buses for the GPWSCC governor model.
      enum class GpwsccBuses : size_t
      {
      };

      /// Signal inputs for the GPWSCC governor model.
      enum class GpwsccSignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        pelec, ///< Optional machine electrical power signal ID
        pref,  ///< Optional active-power reference signal ID
        paux,  ///< Optional auxiliary power input signal ID
      };

      /// Signal outputs for the GPWSCC governor model.
      enum class GpwsccSignalOutputs : size_t
      {
        pmech, ///< Required mechanical power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class GpwsccMonitorableVariables : size_t
      {
        pmech,          ///< Mechanical power output (system base)
        governoroutput, ///< Governor output (component base)
        gate,           ///< Gate position (component base)
      };

      /// Initial values for the GPWSCC governor model.
      enum class GpwsccInitialValues : size_t
      {
        pmech, ///< Mechanical power output
        speed, ///< Machine speed deviation
        pelec, ///< Machine electrical power
        paux,  ///< Auxiliary power input
        pref,  ///< Active-power reference
        gate,  ///< Gate position
      };

      /**
       * @brief Model data for GPWSCC: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Gpwscc
       */
      template <typename real_type, typename index_type>
      using GpwsccData =
          ComponentData<real_type,
                        index_type,
                        GpwsccParameters,
                        GpwsccBuses,
                        GpwsccSignalInputs,
                        GpwsccSignalOutputs,
                        GpwsccMonitorableVariables,
                        GpwsccInitialValues>;

      /// Type of the manifest of the GPWSCC data
      using GpwsccManifest = ComponentManifest<GpwsccParameters,
                                               GpwsccBuses,
                                               GpwsccSignalInputs,
                                               GpwsccSignalOutputs,
                                               GpwsccMonitorableVariables,
                                               GpwsccInitialValues>;

      /// Units, symbols and descriptions of the GPWSCC data
      inline constexpr GpwsccManifest GPWSCC_MANIFEST{
          .class_name     = "Gpwscc",
          .description    = "WECC PID hydro turbine-governor model with a linear penstock",
          .parameters     = {{
              {GpwsccParameters::MWCap, "MW", "P^\\mathrm{cap}", "Turbine-rating power base"},
              {GpwsccParameters::Pmax, "p.u.", "P^{\\max}", "Maximum gate opening"},
              {GpwsccParameters::Pmin, "p.u.", "P^{\\min}", "Minimum gate opening"},
              {GpwsccParameters::R, "p.u.", "R", "Permanent droop"},
              {GpwsccParameters::Td, "s", "T_D", "Input filter time constant"},
              {GpwsccParameters::Tf, "s", "T_F", "Derivative filter time constant"},
              {GpwsccParameters::Tp, "s", "T_P", "Gate servo time constant"},
              {GpwsccParameters::Velopen, "p.u./s", "V_\\mathrm{open}", "Maximum gate opening velocity"},
              {GpwsccParameters::Velclose, "p.u./s", "V_\\mathrm{close}", "Maximum gate closing velocity, negative"},
              {GpwsccParameters::Kp, "p.u.", "K_P", "Proportional gain"},
              {GpwsccParameters::Kd, "s", "K_D", "Derivative gain"},
              {GpwsccParameters::Ki, "p.u./s", "K_I", "Integral gain"},
              {GpwsccParameters::Kg, "p.u./s", "K_G", "Gate servo gain"},
              {GpwsccParameters::Tturb, "s", "T_\\mathrm{turb}", "Turbine time constant"},
              {GpwsccParameters::Aturb, "-", "A_\\mathrm{turb}", "Turbine lead factor"},
              {GpwsccParameters::Bturb, "-", "B_\\mathrm{turb}", "Turbine lag factor"},
              {GpwsccParameters::Tt, "s", "T_T", "Power feedback time constant"},
              {GpwsccParameters::db1, "Hz", "D_1", "Speed deadband half-width"},
              {GpwsccParameters::Eps, "Hz", "\\epsilon", "Deadband hysteresis"},
              {GpwsccParameters::db2, "MW", "D_2", "Gate backlash width"},
              {GpwsccParameters::Gv1, "p.u.", "G_V^{(1)}", "Gate position of gain curve point 1"},
              {GpwsccParameters::Pgv1, "p.u.", "P_\\mathrm{GV}^{(1)}", "Power of gain curve point 1"},
              {GpwsccParameters::Gv2, "p.u.", "G_V^{(2)}", "Gate position of gain curve point 2"},
              {GpwsccParameters::Pgv2, "p.u.", "P_\\mathrm{GV}^{(2)}", "Power of gain curve point 2"},
              {GpwsccParameters::Gv3, "p.u.", "G_V^{(3)}", "Gate position of gain curve point 3"},
              {GpwsccParameters::Pgv3, "p.u.", "P_\\mathrm{GV}^{(3)}", "Power of gain curve point 3"},
              {GpwsccParameters::Gv4, "p.u.", "G_V^{(4)}", "Gate position of gain curve point 4"},
              {GpwsccParameters::Pgv4, "p.u.", "P_\\mathrm{GV}^{(4)}", "Power of gain curve point 4"},
              {GpwsccParameters::Gv5, "p.u.", "G_V^{(5)}", "Gate position of gain curve point 5"},
              {GpwsccParameters::Pgv5, "p.u.", "P_\\mathrm{GV}^{(5)}", "Power of gain curve point 5"},
              {GpwsccParameters::Gv6, "p.u.", "G_V^{(6)}", "Gate position of gain curve point 6"},
              {GpwsccParameters::Pgv6, "p.u.", "P_\\mathrm{GV}^{(6)}", "Power of gain curve point 6"},
          }},
          .buses          = {},
          .inputs         = {{
              {GpwsccSignalInputs::speed, "Machine speed deviation"},
              {GpwsccSignalInputs::pelec, "Machine electrical power, system base"},
              {GpwsccSignalInputs::pref, "Active-power reference, system base"},
              {GpwsccSignalInputs::paux, "Auxiliary power input, system base"},
          }},
          .outputs        = {{
              {GpwsccSignalOutputs::pmech, "Mechanical power output"},
          }},
          .monitors       = {{
              {GpwsccMonitorableVariables::pmech, "p.u.", "Mechanical power output, system base"},
              {GpwsccMonitorableVariables::governoroutput, "p.u.", "Governor output, component base"},
              {GpwsccMonitorableVariables::gate, "p.u.", "Gate position, component base"},
          }},
          .initial_values = {{
              {GpwsccInitialValues::pmech, "p.u.", "Mechanical power output"},
              {GpwsccInitialValues::speed, "p.u.", "Machine speed deviation"},
              {GpwsccInitialValues::pelec, "p.u.", "Machine electrical power"},
              {GpwsccInitialValues::paux, "p.u.", "Auxiliary power input"},
              {GpwsccInitialValues::pref, "p.u.", "Active-power reference"},
              {GpwsccInitialValues::gate, "p.u.", "Gate position"},
          }},
      };

      static_assert(GPWSCC_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
