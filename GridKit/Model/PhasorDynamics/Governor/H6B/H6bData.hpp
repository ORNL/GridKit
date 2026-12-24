/**
 * @file H6bData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the H6B governor model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the H6B governor model.
      enum class H6bParameters : size_t
      {
        Trate,  ///< \f$T^\mathrm{rate}\f$ Turbine-rating power base
        Fd,     ///< \f$F_D\f$ Control mode selector
        Tsp,    ///< \f$T_\mathrm{sp}\f$ Speed transducer time constant
        Tpe,    ///< \f$T_\mathrm{pe}\f$ Electrical power transducer time constant
        Re,     ///< \f$R_e\f$ Permanent droop on electrical power
        Rg,     ///< \f$R_g\f$ Permanent droop on gate command
        Kp,     ///< \f$K_P\f$ Proportional gain
        Ki,     ///< \f$K_I\f$ Integral gain
        Kd,     ///< \f$K_D\f$ Derivative gain
        Td,     ///< \f$T_D\f$ Derivative filter time constant
        Ttp,    ///< \f$T_\mathrm{tp}\f$ Transient boost duration
        Kfp,    ///< \f$K_\mathrm{fp}\f$ Power pre-positioning gain
        Tff,    ///< \f$T_\mathrm{ff}\f$ Pre-positioning time constant
        Vtp,    ///< \f$V_\mathrm{tp}\f$ Maximum pre-positioning velocity
        Gmax,   ///< \f$G^{\max}\f$ Maximum gate opening
        Gmin,   ///< \f$G^{\min}\f$ Minimum gate opening
        Kg,     ///< \f$K_G\f$ Gate servo gain
        Tg,     ///< \f$T_G\f$ Gate servo time constant
        Velm,   ///< \f$V_\mathrm{elm}\f$ Maximum gate velocity
        Gatebl, ///< \f$D_\mathrm{bl}\f$ Gate linkage backlash
        Dturb,  ///< \f$D_\mathrm{turb}\f$ Turbine damping coefficient
        Dbbld,  ///< \f$D_\mathrm{bf}\f$ Blade cam input deadband
        Tbf,    ///< \f$T_\mathrm{bf}\f$ Blade cam input time constant
        Blbld,  ///< \f$D_\mathrm{bs}\f$ Blade servo deadband
        Tbs,    ///< \f$T_\mathrm{bs}\f$ Blade servo time constant
        Tw,     ///< \f$T_W\f$ Water inertia time constant
        Hdam,   ///< \f$H_\mathrm{dam}\f$ Head available at the dam
        Deff,   ///< \f$D_\mathrm{eff}\f$ Off-blade-angle power decrease factor
        Pnl,    ///< \f$P_\mathrm{NL}\f$ No-load power
        Gv0,    ///< \f$G_V^{(0)}\f$ Gate position at curve point 0
        Gv1,    ///< \f$G_V^{(1)}\f$ Gate position at curve point 1
        Gv2,    ///< \f$G_V^{(2)}\f$ Gate position at curve point 2
        Gv3,    ///< \f$G_V^{(3)}\f$ Gate position at curve point 3
        Gv4,    ///< \f$G_V^{(4)}\f$ Gate position at curve point 4
        Gv5,    ///< \f$G_V^{(5)}\f$ Gate position at curve point 5
        Gv6,    ///< \f$G_V^{(6)}\f$ Gate position at curve point 6
        Gv7,    ///< \f$G_V^{(7)}\f$ Gate position at curve point 7
        Gv8,    ///< \f$G_V^{(8)}\f$ Gate position at curve point 8
        Gv9,    ///< \f$G_V^{(9)}\f$ Gate position at curve point 9
        Agv0,   ///< \f$A_\mathrm{GV}^{(0)}\f$ Gate flow area at curve point 0
        Agv1,   ///< \f$A_\mathrm{GV}^{(1)}\f$ Gate flow area at curve point 1
        Agv2,   ///< \f$A_\mathrm{GV}^{(2)}\f$ Gate flow area at curve point 2
        Agv3,   ///< \f$A_\mathrm{GV}^{(3)}\f$ Gate flow area at curve point 3
        Agv4,   ///< \f$A_\mathrm{GV}^{(4)}\f$ Gate flow area at curve point 4
        Agv5,   ///< \f$A_\mathrm{GV}^{(5)}\f$ Gate flow area at curve point 5
        Agv6,   ///< \f$A_\mathrm{GV}^{(6)}\f$ Gate flow area at curve point 6
        Agv7,   ///< \f$A_\mathrm{GV}^{(7)}\f$ Gate flow area at curve point 7
        Agv8,   ///< \f$A_\mathrm{GV}^{(8)}\f$ Gate flow area at curve point 8
        Agv9,   ///< \f$A_\mathrm{GV}^{(9)}\f$ Gate flow area at curve point 9
        Bgv0,   ///< \f$B_\mathrm{GV}^{(0)}\f$ Blade flow factor at curve point 0
        Bgv1,   ///< \f$B_\mathrm{GV}^{(1)}\f$ Blade flow factor at curve point 1
        Bgv2,   ///< \f$B_\mathrm{GV}^{(2)}\f$ Blade flow factor at curve point 2
        Bgv3,   ///< \f$B_\mathrm{GV}^{(3)}\f$ Blade flow factor at curve point 3
        Bgv4,   ///< \f$B_\mathrm{GV}^{(4)}\f$ Blade flow factor at curve point 4
        Bgv5,   ///< \f$B_\mathrm{GV}^{(5)}\f$ Blade flow factor at curve point 5
        Bgv6,   ///< \f$B_\mathrm{GV}^{(6)}\f$ Blade flow factor at curve point 6
        Bgv7,   ///< \f$B_\mathrm{GV}^{(7)}\f$ Blade flow factor at curve point 7
        Bgv8,   ///< \f$B_\mathrm{GV}^{(8)}\f$ Blade flow factor at curve point 8
        Bgv9,   ///< \f$B_\mathrm{GV}^{(9)}\f$ Blade flow factor at curve point 9
      };

      /// Buses for the H6B governor model.
      enum class H6bBuses : size_t
      {
      };

      /// Signal inputs for the H6B governor model.
      enum class H6bSignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        freq,  ///< Optional bus frequency signal ID
        pelec, ///< Optional machine electrical power signal ID
        pref,  ///< Optional active-power reference signal ID
      };

      /// Signal outputs for the H6B governor model.
      enum class H6bSignalOutputs : size_t
      {
        pmech, ///< Required mechanical power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class H6bMonitorableVariables : size_t
      {
        pmech,       ///< Mechanical power output (system base)
        gatecommand, ///< Gate command (component base)
        gate,        ///< Gate position (component base)
        blade,       ///< Blade flow factor
        flow,        ///< Turbine flow (component base)
        head,        ///< Turbine head (component base)
      };

      /// Initial values for the H6B governor model.
      enum class H6bInitialValues : size_t
      {
        pmech, ///< Mechanical power output
        speed, ///< Machine speed deviation
        freq,  ///< Bus frequency
        pelec, ///< Machine electrical power
        pref,  ///< Active-power reference
        gate,  ///< Gate position
      };

      /**
       * @brief Model data for H6B: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see H6b
       */
      template <typename real_type, typename index_type>
      using H6bData =
          ComponentData<real_type,
                        index_type,
                        H6bParameters,
                        H6bBuses,
                        H6bSignalInputs,
                        H6bSignalOutputs,
                        H6bMonitorableVariables,
                        H6bInitialValues>;

      /// Type of the manifest of the H6B data
      using H6bManifest = ComponentManifest<H6bParameters,
                                            H6bBuses,
                                            H6bSignalInputs,
                                            H6bSignalOutputs,
                                            H6bMonitorableVariables,
                                            H6bInitialValues>;

      /// Units, symbols and descriptions of the H6B data
      inline constexpr H6bManifest H6B_MANIFEST{
          .class_name     = "H6b",
          .description    = "Hydro turbine-governor model with a PID controller, power pre-positioning, and Kaplan blade control",
          .parameters     = {{
              {H6bParameters::Trate, "MW", "T^\\mathrm{rate}", "Turbine-rating power base"},
              {H6bParameters::Fd, "integer", "F_D", "Control mode selector"},
              {H6bParameters::Tsp, "s", "T_\\mathrm{sp}", "Speed transducer time constant"},
              {H6bParameters::Tpe, "s", "T_\\mathrm{pe}", "Electrical power transducer time constant"},
              {H6bParameters::Re, "p.u.", "R_e", "Permanent droop on electrical power"},
              {H6bParameters::Rg, "p.u.", "R_g", "Permanent droop on gate command"},
              {H6bParameters::Kp, "p.u.", "K_P", "Proportional gain"},
              {H6bParameters::Ki, "p.u./s", "K_I", "Integral gain"},
              {H6bParameters::Kd, "s", "K_D", "Derivative gain"},
              {H6bParameters::Td, "s", "T_D", "Derivative filter time constant"},
              {H6bParameters::Ttp, "s", "T_\\mathrm{tp}", "Transient boost duration"},
              {H6bParameters::Kfp, "p.u.", "K_\\mathrm{fp}", "Power pre-positioning gain"},
              {H6bParameters::Tff, "s", "T_\\mathrm{ff}", "Pre-positioning time constant"},
              {H6bParameters::Vtp, "p.u./s", "V_\\mathrm{tp}", "Maximum pre-positioning velocity"},
              {H6bParameters::Gmax, "p.u.", "G^{\\max}", "Maximum gate opening"},
              {H6bParameters::Gmin, "p.u.", "G^{\\min}", "Minimum gate opening"},
              {H6bParameters::Kg, "p.u./s", "K_G", "Gate servo gain"},
              {H6bParameters::Tg, "s", "T_G", "Gate servo time constant"},
              {H6bParameters::Velm, "p.u./s", "V_\\mathrm{elm}", "Maximum gate velocity"},
              {H6bParameters::Gatebl, "p.u.", "D_\\mathrm{bl}", "Gate linkage backlash"},
              {H6bParameters::Dturb, "p.u.", "D_\\mathrm{turb}", "Turbine damping coefficient"},
              {H6bParameters::Dbbld, "p.u.", "D_\\mathrm{bf}", "Blade cam input deadband"},
              {H6bParameters::Tbf, "s", "T_\\mathrm{bf}", "Blade cam input time constant"},
              {H6bParameters::Blbld, "p.u.", "D_\\mathrm{bs}", "Blade servo deadband"},
              {H6bParameters::Tbs, "s", "T_\\mathrm{bs}", "Blade servo time constant"},
              {H6bParameters::Tw, "s", "T_W", "Water inertia time constant"},
              {H6bParameters::Hdam, "p.u.", "H_\\mathrm{dam}", "Head available at the dam"},
              {H6bParameters::Deff, "p.u.", "D_\\mathrm{eff}", "Off-blade-angle power decrease factor"},
              {H6bParameters::Pnl, "p.u.", "P_\\mathrm{NL}", "No-load power"},
              {H6bParameters::Gv0, "p.u.", "G_V^{(0)}", "Gate position at curve point 0"},
              {H6bParameters::Gv1, "p.u.", "G_V^{(1)}", "Gate position at curve point 1"},
              {H6bParameters::Gv2, "p.u.", "G_V^{(2)}", "Gate position at curve point 2"},
              {H6bParameters::Gv3, "p.u.", "G_V^{(3)}", "Gate position at curve point 3"},
              {H6bParameters::Gv4, "p.u.", "G_V^{(4)}", "Gate position at curve point 4"},
              {H6bParameters::Gv5, "p.u.", "G_V^{(5)}", "Gate position at curve point 5"},
              {H6bParameters::Gv6, "p.u.", "G_V^{(6)}", "Gate position at curve point 6"},
              {H6bParameters::Gv7, "p.u.", "G_V^{(7)}", "Gate position at curve point 7"},
              {H6bParameters::Gv8, "p.u.", "G_V^{(8)}", "Gate position at curve point 8"},
              {H6bParameters::Gv9, "p.u.", "G_V^{(9)}", "Gate position at curve point 9"},
              {H6bParameters::Agv0, "p.u.", "A_\\mathrm{GV}^{(0)}", "Gate flow area at curve point 0"},
              {H6bParameters::Agv1, "p.u.", "A_\\mathrm{GV}^{(1)}", "Gate flow area at curve point 1"},
              {H6bParameters::Agv2, "p.u.", "A_\\mathrm{GV}^{(2)}", "Gate flow area at curve point 2"},
              {H6bParameters::Agv3, "p.u.", "A_\\mathrm{GV}^{(3)}", "Gate flow area at curve point 3"},
              {H6bParameters::Agv4, "p.u.", "A_\\mathrm{GV}^{(4)}", "Gate flow area at curve point 4"},
              {H6bParameters::Agv5, "p.u.", "A_\\mathrm{GV}^{(5)}", "Gate flow area at curve point 5"},
              {H6bParameters::Agv6, "p.u.", "A_\\mathrm{GV}^{(6)}", "Gate flow area at curve point 6"},
              {H6bParameters::Agv7, "p.u.", "A_\\mathrm{GV}^{(7)}", "Gate flow area at curve point 7"},
              {H6bParameters::Agv8, "p.u.", "A_\\mathrm{GV}^{(8)}", "Gate flow area at curve point 8"},
              {H6bParameters::Agv9, "p.u.", "A_\\mathrm{GV}^{(9)}", "Gate flow area at curve point 9"},
              {H6bParameters::Bgv0, "p.u.", "B_\\mathrm{GV}^{(0)}", "Blade flow factor at curve point 0"},
              {H6bParameters::Bgv1, "p.u.", "B_\\mathrm{GV}^{(1)}", "Blade flow factor at curve point 1"},
              {H6bParameters::Bgv2, "p.u.", "B_\\mathrm{GV}^{(2)}", "Blade flow factor at curve point 2"},
              {H6bParameters::Bgv3, "p.u.", "B_\\mathrm{GV}^{(3)}", "Blade flow factor at curve point 3"},
              {H6bParameters::Bgv4, "p.u.", "B_\\mathrm{GV}^{(4)}", "Blade flow factor at curve point 4"},
              {H6bParameters::Bgv5, "p.u.", "B_\\mathrm{GV}^{(5)}", "Blade flow factor at curve point 5"},
              {H6bParameters::Bgv6, "p.u.", "B_\\mathrm{GV}^{(6)}", "Blade flow factor at curve point 6"},
              {H6bParameters::Bgv7, "p.u.", "B_\\mathrm{GV}^{(7)}", "Blade flow factor at curve point 7"},
              {H6bParameters::Bgv8, "p.u.", "B_\\mathrm{GV}^{(8)}", "Blade flow factor at curve point 8"},
              {H6bParameters::Bgv9, "p.u.", "B_\\mathrm{GV}^{(9)}", "Blade flow factor at curve point 9"},
          }},
          .buses          = {},
          .inputs         = {{
              {H6bSignalInputs::speed, "Machine speed deviation"},
              {H6bSignalInputs::freq, "Bus frequency"},
              {H6bSignalInputs::pelec, "Machine electrical power, system base"},
              {H6bSignalInputs::pref, "Active-power reference, system base"},
          }},
          .outputs        = {{
              {H6bSignalOutputs::pmech, "Mechanical power output"},
          }},
          .monitors       = {{
              {H6bMonitorableVariables::pmech, "p.u.", "Mechanical power output, system base"},
              {H6bMonitorableVariables::gatecommand, "p.u.", "Gate command, component base"},
              {H6bMonitorableVariables::gate, "p.u.", "Gate position, component base"},
              {H6bMonitorableVariables::blade, "p.u.", "Blade flow factor"},
              {H6bMonitorableVariables::flow, "p.u.", "Turbine flow, component base"},
              {H6bMonitorableVariables::head, "p.u.", "Turbine head, component base"},
          }},
          .initial_values = {{
              {H6bInitialValues::pmech, "p.u.", "Mechanical power output"},
              {H6bInitialValues::speed, "p.u.", "Machine speed deviation"},
              {H6bInitialValues::freq, "p.u.", "Bus frequency"},
              {H6bInitialValues::pelec, "p.u.", "Machine electrical power"},
              {H6bInitialValues::pref, "p.u.", "Active-power reference"},
              {H6bInitialValues::gate, "p.u.", "Gate position"},
          }},
      };

      static_assert(H6B_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
