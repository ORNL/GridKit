/**
 * @file H6eData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the H6E governor model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the H6E governor model.
      enum class H6eParameters : size_t
      {
        trate,  ///< \f$T^\mathrm{rate}\f$ Turbine-rating power base
        fd,     ///< \f$F_D\f$ Control mode selector
        re,     ///< \f$R_e\f$ Permanent droop on electrical power
        rg,     ///< \f$R_g\f$ Permanent droop on gate command
        tpe,    ///< \f$T_\mathrm{pe}\f$ Electrical power transducer time constant
        tsp,    ///< \f$T_\mathrm{sp}\f$ Speed transducer time constant
        kp,     ///< \f$K_P\f$ Proportional gain
        ki,     ///< \f$K_I\f$ Integral gain
        kd,     ///< \f$K_D\f$ Derivative gain
        td,     ///< \f$T_D\f$ Derivative filter time constant
        velm,   ///< \f$V_\mathrm{elm}\f$ Maximum gate velocity
        gmax,   ///< \f$G^{\max}\f$ Maximum gate opening
        gmin,   ///< \f$G^{\min}\f$ Minimum gate opening
        buf,    ///< \f$B_\mathrm{uf}\f$ Upper limit of the gate buffer region
        buv,    ///< \f$B_\mathrm{uv}\f$ Maximum gate closing velocity in the buffer region
        kg,     ///< \f$K_G\f$ Gate servo gain
        tg,     ///< \f$T_G\f$ Gate servo time constant
        blg,    ///< \f$B_\mathrm{lg}\f$ Gate linkage backlash
        dbbd,   ///< \f$D_\mathrm{bd}\f$ Blade cam output deadband
        tbd,    ///< \f$T_\mathrm{bd}\f$ Blade cam output time constant
        blb,    ///< \f$B_\mathrm{lb}\f$ Blade linkage backlash
        dbbs,   ///< \f$D_\mathrm{bs}\f$ Blade servo deadband
        tbs,    ///< \f$T_\mathrm{bs}\f$ Blade servo time constant
        bgvmin, ///< \f$B_\mathrm{GV}^{\min}\f$ Blade flow area factor at zero blade stroke
        blv,    ///< \f$B_\mathrm{lv}\f$ Maximum blade velocity
        dturb,  ///< \f$D_\mathrm{turb}\f$ Turbine damping coefficient
        pgc,    ///< \f$P_\mathrm{GC}\f$ Motoring power with closed gates
        deff,   ///< \f$D_\mathrm{eff}\f$ Off-blade-angle power decrease factor
        hdam,   ///< \f$H_\mathrm{dam}\f$ Head available at the dam
        tw,     ///< \f$T_W\f$ Water inertia time constant
        sprate, ///< \f$S_\mathrm{prate}\f$ Reference ramp rate
        gv0,    ///< \f$G_V^{(0)}\f$ Gate stroke at curve point 0
        gv1,    ///< \f$G_V^{(1)}\f$ Gate stroke at curve point 1
        gv2,    ///< \f$G_V^{(2)}\f$ Gate stroke at curve point 2
        gv3,    ///< \f$G_V^{(3)}\f$ Gate stroke at curve point 3
        gv4,    ///< \f$G_V^{(4)}\f$ Gate stroke at curve point 4
        gv5,    ///< \f$G_V^{(5)}\f$ Gate stroke at curve point 5
        gv6,    ///< \f$G_V^{(6)}\f$ Gate stroke at curve point 6
        gv7,    ///< \f$G_V^{(7)}\f$ Gate stroke at curve point 7
        gv8,    ///< \f$G_V^{(8)}\f$ Gate stroke at curve point 8
        gv9,    ///< \f$G_V^{(9)}\f$ Gate stroke at curve point 9
        pgv0,   ///< \f$P_\mathrm{GV}^{(0)}\f$ Turbine power at curve point 0
        pgv1,   ///< \f$P_\mathrm{GV}^{(1)}\f$ Turbine power at curve point 1
        pgv2,   ///< \f$P_\mathrm{GV}^{(2)}\f$ Turbine power at curve point 2
        pgv3,   ///< \f$P_\mathrm{GV}^{(3)}\f$ Turbine power at curve point 3
        pgv4,   ///< \f$P_\mathrm{GV}^{(4)}\f$ Turbine power at curve point 4
        pgv5,   ///< \f$P_\mathrm{GV}^{(5)}\f$ Turbine power at curve point 5
        pgv6,   ///< \f$P_\mathrm{GV}^{(6)}\f$ Turbine power at curve point 6
        pgv7,   ///< \f$P_\mathrm{GV}^{(7)}\f$ Turbine power at curve point 7
        pgv8,   ///< \f$P_\mathrm{GV}^{(8)}\f$ Turbine power at curve point 8
        pgv9,   ///< \f$P_\mathrm{GV}^{(9)}\f$ Turbine power at curve point 9
        bgv0,   ///< \f$B_\mathrm{GV}^{(0)}\f$ Blade stroke at curve point 0
        bgv1,   ///< \f$B_\mathrm{GV}^{(1)}\f$ Blade stroke at curve point 1
        bgv2,   ///< \f$B_\mathrm{GV}^{(2)}\f$ Blade stroke at curve point 2
        bgv3,   ///< \f$B_\mathrm{GV}^{(3)}\f$ Blade stroke at curve point 3
        bgv4,   ///< \f$B_\mathrm{GV}^{(4)}\f$ Blade stroke at curve point 4
        bgv5,   ///< \f$B_\mathrm{GV}^{(5)}\f$ Blade stroke at curve point 5
        bgv6,   ///< \f$B_\mathrm{GV}^{(6)}\f$ Blade stroke at curve point 6
        bgv7,   ///< \f$B_\mathrm{GV}^{(7)}\f$ Blade stroke at curve point 7
        bgv8,   ///< \f$B_\mathrm{GV}^{(8)}\f$ Blade stroke at curve point 8
        bgv9,   ///< \f$B_\mathrm{GV}^{(9)}\f$ Blade stroke at curve point 9
      };

      /// Buses for the H6E governor model.
      enum class H6eBuses : size_t
      {
      };

      /// Signal inputs for the H6E governor model.
      enum class H6eSignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        freq,  ///< Optional bus frequency signal ID
        pelec, ///< Optional machine electrical power signal ID
        pref,  ///< Optional active-power reference signal ID
        paux,  ///< Optional auxiliary active-power signal signal ID
      };

      /// Signal outputs for the H6E governor model.
      enum class H6eSignalOutputs : size_t
      {
        pmech, ///< Required mechanical power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class H6eMonitorableVariables : size_t
      {
        pmech,       ///< Mechanical power output (system base)
        gatecommand, ///< Gate command (component base)
        gate,        ///< Gate position (component base)
        blade,       ///< Blade position
        flow,        ///< Turbine flow (component base)
        head,        ///< Turbine head (component base)
      };

      /// Initial values for the H6E governor model.
      enum class H6eInitialValues : size_t
      {
        pmech, ///< Mechanical power output
        speed, ///< Machine speed deviation
        freq,  ///< Bus frequency
        pelec, ///< Machine electrical power
        paux,  ///< Auxiliary active-power signal
        pref,  ///< Active-power reference
        gate,  ///< Gate position
      };

      /**
       * @brief Model data for H6E: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see H6e
       */
      template <typename real_type, typename index_type>
      using H6eData =
          ComponentData<real_type,
                        index_type,
                        H6eParameters,
                        H6eBuses,
                        H6eSignalInputs,
                        H6eSignalOutputs,
                        H6eMonitorableVariables,
                        H6eInitialValues>;

      /// Type of the manifest of the H6E data
      using H6eManifest = ComponentManifest<H6eParameters,
                                            H6eBuses,
                                            H6eSignalInputs,
                                            H6eSignalOutputs,
                                            H6eMonitorableVariables,
                                            H6eInitialValues>;

      /// Units, symbols and descriptions of the H6E data
      inline constexpr H6eManifest H6E_MANIFEST{
          .class_name     = "H6e",
          .description    = "Hydro turbine-governor model with a PID controller, speed or load control, a gate buffer, and Kaplan blade control",
          .parameters     = {{
              {H6eParameters::trate, "MW", "T^\\mathrm{rate}", "Turbine-rating power base"},
              {H6eParameters::fd, "integer", "F_D", "Control mode selector"},
              {H6eParameters::re, "p.u.", "R_e", "Permanent droop on electrical power"},
              {H6eParameters::rg, "p.u.", "R_g", "Permanent droop on gate command"},
              {H6eParameters::tpe, "s", "T_\\mathrm{pe}", "Electrical power transducer time constant"},
              {H6eParameters::tsp, "s", "T_\\mathrm{sp}", "Speed transducer time constant"},
              {H6eParameters::kp, "p.u.", "K_P", "Proportional gain"},
              {H6eParameters::ki, "p.u./s", "K_I", "Integral gain"},
              {H6eParameters::kd, "s", "K_D", "Derivative gain"},
              {H6eParameters::td, "s", "T_D", "Derivative filter time constant"},
              {H6eParameters::velm, "p.u./s", "V_\\mathrm{elm}", "Maximum gate velocity"},
              {H6eParameters::gmax, "p.u.", "G^{\\max}", "Maximum gate opening"},
              {H6eParameters::gmin, "p.u.", "G^{\\min}", "Minimum gate opening"},
              {H6eParameters::buf, "p.u.", "B_\\mathrm{uf}", "Upper limit of the gate buffer region"},
              {H6eParameters::buv, "p.u./s", "B_\\mathrm{uv}", "Maximum gate closing velocity in the buffer region"},
              {H6eParameters::kg, "p.u./s", "K_G", "Gate servo gain"},
              {H6eParameters::tg, "s", "T_G", "Gate servo time constant"},
              {H6eParameters::blg, "p.u.", "B_\\mathrm{lg}", "Gate linkage backlash"},
              {H6eParameters::dbbd, "p.u.", "D_\\mathrm{bd}", "Blade cam output deadband"},
              {H6eParameters::tbd, "s", "T_\\mathrm{bd}", "Blade cam output time constant"},
              {H6eParameters::blb, "p.u.", "B_\\mathrm{lb}", "Blade linkage backlash"},
              {H6eParameters::dbbs, "p.u.", "D_\\mathrm{bs}", "Blade servo deadband"},
              {H6eParameters::tbs, "s", "T_\\mathrm{bs}", "Blade servo time constant"},
              {H6eParameters::bgvmin, "p.u.", "B_\\mathrm{GV}^{\\min}", "Blade flow area factor at zero blade stroke"},
              {H6eParameters::blv, "p.u./s", "B_\\mathrm{lv}", "Maximum blade velocity"},
              {H6eParameters::dturb, "p.u.", "D_\\mathrm{turb}", "Turbine damping coefficient"},
              {H6eParameters::pgc, "p.u.", "P_\\mathrm{GC}", "Motoring power with closed gates"},
              {H6eParameters::deff, "p.u.", "D_\\mathrm{eff}", "Off-blade-angle power decrease factor"},
              {H6eParameters::hdam, "p.u.", "H_\\mathrm{dam}", "Head available at the dam"},
              {H6eParameters::tw, "s", "T_W", "Water inertia time constant"},
              {H6eParameters::sprate, "p.u./s", "S_\\mathrm{prate}", "Reference ramp rate"},
              {H6eParameters::gv0, "p.u.", "G_V^{(0)}", "Gate stroke at curve point 0"},
              {H6eParameters::gv1, "p.u.", "G_V^{(1)}", "Gate stroke at curve point 1"},
              {H6eParameters::gv2, "p.u.", "G_V^{(2)}", "Gate stroke at curve point 2"},
              {H6eParameters::gv3, "p.u.", "G_V^{(3)}", "Gate stroke at curve point 3"},
              {H6eParameters::gv4, "p.u.", "G_V^{(4)}", "Gate stroke at curve point 4"},
              {H6eParameters::gv5, "p.u.", "G_V^{(5)}", "Gate stroke at curve point 5"},
              {H6eParameters::gv6, "p.u.", "G_V^{(6)}", "Gate stroke at curve point 6"},
              {H6eParameters::gv7, "p.u.", "G_V^{(7)}", "Gate stroke at curve point 7"},
              {H6eParameters::gv8, "p.u.", "G_V^{(8)}", "Gate stroke at curve point 8"},
              {H6eParameters::gv9, "p.u.", "G_V^{(9)}", "Gate stroke at curve point 9"},
              {H6eParameters::pgv0, "p.u.", "P_\\mathrm{GV}^{(0)}", "Turbine power at curve point 0"},
              {H6eParameters::pgv1, "p.u.", "P_\\mathrm{GV}^{(1)}", "Turbine power at curve point 1"},
              {H6eParameters::pgv2, "p.u.", "P_\\mathrm{GV}^{(2)}", "Turbine power at curve point 2"},
              {H6eParameters::pgv3, "p.u.", "P_\\mathrm{GV}^{(3)}", "Turbine power at curve point 3"},
              {H6eParameters::pgv4, "p.u.", "P_\\mathrm{GV}^{(4)}", "Turbine power at curve point 4"},
              {H6eParameters::pgv5, "p.u.", "P_\\mathrm{GV}^{(5)}", "Turbine power at curve point 5"},
              {H6eParameters::pgv6, "p.u.", "P_\\mathrm{GV}^{(6)}", "Turbine power at curve point 6"},
              {H6eParameters::pgv7, "p.u.", "P_\\mathrm{GV}^{(7)}", "Turbine power at curve point 7"},
              {H6eParameters::pgv8, "p.u.", "P_\\mathrm{GV}^{(8)}", "Turbine power at curve point 8"},
              {H6eParameters::pgv9, "p.u.", "P_\\mathrm{GV}^{(9)}", "Turbine power at curve point 9"},
              {H6eParameters::bgv0, "p.u.", "B_\\mathrm{GV}^{(0)}", "Blade stroke at curve point 0"},
              {H6eParameters::bgv1, "p.u.", "B_\\mathrm{GV}^{(1)}", "Blade stroke at curve point 1"},
              {H6eParameters::bgv2, "p.u.", "B_\\mathrm{GV}^{(2)}", "Blade stroke at curve point 2"},
              {H6eParameters::bgv3, "p.u.", "B_\\mathrm{GV}^{(3)}", "Blade stroke at curve point 3"},
              {H6eParameters::bgv4, "p.u.", "B_\\mathrm{GV}^{(4)}", "Blade stroke at curve point 4"},
              {H6eParameters::bgv5, "p.u.", "B_\\mathrm{GV}^{(5)}", "Blade stroke at curve point 5"},
              {H6eParameters::bgv6, "p.u.", "B_\\mathrm{GV}^{(6)}", "Blade stroke at curve point 6"},
              {H6eParameters::bgv7, "p.u.", "B_\\mathrm{GV}^{(7)}", "Blade stroke at curve point 7"},
              {H6eParameters::bgv8, "p.u.", "B_\\mathrm{GV}^{(8)}", "Blade stroke at curve point 8"},
              {H6eParameters::bgv9, "p.u.", "B_\\mathrm{GV}^{(9)}", "Blade stroke at curve point 9"},
          }},
          .buses          = {},
          .inputs         = {{
              {H6eSignalInputs::speed, "Machine speed deviation"},
              {H6eSignalInputs::freq, "Bus frequency"},
              {H6eSignalInputs::pelec, "Machine electrical power, system base"},
              {H6eSignalInputs::pref, "Active-power reference, system base"},
              {H6eSignalInputs::paux, "Auxiliary active-power signal, system base"},
          }},
          .outputs        = {{
              {H6eSignalOutputs::pmech, "Mechanical power output"},
          }},
          .monitors       = {{
              {H6eMonitorableVariables::pmech, "p.u.", "Mechanical power output, system base"},
              {H6eMonitorableVariables::gatecommand, "p.u.", "Gate command, component base"},
              {H6eMonitorableVariables::gate, "p.u.", "Gate position, component base"},
              {H6eMonitorableVariables::blade, "p.u.", "Blade position"},
              {H6eMonitorableVariables::flow, "p.u.", "Turbine flow, component base"},
              {H6eMonitorableVariables::head, "p.u.", "Turbine head, component base"},
          }},
          .initial_values = {{
              {H6eInitialValues::pmech, "p.u.", "Mechanical power output"},
              {H6eInitialValues::speed, "p.u.", "Machine speed deviation"},
              {H6eInitialValues::freq, "p.u.", "Bus frequency"},
              {H6eInitialValues::pelec, "p.u.", "Machine electrical power"},
              {H6eInitialValues::paux, "p.u.", "Auxiliary active-power signal"},
              {H6eInitialValues::pref, "p.u.", "Active-power reference"},
              {H6eInitialValues::gate, "p.u.", "Gate position"},
          }},
      };

      static_assert(H6E_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
