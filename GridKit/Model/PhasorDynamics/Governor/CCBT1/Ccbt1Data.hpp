/**
 * @file Ccbt1Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the CCBT1 governor model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the CCBT1 governor model.
      enum class Ccbt1Parameters : size_t
      {
        Trate,  ///< \f$T_\mathrm{rate}\f$ Turbine rating and component power base
        data,   ///< \f$\mathrm{data}\f$ Type of data input
        rvalve, ///< \f$R_\mathrm{valve}\f$ Valve position droop
        rpelec, ///< \f$R_\mathrm{pelec}\f$ Electrical power droop
        tpelec, ///< \f$T_\mathrm{pelec}\f$ Electrical power transducer time constant
        tg,     ///< \f$T_\mathrm{G}\f$ Governor time constant
        kpgov,  ///< \f$K_\mathrm{Pgov}\f$ Governor proportional gain
        kigov,  ///< \f$K_\mathrm{Igov}\f$ Governor integral gain
        vmax,   ///< \f$V^{\max}\f$ Maximum valve position
        vmin,   ///< \f$V^{\min}\f$ Minimum valve position
        ah,     ///< \f$a_\mathrm{h}\f$ High-pressure turbine power fraction
        trh,    ///< \f$T_\mathrm{RH}\f$ Reheater time constant
        ref,    ///< \f$\mathrm{ref}\f$ Boiler or turbine controller reference
        kp1,    ///< \f$K_\mathrm{P1}\f$ Turbine pressure controller proportional gain
        ki1,    ///< \f$K_\mathrm{I1}\f$ Turbine pressure controller integral gain
        max1,   ///< \f$y_1^{\max}\f$ Turbine pressure controller maximum output
        min1,   ///< \f$y_1^{\min}\f$ Turbine pressure controller minimum output
        rmax1,  ///< \f$R_1^{\max}\f$ Turbine pressure controller maximum output rate
        rmin1,  ///< \f$R_1^{\min}\f$ Turbine pressure controller minimum output rate
        kp2,    ///< \f$K_\mathrm{P2}\f$ Boiler pressure controller proportional gain
        ki2,    ///< \f$K_\mathrm{I2}\f$ Boiler pressure controller integral gain
        max2,   ///< \f$y_2^{\max}\f$ Boiler pressure controller maximum output
        min2,   ///< \f$y_2^{\min}\f$ Boiler pressure controller minimum output
        rmax2,  ///< \f$R_2^{\max}\f$ Boiler pressure controller maximum output rate
        rmin2,  ///< \f$R_2^{\min}\f$ Boiler pressure controller minimum output rate
        kp3,    ///< \f$K_\mathrm{P3}\f$ Boiler load controller proportional gain
        ki3,    ///< \f$K_\mathrm{I3}\f$ Boiler load controller integral gain
        max3,   ///< \f$y_3^{\max}\f$ Boiler load controller maximum output
        min3,   ///< \f$y_3^{\min}\f$ Boiler load controller minimum output
        rmax3,  ///< \f$R_3^{\max}\f$ Boiler load controller maximum output rate
        rmin3,  ///< \f$R_3^{\min}\f$ Boiler load controller minimum output rate
        kp4,    ///< \f$K_\mathrm{P4}\f$ Boiler fuel controller proportional gain
        ki4,    ///< \f$K_\mathrm{I4}\f$ Boiler fuel controller integral gain
        max4,   ///< \f$y_4^{\max}\f$ Boiler fuel controller maximum output
        min4,   ///< \f$y_4^{\min}\f$ Boiler fuel controller minimum output
        rmax4,  ///< \f$R_4^{\max}\f$ Boiler fuel controller maximum output rate
        rmin4,  ///< \f$R_4^{\min}\f$ Boiler fuel controller minimum output rate
        kp5,    ///< \f$K_\mathrm{P5}\f$ Turbine load controller proportional gain
        ki5,    ///< \f$K_\mathrm{I5}\f$ Turbine load controller integral gain
        max5,   ///< \f$y_5^{\max}\f$ Turbine load controller maximum output
        min5,   ///< \f$y_5^{\min}\f$ Turbine load controller minimum output
        rmax5,  ///< \f$R_5^{\max}\f$ Turbine load controller maximum output rate
        rmin5,  ///< \f$R_5^{\min}\f$ Turbine load controller minimum output rate
        kp6,    ///< \f$K_\mathrm{P6}\f$ Load turbine controller proportional gain
        ki6,    ///< \f$K_\mathrm{I6}\f$ Load turbine controller integral gain
        max6,   ///< \f$y_6^{\max}\f$ Load turbine controller maximum output
        min6,   ///< \f$y_6^{\min}\f$ Load turbine controller minimum output
        rmax6,  ///< \f$R_6^{\max}\f$ Load turbine controller maximum output rate
        rmin6,  ///< \f$R_6^{\min}\f$ Load turbine controller minimum output rate
        kp7,    ///< \f$K_\mathrm{P7}\f$ Steam flow feedforward proportional gain
        kd7,    ///< \f$K_\mathrm{D7}\f$ Steam flow feedforward derivative gain
        max7,   ///< \f$y_7^{\max}\f$ Steam flow feedforward maximum output
        min7,   ///< \f$y_7^{\min}\f$ Steam flow feedforward minimum output
        td7,    ///< \f$T_\mathrm{D7}\f$ Steam flow feedforward derivative time constant
        kplm,   ///< \f$K_\mathrm{PLM}\f$ Low steam pressure limiter gain
        plmref, ///< \f$P_\mathrm{lmref}\f$ Low steam pressure limiter reference, fraction of the pressure reference
        tf,     ///< \f$T_\mathrm{F}\f$ Fuel system time constant
        tw,     ///< \f$T_\mathrm{W}\f$ Steam generation time constant
        td,     ///< \f$T_\mathrm{D}\f$ Boiler drum time constant
        kp,     ///< \f$K_\mathrm{P}\f$ Superheater pressure drop factor
        kb,     ///< \f$K_\mathrm{B}\f$ Frequency error gain
        dbd,    ///< \f$d_\mathrm{bd}\f$ Frequency deadband half-width
        flag,   ///< \f$\mathrm{flag}\f$ Control input flag
        dref,   ///< \f$D_\mathrm{ref}\f$ Load ramp
        gv1,    ///< \f$G_\mathrm{v1}\f$ Valve position at the characteristic breakpoint
        gvb1,   ///< \f$G_\mathrm{vb1}\f$ Flow area at the characteristic breakpoint
        p0,     ///< \f$p_0\f$ Steam pressure at zero load
        h1,     ///< \f$h_1\f$ First load breakpoint
        p1,     ///< \f$p_1\f$ Steam pressure at the first breakpoint
        h2,     ///< \f$h_2\f$ Second load breakpoint
        p2,     ///< \f$p_2\f$ Steam pressure at the second breakpoint
      };

      /// Buses for the CCBT1 governor model.
      enum class Ccbt1Buses : size_t
      {
      };

      /// Signal inputs for the CCBT1 governor model.
      enum class Ccbt1SignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        pelec, ///< Optional machine electrical power signal ID
        pref,  ///< Optional load reference signal ID
        wref,  ///< Optional governor speed reference, deviation from synchronous speed signal ID
        paux,  ///< Optional auxiliary load reference signal ID
      };

      /// Signal outputs for the CCBT1 governor model.
      enum class Ccbt1SignalOutputs : size_t
      {
        pmech, ///< Required mechanical power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Ccbt1MonitorableVariables : size_t
      {
        pmech, ///< Mechanical power output (system base)
        valve, ///< Valve position
        drum,  ///< Drum pressure
        fuel,  ///< Fuel flow
        steam, ///< Steam generation
      };

      /// Initial values for the CCBT1 governor model.
      enum class Ccbt1InitialValues : size_t
      {
        pmech, ///< Mechanical power output
        speed, ///< Machine speed deviation
        pelec, ///< Machine electrical power
        paux,  ///< Auxiliary load reference
        pref,  ///< Load reference
        wref,  ///< Governor speed reference, deviation from synchronous speed
        valve, ///< Valve position
      };

      /**
       * @brief Model data for CCBT1: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Ccbt1
       */
      template <typename real_type, typename index_type>
      using Ccbt1Data =
          ComponentData<real_type,
                        index_type,
                        Ccbt1Parameters,
                        Ccbt1Buses,
                        Ccbt1SignalInputs,
                        Ccbt1SignalOutputs,
                        Ccbt1MonitorableVariables,
                        Ccbt1InitialValues>;

      /// Type of the manifest of the CCBT1 data
      using Ccbt1Manifest = ComponentManifest<Ccbt1Parameters,
                                              Ccbt1Buses,
                                              Ccbt1SignalInputs,
                                              Ccbt1SignalOutputs,
                                              Ccbt1MonitorableVariables,
                                              Ccbt1InitialValues>;

      /// Units, symbols and descriptions of the CCBT1 data
      inline constexpr Ccbt1Manifest CCBT1_MANIFEST{
          .class_name     = "Ccbt1",
          .description    = "Steam plant boiler, turbine and governor model with coordinated controls",
          .parameters     = {{
              {Ccbt1Parameters::Trate, "MW", "T_\\mathrm{rate}", "Turbine rating and component power base"},
              {Ccbt1Parameters::data, "-", "\\mathrm{data}", "Type of data input"},
              {Ccbt1Parameters::rvalve, "p.u.", "R_\\mathrm{valve}", "Valve position droop"},
              {Ccbt1Parameters::rpelec, "p.u.", "R_\\mathrm{pelec}", "Electrical power droop"},
              {Ccbt1Parameters::tpelec, "s", "T_\\mathrm{pelec}", "Electrical power transducer time constant"},
              {Ccbt1Parameters::tg, "s", "T_\\mathrm{G}", "Governor time constant"},
              {Ccbt1Parameters::kpgov, "p.u.", "K_\\mathrm{Pgov}", "Governor proportional gain"},
              {Ccbt1Parameters::kigov, "p.u./s", "K_\\mathrm{Igov}", "Governor integral gain"},
              {Ccbt1Parameters::vmax, "p.u.", "V^{\\max}", "Maximum valve position"},
              {Ccbt1Parameters::vmin, "p.u.", "V^{\\min}", "Minimum valve position"},
              {Ccbt1Parameters::ah, "p.u.", "a_\\mathrm{h}", "High-pressure turbine power fraction"},
              {Ccbt1Parameters::trh, "s", "T_\\mathrm{RH}", "Reheater time constant"},
              {Ccbt1Parameters::ref, "-", "\\mathrm{ref}", "Boiler or turbine controller reference"},
              {Ccbt1Parameters::kp1, "p.u.", "K_\\mathrm{P1}", "Turbine pressure controller proportional gain"},
              {Ccbt1Parameters::ki1, "p.u./s", "K_\\mathrm{I1}", "Turbine pressure controller integral gain"},
              {Ccbt1Parameters::max1, "p.u.", "y_1^{\\max}", "Turbine pressure controller maximum output"},
              {Ccbt1Parameters::min1, "p.u.", "y_1^{\\min}", "Turbine pressure controller minimum output"},
              {Ccbt1Parameters::rmax1, "p.u./s", "R_1^{\\max}", "Turbine pressure controller maximum output rate"},
              {Ccbt1Parameters::rmin1, "p.u./s", "R_1^{\\min}", "Turbine pressure controller minimum output rate"},
              {Ccbt1Parameters::kp2, "p.u.", "K_\\mathrm{P2}", "Boiler pressure controller proportional gain"},
              {Ccbt1Parameters::ki2, "p.u./s", "K_\\mathrm{I2}", "Boiler pressure controller integral gain"},
              {Ccbt1Parameters::max2, "p.u.", "y_2^{\\max}", "Boiler pressure controller maximum output"},
              {Ccbt1Parameters::min2, "p.u.", "y_2^{\\min}", "Boiler pressure controller minimum output"},
              {Ccbt1Parameters::rmax2, "p.u./s", "R_2^{\\max}", "Boiler pressure controller maximum output rate"},
              {Ccbt1Parameters::rmin2, "p.u./s", "R_2^{\\min}", "Boiler pressure controller minimum output rate"},
              {Ccbt1Parameters::kp3, "p.u.", "K_\\mathrm{P3}", "Boiler load controller proportional gain"},
              {Ccbt1Parameters::ki3, "p.u./s", "K_\\mathrm{I3}", "Boiler load controller integral gain"},
              {Ccbt1Parameters::max3, "p.u.", "y_3^{\\max}", "Boiler load controller maximum output"},
              {Ccbt1Parameters::min3, "p.u.", "y_3^{\\min}", "Boiler load controller minimum output"},
              {Ccbt1Parameters::rmax3, "p.u./s", "R_3^{\\max}", "Boiler load controller maximum output rate"},
              {Ccbt1Parameters::rmin3, "p.u./s", "R_3^{\\min}", "Boiler load controller minimum output rate"},
              {Ccbt1Parameters::kp4, "p.u.", "K_\\mathrm{P4}", "Boiler fuel controller proportional gain"},
              {Ccbt1Parameters::ki4, "p.u./s", "K_\\mathrm{I4}", "Boiler fuel controller integral gain"},
              {Ccbt1Parameters::max4, "p.u.", "y_4^{\\max}", "Boiler fuel controller maximum output"},
              {Ccbt1Parameters::min4, "p.u.", "y_4^{\\min}", "Boiler fuel controller minimum output"},
              {Ccbt1Parameters::rmax4, "p.u./s", "R_4^{\\max}", "Boiler fuel controller maximum output rate"},
              {Ccbt1Parameters::rmin4, "p.u./s", "R_4^{\\min}", "Boiler fuel controller minimum output rate"},
              {Ccbt1Parameters::kp5, "p.u.", "K_\\mathrm{P5}", "Turbine load controller proportional gain"},
              {Ccbt1Parameters::ki5, "p.u./s", "K_\\mathrm{I5}", "Turbine load controller integral gain"},
              {Ccbt1Parameters::max5, "p.u.", "y_5^{\\max}", "Turbine load controller maximum output"},
              {Ccbt1Parameters::min5, "p.u.", "y_5^{\\min}", "Turbine load controller minimum output"},
              {Ccbt1Parameters::rmax5, "p.u./s", "R_5^{\\max}", "Turbine load controller maximum output rate"},
              {Ccbt1Parameters::rmin5, "p.u./s", "R_5^{\\min}", "Turbine load controller minimum output rate"},
              {Ccbt1Parameters::kp6, "p.u.", "K_\\mathrm{P6}", "Load turbine controller proportional gain"},
              {Ccbt1Parameters::ki6, "p.u./s", "K_\\mathrm{I6}", "Load turbine controller integral gain"},
              {Ccbt1Parameters::max6, "p.u.", "y_6^{\\max}", "Load turbine controller maximum output"},
              {Ccbt1Parameters::min6, "p.u.", "y_6^{\\min}", "Load turbine controller minimum output"},
              {Ccbt1Parameters::rmax6, "p.u./s", "R_6^{\\max}", "Load turbine controller maximum output rate"},
              {Ccbt1Parameters::rmin6, "p.u./s", "R_6^{\\min}", "Load turbine controller minimum output rate"},
              {Ccbt1Parameters::kp7, "p.u.", "K_\\mathrm{P7}", "Steam flow feedforward proportional gain"},
              {Ccbt1Parameters::kd7, "s", "K_\\mathrm{D7}", "Steam flow feedforward derivative gain"},
              {Ccbt1Parameters::max7, "p.u.", "y_7^{\\max}", "Steam flow feedforward maximum output"},
              {Ccbt1Parameters::min7, "p.u.", "y_7^{\\min}", "Steam flow feedforward minimum output"},
              {Ccbt1Parameters::td7, "s", "T_\\mathrm{D7}", "Steam flow feedforward derivative time constant"},
              {Ccbt1Parameters::kplm, "p.u.", "K_\\mathrm{PLM}", "Low steam pressure limiter gain"},
              {Ccbt1Parameters::plmref, "p.u.", "P_\\mathrm{lmref}", "Low steam pressure limiter reference, fraction of the pressure reference"},
              {Ccbt1Parameters::tf, "s", "T_\\mathrm{F}", "Fuel system time constant"},
              {Ccbt1Parameters::tw, "s", "T_\\mathrm{W}", "Steam generation time constant"},
              {Ccbt1Parameters::td, "s", "T_\\mathrm{D}", "Boiler drum time constant"},
              {Ccbt1Parameters::kp, "p.u.", "K_\\mathrm{P}", "Superheater pressure drop factor"},
              {Ccbt1Parameters::kb, "p.u.", "K_\\mathrm{B}", "Frequency error gain"},
              {Ccbt1Parameters::dbd, "p.u.", "d_\\mathrm{bd}", "Frequency deadband half-width"},
              {Ccbt1Parameters::flag, "-", "\\mathrm{flag}", "Control input flag"},
              {Ccbt1Parameters::dref, "MW", "D_\\mathrm{ref}", "Load ramp"},
              {Ccbt1Parameters::gv1, "p.u.", "G_\\mathrm{v1}", "Valve position at the characteristic breakpoint"},
              {Ccbt1Parameters::gvb1, "p.u.", "G_\\mathrm{vb1}", "Flow area at the characteristic breakpoint"},
              {Ccbt1Parameters::p0, "p.u.", "p_0", "Steam pressure at zero load"},
              {Ccbt1Parameters::h1, "p.u.", "h_1", "First load breakpoint"},
              {Ccbt1Parameters::p1, "p.u.", "p_1", "Steam pressure at the first breakpoint"},
              {Ccbt1Parameters::h2, "p.u.", "h_2", "Second load breakpoint"},
              {Ccbt1Parameters::p2, "p.u.", "p_2", "Steam pressure at the second breakpoint"},
          }},
          .buses          = {},
          .inputs         = {{
              {Ccbt1SignalInputs::speed, "Machine speed deviation"},
              {Ccbt1SignalInputs::pelec, "Machine electrical power, system base"},
              {Ccbt1SignalInputs::pref, "Load reference, system base"},
              {Ccbt1SignalInputs::wref, "Governor speed reference, deviation from synchronous speed"},
              {Ccbt1SignalInputs::paux, "Auxiliary load reference, system base"},
          }},
          .outputs        = {{
              {Ccbt1SignalOutputs::pmech, "Mechanical power output"},
          }},
          .monitors       = {{
              {Ccbt1MonitorableVariables::pmech, "p.u.", "Mechanical power output, system base"},
              {Ccbt1MonitorableVariables::valve, "p.u.", "Valve position"},
              {Ccbt1MonitorableVariables::drum, "p.u.", "Drum pressure"},
              {Ccbt1MonitorableVariables::fuel, "p.u.", "Fuel flow"},
              {Ccbt1MonitorableVariables::steam, "p.u.", "Steam generation"},
          }},
          .initial_values = {{
              {Ccbt1InitialValues::pmech, "p.u.", "Mechanical power output"},
              {Ccbt1InitialValues::speed, "p.u.", "Machine speed deviation"},
              {Ccbt1InitialValues::pelec, "p.u.", "Machine electrical power"},
              {Ccbt1InitialValues::paux, "p.u.", "Auxiliary load reference"},
              {Ccbt1InitialValues::pref, "p.u.", "Load reference"},
              {Ccbt1InitialValues::wref, "p.u.", "Governor speed reference, deviation from synchronous speed"},
              {Ccbt1InitialValues::valve, "p.u.", "Valve position"},
          }},
      };

      static_assert(CCBT1_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
