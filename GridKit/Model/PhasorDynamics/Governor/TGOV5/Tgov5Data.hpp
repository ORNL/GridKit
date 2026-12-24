/**
 * @file Tgov5Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the TGOV5 governor model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the TGOV5 governor model.
      enum class Tgov5Parameters : size_t
      {
        mva,     ///< \f$S^\mathrm{base}\f$ Component power base
        K,       ///< \f$K\f$ Governor gain, reciprocal of droop
        T1,      ///< \f$T_1\f$ Governor lag time constant
        T2,      ///< \f$T_2\f$ Governor lead time constant
        T3,      ///< \f$T_3\f$ Valve positioner time constant
        Uo,      ///< \f$U_\mathrm{o}\f$ Maximum valve opening velocity
        Uc,      ///< \f$U_\mathrm{c}\f$ Maximum valve closing velocity
        Vmax,    ///< \f$V^{\max}\f$ Maximum valve position
        Vmin,    ///< \f$V^{\min}\f$ Minimum valve position
        T4,      ///< \f$T_4\f$ Steam bowl time constant
        K1,      ///< \f$K_1\f$ High-pressure power fraction of the steam bowl
        K2,      ///< \f$K_2\f$ Low-pressure power fraction of the steam bowl
        T5,      ///< \f$T_5\f$ Reheater time constant
        K3,      ///< \f$K_3\f$ High-pressure power fraction of the reheater
        K4,      ///< \f$K_4\f$ Low-pressure power fraction of the reheater
        T6,      ///< \f$T_6\f$ Crossover time constant
        K5,      ///< \f$K_5\f$ High-pressure power fraction of the crossover
        K6,      ///< \f$K_6\f$ Low-pressure power fraction of the crossover
        T7,      ///< \f$T_7\f$ Double reheat time constant
        K7,      ///< \f$K_7\f$ High-pressure power fraction of the double reheat
        K8,      ///< \f$K_8\f$ Low-pressure power fraction of the double reheat
        K9,      ///< \f$K_9\f$ Pressure drop gain of the drum pressure
        K10,     ///< \f$K_{10}\f$ Fuel feedforward gain of the steam flow
        K11,     ///< \f$K_{11}\f$ Fuel feedforward gain of the desired power
        K12,     ///< \f$K_{12}\f$ Pressure error bias gain of the load reference
        K13,     ///< \f$K_{13}\f$ Pressure setpoint gain of the power demand
        K14,     ///< \f$K_{14}\f$ Load reference integrator gain
        Rmax,    ///< \f$R^{\max}\f$ Maximum load reference rate
        Rmin,    ///< \f$R^{\min}\f$ Minimum load reference rate
        Lmax,    ///< \f$L^{\max}\f$ Maximum load reference
        Lmin,    ///< \f$L^{\min}\f$ Minimum load reference
        C1,      ///< \f$C_1\f$ Pressure drop coefficient
        C2,      ///< \f$C_2\f$ Pressure error bias gain
        C3,      ///< \f$C_3\f$ Pressure setpoint offset
        B,       ///< \f$B\f$ Frequency bias of the desired power
        Cb,      ///< \f$C_\mathrm{B}\f$ Boiler storage time constant
        Ki,      ///< \f$K_\mathrm{I}\f$ Pressure controller integral gain
        Ti,      ///< \f$T_\mathrm{I}\f$ Pressure controller proportional lead time constant
        Tr,      ///< \f$T_\mathrm{R}\f$ Pressure controller lead time constant
        Tr1,     ///< \f$T_\mathrm{R1}\f$ Pressure controller lag time constant
        Cmax,    ///< \f$C^{\max}\f$ Maximum pressure controller output
        Cmin,    ///< \f$C^{\min}\f$ Minimum pressure controller output
        Td,      ///< \f$T_\mathrm{D}\f$ Fuel transport delay
        Tf,      ///< \f$T_\mathrm{F}\f$ Fuel system time constant
        Tw,      ///< \f$T_\mathrm{W}\f$ Water wall time constant
        Psp,     ///< \f$P_\mathrm{set}\f$ Initial throttle pressure
        Tmw,     ///< \f$T_\mathrm{MW}\f$ Power transducer time constant
        Kl,      ///< \f$K_\mathrm{L}\f$ Load reference feedback gain
        Kmw,     ///< \f$K_\mathrm{MW}\f$ Electrical power feedback gain
        DeltaPe, ///< \f$D_\mathrm{PE}\f$ Pressure error deadband half-width
      };

      /// Buses for the TGOV5 governor model.
      enum class Tgov5Buses : size_t
      {
      };

      /// Signal inputs for the TGOV5 governor model.
      enum class Tgov5SignalInputs : size_t
      {
        speed, ///< Optional high-pressure machine speed deviation signal ID
        freq,  ///< Optional bus frequency, absolute per unit signal ID
        pelec, ///< Optional machine electrical power signal ID
        pref,  ///< Optional active-power reference signal ID
        paux,  ///< Optional auxiliary power input signal ID
      };

      /// Signal outputs for the TGOV5 governor model.
      enum class Tgov5SignalOutputs : size_t
      {
        pmech,   ///< Required high-pressure mechanical power output signal ID
        pmechlp, ///< Optional low-pressure mechanical power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Tgov5MonitorableVariables : size_t
      {
        pmech,     ///< High-pressure mechanical power output (system base)
        pmechlp,   ///< Low-pressure mechanical power output (system base)
        valve,     ///< Valve position (component base)
        reference, ///< Load reference (component base)
        drum,      ///< Drum pressure
        steamflow, ///< Steam flow (component base)
      };

      /// Initial values for the TGOV5 governor model.
      enum class Tgov5InitialValues : size_t
      {
        pmech,   ///< High-pressure mechanical power output
        pmechlp, ///< Low-pressure mechanical power output
        speed,   ///< High-pressure machine speed deviation
        freq,    ///< Bus frequency, absolute per unit
        pelec,   ///< Machine electrical power
        paux,    ///< Auxiliary power input
        pref,    ///< Active-power reference
      };

      /**
       * @brief Model data for TGOV5: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Tgov5
       */
      template <typename real_type, typename index_type>
      using Tgov5Data =
          ComponentData<real_type,
                        index_type,
                        Tgov5Parameters,
                        Tgov5Buses,
                        Tgov5SignalInputs,
                        Tgov5SignalOutputs,
                        Tgov5MonitorableVariables,
                        Tgov5InitialValues>;

      /// Type of the manifest of the TGOV5 data
      using Tgov5Manifest = ComponentManifest<Tgov5Parameters,
                                              Tgov5Buses,
                                              Tgov5SignalInputs,
                                              Tgov5SignalOutputs,
                                              Tgov5MonitorableVariables,
                                              Tgov5InitialValues>;

      /// Units, symbols and descriptions of the TGOV5 data
      inline constexpr Tgov5Manifest TGOV5_MANIFEST{
          .class_name     = "Tgov5",
          .description    = "IEEE type 1 steam turbine-governor model with boiler controls and two shaft outputs",
          .parameters     = {{
              {Tgov5Parameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {Tgov5Parameters::K, "p.u.", "K", "Governor gain, reciprocal of droop"},
              {Tgov5Parameters::T1, "s", "T_1", "Governor lag time constant"},
              {Tgov5Parameters::T2, "s", "T_2", "Governor lead time constant"},
              {Tgov5Parameters::T3, "s", "T_3", "Valve positioner time constant"},
              {Tgov5Parameters::Uo, "p.u./s", "U_\\mathrm{o}", "Maximum valve opening velocity"},
              {Tgov5Parameters::Uc, "p.u./s", "U_\\mathrm{c}", "Maximum valve closing velocity"},
              {Tgov5Parameters::Vmax, "p.u.", "V^{\\max}", "Maximum valve position"},
              {Tgov5Parameters::Vmin, "p.u.", "V^{\\min}", "Minimum valve position"},
              {Tgov5Parameters::T4, "s", "T_4", "Steam bowl time constant"},
              {Tgov5Parameters::K1, "p.u.", "K_1", "High-pressure power fraction of the steam bowl"},
              {Tgov5Parameters::K2, "p.u.", "K_2", "Low-pressure power fraction of the steam bowl"},
              {Tgov5Parameters::T5, "s", "T_5", "Reheater time constant"},
              {Tgov5Parameters::K3, "p.u.", "K_3", "High-pressure power fraction of the reheater"},
              {Tgov5Parameters::K4, "p.u.", "K_4", "Low-pressure power fraction of the reheater"},
              {Tgov5Parameters::T6, "s", "T_6", "Crossover time constant"},
              {Tgov5Parameters::K5, "p.u.", "K_5", "High-pressure power fraction of the crossover"},
              {Tgov5Parameters::K6, "p.u.", "K_6", "Low-pressure power fraction of the crossover"},
              {Tgov5Parameters::T7, "s", "T_7", "Double reheat time constant"},
              {Tgov5Parameters::K7, "p.u.", "K_7", "High-pressure power fraction of the double reheat"},
              {Tgov5Parameters::K8, "p.u.", "K_8", "Low-pressure power fraction of the double reheat"},
              {Tgov5Parameters::K9, "p.u.", "K_9", "Pressure drop gain of the drum pressure"},
              {Tgov5Parameters::K10, "p.u.", "K_{10}", "Fuel feedforward gain of the steam flow"},
              {Tgov5Parameters::K11, "p.u.", "K_{11}", "Fuel feedforward gain of the desired power"},
              {Tgov5Parameters::K12, "p.u.", "K_{12}", "Pressure error bias gain of the load reference"},
              {Tgov5Parameters::K13, "p.u.", "K_{13}", "Pressure setpoint gain of the power demand"},
              {Tgov5Parameters::K14, "p.u./s", "K_{14}", "Load reference integrator gain"},
              {Tgov5Parameters::Rmax, "p.u./s", "R^{\\max}", "Maximum load reference rate"},
              {Tgov5Parameters::Rmin, "p.u./s", "R^{\\min}", "Minimum load reference rate"},
              {Tgov5Parameters::Lmax, "p.u.", "L^{\\max}", "Maximum load reference"},
              {Tgov5Parameters::Lmin, "p.u.", "L^{\\min}", "Minimum load reference"},
              {Tgov5Parameters::C1, "p.u.", "C_1", "Pressure drop coefficient"},
              {Tgov5Parameters::C2, "p.u.", "C_2", "Pressure error bias gain"},
              {Tgov5Parameters::C3, "p.u.", "C_3", "Pressure setpoint offset"},
              {Tgov5Parameters::B, "p.u.", "B", "Frequency bias of the desired power"},
              {Tgov5Parameters::Cb, "s", "C_\\mathrm{B}", "Boiler storage time constant"},
              {Tgov5Parameters::Ki, "1/s", "K_\\mathrm{I}", "Pressure controller integral gain"},
              {Tgov5Parameters::Ti, "s", "T_\\mathrm{I}", "Pressure controller proportional lead time constant"},
              {Tgov5Parameters::Tr, "s", "T_\\mathrm{R}", "Pressure controller lead time constant"},
              {Tgov5Parameters::Tr1, "s", "T_\\mathrm{R1}", "Pressure controller lag time constant"},
              {Tgov5Parameters::Cmax, "p.u.", "C^{\\max}", "Maximum pressure controller output"},
              {Tgov5Parameters::Cmin, "p.u.", "C^{\\min}", "Minimum pressure controller output"},
              {Tgov5Parameters::Td, "s", "T_\\mathrm{D}", "Fuel transport delay"},
              {Tgov5Parameters::Tf, "s", "T_\\mathrm{F}", "Fuel system time constant"},
              {Tgov5Parameters::Tw, "s", "T_\\mathrm{W}", "Water wall time constant"},
              {Tgov5Parameters::Psp, "p.u.", "P_\\mathrm{set}", "Initial throttle pressure"},
              {Tgov5Parameters::Tmw, "s", "T_\\mathrm{MW}", "Power transducer time constant"},
              {Tgov5Parameters::Kl, "p.u.", "K_\\mathrm{L}", "Load reference feedback gain"},
              {Tgov5Parameters::Kmw, "p.u.", "K_\\mathrm{MW}", "Electrical power feedback gain"},
              {Tgov5Parameters::DeltaPe, "p.u.", "D_\\mathrm{PE}", "Pressure error deadband half-width"},
          }},
          .buses          = {},
          .inputs         = {{
              {Tgov5SignalInputs::speed, "High-pressure machine speed deviation"},
              {Tgov5SignalInputs::freq, "Bus frequency, absolute per unit"},
              {Tgov5SignalInputs::pelec, "Machine electrical power, system base"},
              {Tgov5SignalInputs::pref, "Active-power reference, system base"},
              {Tgov5SignalInputs::paux, "Auxiliary power input, system base"},
          }},
          .outputs        = {{
              {Tgov5SignalOutputs::pmech, "High-pressure mechanical power output"},
              {Tgov5SignalOutputs::pmechlp, "Low-pressure mechanical power output"},
          }},
          .monitors       = {{
              {Tgov5MonitorableVariables::pmech, "p.u.", "High-pressure mechanical power output, system base"},
              {Tgov5MonitorableVariables::pmechlp, "p.u.", "Low-pressure mechanical power output, system base"},
              {Tgov5MonitorableVariables::valve, "p.u.", "Valve position, component base"},
              {Tgov5MonitorableVariables::reference, "p.u.", "Load reference, component base"},
              {Tgov5MonitorableVariables::drum, "p.u.", "Drum pressure"},
              {Tgov5MonitorableVariables::steamflow, "p.u.", "Steam flow, component base"},
          }},
          .initial_values = {{
              {Tgov5InitialValues::pmech, "p.u.", "High-pressure mechanical power output"},
              {Tgov5InitialValues::pmechlp, "p.u.", "Low-pressure mechanical power output"},
              {Tgov5InitialValues::speed, "p.u.", "High-pressure machine speed deviation"},
              {Tgov5InitialValues::freq, "p.u.", "Bus frequency, absolute per unit"},
              {Tgov5InitialValues::pelec, "p.u.", "Machine electrical power"},
              {Tgov5InitialValues::paux, "p.u.", "Auxiliary power input"},
              {Tgov5InitialValues::pref, "p.u.", "Active-power reference"},
          }},
      };

      static_assert(TGOV5_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
