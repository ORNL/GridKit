/**
 * @file Ex2000Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the EX2000 exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the EX2000 exciter model.
      enum class Ex2000Parameters : size_t
      {
        mva,      ///< \f$S^\mathrm{rate}\f$ Machine power base
        FCL,      ///< \f$s_\mathrm{fcl}\f$ Field-current limiter flag
        MinGate2, ///< \f$s_\mathrm{vhz}\f$ Volts-per-hertz gate flag
        Kpr,      ///< \f$K_\mathrm{PR}\f$ Voltage-regulator proportional gain
        Kir,      ///< \f$K_\mathrm{IR}\f$ Voltage-regulator integral gain
        Vrmax,    ///< \f$V_\mathrm{PI}^{\max}\f$ Maximum voltage-regulator output
        Vrmin,    ///< \f$V_\mathrm{PI}^{\min}\f$ Minimum voltage-regulator output
        Kpa,      ///< \f$K_\mathrm{PA}\f$ Amplifier proportional gain
        Kia,      ///< \f$K_\mathrm{IA}\f$ Amplifier integral gain
        VaMax,    ///< \f$V_A^{\max}\f$ Maximum amplifier output
        VaMin,    ///< \f$V_A^{\min}\f$ Minimum amplifier output
        Kp,       ///< \f$K_P\f$ Potential source gain
        Kl,       ///< \f$K_L\f$ Exciter field-voltage lower-limit gain
        Te,       ///< \f$T_E\f$ Exciter time constant
        Vfemax,   ///< \f$V_\mathrm{FE}^{\max}\f$ Maximum exciter field-current feedback
        Ke,       ///< \f$K_E\f$ Exciter field resistance constant
        Kc,       ///< \f$K_C\f$ Rectifier loading factor
        Kd,       ///< \f$K_D\f$ Demagnetizing factor
        KF1,      ///< \f$K_\mathrm{F1}\f$ Field-voltage feedback gain
        KF2,      ///< \f$K_\mathrm{F2}\f$ Exciter field-current feedback gain
        E1,       ///< \f$E_1\f$ First saturation voltage point
        SE1,      ///< \f$S_E(E_1)\f$ Saturation coefficient at E1
        E2,       ///< \f$E_2\f$ Second saturation voltage point
        SE2,      ///< \f$S_E(E_2)\f$ Saturation coefficient at E2
        Kvhz,     ///< \f$K_\mathrm{VHZ}\f$ Volts-per-hertz gain
        Krcc,     ///< \f$K_\mathrm{RCC}\f$ Reactive-current compensation gain
        Tr,       ///< \f$T_R\f$ Voltage transducer time constant
        Vemin,    ///< \f$V_E^{\min}\f$ Minimum alternator voltage
        Reflimp,  ///< \f$V_\mathrm{RL}^{\max}\f$ Maximum voltage reference
      };

      /// Buses for the EX2000 exciter model.
      enum class Ex2000Buses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the EX2000 exciter model.
      enum class Ex2000SignalInputs : size_t
      {
        ifd,  ///< Optional machine field current signal ID
        ir,   ///< Optional machine terminal current, real component signal ID
        ii,   ///< Optional machine terminal current, imaginary component signal ID
        freq, ///< Optional bus frequency, absolute per unit signal ID
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional stabilizer input signal signal ID
        vuel, ///< Optional under-excitation limiter input signal ID
        voel, ///< Optional over-excitation limiter input signal ID
      };

      /// Signal outputs for the EX2000 exciter model.
      enum class Ex2000SignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Ex2000MonitorableVariables : size_t
      {
        efd,   ///< Field-voltage output
        ve,    ///< Alternator voltage behind commutation
        va,    ///< Amplifier output
        vr,    ///< Exciter field voltage
        vfe,   ///< Exciter field-current feedback
        vrefl, ///< Limited voltage reference
      };

      /// Initial values for the EX2000 exciter model.
      enum class Ex2000InitialValues : size_t
      {
        efd,  ///< Field-voltage output
        ifd,  ///< Machine field current
        ir,   ///< Machine terminal current, real component
        ii,   ///< Machine terminal current, imaginary component
        freq, ///< Bus frequency, absolute per unit
        vs,   ///< Stabilizer input signal
        vuel, ///< Under-excitation limiter input
        voel, ///< Over-excitation limiter input
        vref, ///< Voltage-control reference
        ve,   ///< Alternator voltage behind commutation
      };

      /**
       * @brief Model data for EX2000: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Ex2000
       */
      template <typename real_type, typename index_type>
      using Ex2000Data =
          ComponentData<real_type,
                        index_type,
                        Ex2000Parameters,
                        Ex2000Buses,
                        Ex2000SignalInputs,
                        Ex2000SignalOutputs,
                        Ex2000MonitorableVariables,
                        Ex2000InitialValues>;

      /// Type of the manifest of the EX2000 data
      using Ex2000Manifest = ComponentManifest<Ex2000Parameters,
                                               Ex2000Buses,
                                               Ex2000SignalInputs,
                                               Ex2000SignalOutputs,
                                               Ex2000MonitorableVariables,
                                               Ex2000InitialValues>;

      /// Units, symbols and descriptions of the EX2000 data
      inline constexpr Ex2000Manifest EX2000_MANIFEST{
          .class_name     = "Ex2000",
          .description    = "GE EX2000 alternator-rectifier excitation-system model with cascaded PI regulators",
          .parameters     = {{
              {Ex2000Parameters::mva, "MVA", "S^\\mathrm{rate}", "Machine power base"},
              {Ex2000Parameters::FCL, "boolean", "s_\\mathrm{fcl}", "Field-current limiter flag"},
              {Ex2000Parameters::MinGate2, "boolean", "s_\\mathrm{vhz}", "Volts-per-hertz gate flag"},
              {Ex2000Parameters::Kpr, "p.u.", "K_\\mathrm{PR}", "Voltage-regulator proportional gain"},
              {Ex2000Parameters::Kir, "p.u./s", "K_\\mathrm{IR}", "Voltage-regulator integral gain"},
              {Ex2000Parameters::Vrmax, "p.u.", "V_\\mathrm{PI}^{\\max}", "Maximum voltage-regulator output"},
              {Ex2000Parameters::Vrmin, "p.u.", "V_\\mathrm{PI}^{\\min}", "Minimum voltage-regulator output"},
              {Ex2000Parameters::Kpa, "p.u.", "K_\\mathrm{PA}", "Amplifier proportional gain"},
              {Ex2000Parameters::Kia, "p.u./s", "K_\\mathrm{IA}", "Amplifier integral gain"},
              {Ex2000Parameters::VaMax, "p.u.", "V_A^{\\max}", "Maximum amplifier output"},
              {Ex2000Parameters::VaMin, "p.u.", "V_A^{\\min}", "Minimum amplifier output"},
              {Ex2000Parameters::Kp, "p.u.", "K_P", "Potential source gain"},
              {Ex2000Parameters::Kl, "p.u.", "K_L", "Exciter field-voltage lower-limit gain"},
              {Ex2000Parameters::Te, "s", "T_E", "Exciter time constant"},
              {Ex2000Parameters::Vfemax, "p.u.", "V_\\mathrm{FE}^{\\max}", "Maximum exciter field-current feedback"},
              {Ex2000Parameters::Ke, "p.u.", "K_E", "Exciter field resistance constant"},
              {Ex2000Parameters::Kc, "p.u.", "K_C", "Rectifier loading factor"},
              {Ex2000Parameters::Kd, "p.u.", "K_D", "Demagnetizing factor"},
              {Ex2000Parameters::KF1, "p.u.", "K_\\mathrm{F1}", "Field-voltage feedback gain"},
              {Ex2000Parameters::KF2, "p.u.", "K_\\mathrm{F2}", "Exciter field-current feedback gain"},
              {Ex2000Parameters::E1, "p.u.", "E_1", "First saturation voltage point"},
              {Ex2000Parameters::SE1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
              {Ex2000Parameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
              {Ex2000Parameters::SE2, "p.u.", "S_E(E_2)", "Saturation coefficient at E2"},
              {Ex2000Parameters::Kvhz, "p.u.", "K_\\mathrm{VHZ}", "Volts-per-hertz gain"},
              {Ex2000Parameters::Krcc, "p.u.", "K_\\mathrm{RCC}", "Reactive-current compensation gain"},
              {Ex2000Parameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Ex2000Parameters::Vemin, "p.u.", "V_E^{\\min}", "Minimum alternator voltage"},
              {Ex2000Parameters::Reflimp, "p.u.", "V_\\mathrm{RL}^{\\max}", "Maximum voltage reference"},
          }},
          .buses          = {{
              {Ex2000Buses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Ex2000SignalInputs::ifd, "Machine field current"},
              {Ex2000SignalInputs::ir, "Machine terminal current, real component, system base"},
              {Ex2000SignalInputs::ii, "Machine terminal current, imaginary component, system base"},
              {Ex2000SignalInputs::freq, "Bus frequency, absolute per unit"},
              {Ex2000SignalInputs::vref, "Voltage-control reference"},
              {Ex2000SignalInputs::vs, "Stabilizer input signal"},
              {Ex2000SignalInputs::vuel, "Under-excitation limiter input"},
              {Ex2000SignalInputs::voel, "Over-excitation limiter input"},
          }},
          .outputs        = {{
              {Ex2000SignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Ex2000MonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Ex2000MonitorableVariables::ve, "p.u.", "Alternator voltage behind commutation"},
              {Ex2000MonitorableVariables::va, "p.u.", "Amplifier output"},
              {Ex2000MonitorableVariables::vr, "p.u.", "Exciter field voltage"},
              {Ex2000MonitorableVariables::vfe, "p.u.", "Exciter field-current feedback"},
              {Ex2000MonitorableVariables::vrefl, "p.u.", "Limited voltage reference"},
          }},
          .initial_values = {{
              {Ex2000InitialValues::efd, "p.u.", "Field-voltage output"},
              {Ex2000InitialValues::ifd, "p.u.", "Machine field current"},
              {Ex2000InitialValues::ir, "p.u.", "Machine terminal current, real component"},
              {Ex2000InitialValues::ii, "p.u.", "Machine terminal current, imaginary component"},
              {Ex2000InitialValues::freq, "p.u.", "Bus frequency, absolute per unit"},
              {Ex2000InitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Ex2000InitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {Ex2000InitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {Ex2000InitialValues::vref, "p.u.", "Voltage-control reference"},
              {Ex2000InitialValues::ve, "p.u.", "Alternator voltage behind commutation"},
          }},
      };

      static_assert(EX2000_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
