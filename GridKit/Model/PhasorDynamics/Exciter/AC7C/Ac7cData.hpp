/**
 * @file Ac7cData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the AC7C exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the AC7C exciter model.
      enum class Ac7cParameters : size_t
      {
        mva,    ///< \f$S^\mathrm{rate}\f$ Machine power base
        OEL,    ///< \f$I_\mathrm{oel}\f$ Over-excitation limiter input location
        UEL,    ///< \f$I_\mathrm{uel}\f$ Under-excitation limiter input location
        SCL,    ///< \f$I_\mathrm{scl}\f$ Stator-current limiter input location
        VOS,    ///< \f$I_\mathrm{vos}\f$ Stabilizer input location
        SW1,    ///< \f$S_\mathrm{W1}\f$ Power source selector
        SW2,    ///< \f$S_\mathrm{W2}\f$ Field supply selector
        Tr,     ///< \f$T_R\f$ Voltage transducer time constant
        Kpr,    ///< \f$K_\mathrm{PR}\f$ Voltage-regulator proportional gain
        Kir,    ///< \f$K_\mathrm{IR}\f$ Voltage-regulator integral gain
        Kdr,    ///< \f$K_\mathrm{DR}\f$ Voltage-regulator derivative gain
        Tdr,    ///< \f$T_\mathrm{DR}\f$ Voltage-regulator derivative time constant
        Vrmax,  ///< \f$V_R^{\max}\f$ Maximum voltage-regulator output
        Vrmin,  ///< \f$V_R^{\min}\f$ Minimum voltage-regulator output
        Kpa,    ///< \f$K_\mathrm{PA}\f$ Amplifier proportional gain
        Kia,    ///< \f$K_\mathrm{IA}\f$ Amplifier integral gain
        VaMax,  ///< \f$V_A^{\max}\f$ Maximum amplifier output
        VaMin,  ///< \f$V_A^{\min}\f$ Minimum amplifier output
        Kp,     ///< \f$K_P\f$ Potential source gain
        Kl,     ///< \f$K_L\f$ Exciter field-voltage lower-limit gain
        KF1,    ///< \f$K_\mathrm{F1}\f$ Field-voltage feedback gain
        KF2,    ///< \f$K_\mathrm{F2}\f$ Exciter field-current feedback gain
        KF3,    ///< \f$K_\mathrm{F3}\f$ Rate feedback gain
        Tf,     ///< \f$T_F\f$ Rate feedback time constant
        KC,     ///< \f$K_C\f$ Rectifier loading factor
        Kd,     ///< \f$K_D\f$ Demagnetizing factor
        Ke,     ///< \f$K_E\f$ Exciter field resistance constant
        Te,     ///< \f$T_E\f$ Exciter time constant
        Vfemax, ///< \f$V_\mathrm{FE}^{\max}\f$ Maximum exciter field-current feedback
        Vemin,  ///< \f$V_E^{\min}\f$ Minimum alternator voltage
        E1,     ///< \f$E_1\f$ First saturation voltage point
        SE1,    ///< \f$S_E(E_1)\f$ Saturation coefficient at E1
        E2,     ///< \f$E_2\f$ Second saturation voltage point
        SE2,    ///< \f$S_E(E_2)\f$ Saturation coefficient at E2
        Ki,     ///< \f$K_I\f$ Current source gain
        XL,     ///< \f$X_L\f$ Potential source reactance
        ThetaP, ///< \f$\theta_P\f$ Potential source phase angle
        KC1,    ///< \f$K_\mathrm{C1}\f$ Potential source rectifier loading factor
        Vbmax,  ///< \f$V_B^{\max}\f$ Maximum rectified source voltage
        Kr,     ///< \f$K_R\f$ Exciter output voltage supply gain
        Spdmlt, ///< \f$s_\mathrm{spd}\f$ Speed-multiplier flag
      };

      /// Buses for the AC7C exciter model.
      enum class Ac7cBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the AC7C exciter model.
      enum class Ac7cSignalInputs : size_t
      {
        speed,   ///< Optional machine speed deviation signal ID
        ifd,     ///< Optional machine field current signal ID
        ir,      ///< Optional machine terminal current, real component signal ID
        ii,      ///< Optional machine terminal current, imaginary component signal ID
        vref,    ///< Optional voltage-control reference signal ID
        vs,      ///< Optional stabilizer input signal signal ID
        vuel,    ///< Optional under-excitation limiter input signal ID
        voel,    ///< Optional over-excitation limiter input signal ID
        vscl,    ///< Optional stator-current limiter summation input signal ID
        vscluel, ///< Optional stator-current limiter under-excitation gate input signal ID
        vscloel, ///< Optional stator-current limiter over-excitation gate input signal ID
      };

      /// Signal outputs for the AC7C exciter model.
      enum class Ac7cSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Ac7cMonitorableVariables : size_t
      {
        efd,  ///< Field-voltage output
        ve,   ///< Alternator voltage behind commutation
        efe,  ///< Exciter field voltage
        vfe,  ///< Exciter field-current feedback
        vpid, ///< Voltage-regulator output
        va,   ///< Amplifier output
        vb,   ///< Rectified source voltage
      };

      /// Initial values for the AC7C exciter model.
      enum class Ac7cInitialValues : size_t
      {
        efd,     ///< Field-voltage output
        speed,   ///< Machine speed deviation
        ifd,     ///< Machine field current
        ir,      ///< Machine terminal current, real component
        ii,      ///< Machine terminal current, imaginary component
        vs,      ///< Stabilizer input signal
        vuel,    ///< Under-excitation limiter input
        voel,    ///< Over-excitation limiter input
        vscl,    ///< Stator-current limiter summation input
        vscluel, ///< Stator-current limiter under-excitation gate input
        vscloel, ///< Stator-current limiter over-excitation gate input
        vref,    ///< Voltage-control reference
        ve,      ///< Alternator voltage behind commutation
      };

      /**
       * @brief Model data for AC7C: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Ac7c
       */
      template <typename real_type, typename index_type>
      using Ac7cData =
          ComponentData<real_type,
                        index_type,
                        Ac7cParameters,
                        Ac7cBuses,
                        Ac7cSignalInputs,
                        Ac7cSignalOutputs,
                        Ac7cMonitorableVariables,
                        Ac7cInitialValues>;

      /// Type of the manifest of the AC7C data
      using Ac7cManifest = ComponentManifest<Ac7cParameters,
                                             Ac7cBuses,
                                             Ac7cSignalInputs,
                                             Ac7cSignalOutputs,
                                             Ac7cMonitorableVariables,
                                             Ac7cInitialValues>;

      /// Units, symbols and descriptions of the AC7C data
      inline constexpr Ac7cManifest AC7C_MANIFEST{
          .class_name     = "Ac7c",
          .description    = "IEEE AC7C alternator-rectifier excitation-system model with PID and PI regulators and selectable limiter and stabilizer inputs",
          .parameters     = {{
              {Ac7cParameters::mva, "MVA", "S^\\mathrm{rate}", "Machine power base"},
              {Ac7cParameters::OEL, "integer", "I_\\mathrm{oel}", "Over-excitation limiter input location"},
              {Ac7cParameters::UEL, "integer", "I_\\mathrm{uel}", "Under-excitation limiter input location"},
              {Ac7cParameters::SCL, "integer", "I_\\mathrm{scl}", "Stator-current limiter input location"},
              {Ac7cParameters::VOS, "integer", "I_\\mathrm{vos}", "Stabilizer input location"},
              {Ac7cParameters::SW1, "integer", "S_\\mathrm{W1}", "Power source selector"},
              {Ac7cParameters::SW2, "integer", "S_\\mathrm{W2}", "Field supply selector"},
              {Ac7cParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Ac7cParameters::Kpr, "p.u.", "K_\\mathrm{PR}", "Voltage-regulator proportional gain"},
              {Ac7cParameters::Kir, "p.u./s", "K_\\mathrm{IR}", "Voltage-regulator integral gain"},
              {Ac7cParameters::Kdr, "s", "K_\\mathrm{DR}", "Voltage-regulator derivative gain"},
              {Ac7cParameters::Tdr, "s", "T_\\mathrm{DR}", "Voltage-regulator derivative time constant"},
              {Ac7cParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum voltage-regulator output"},
              {Ac7cParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum voltage-regulator output"},
              {Ac7cParameters::Kpa, "p.u.", "K_\\mathrm{PA}", "Amplifier proportional gain"},
              {Ac7cParameters::Kia, "p.u./s", "K_\\mathrm{IA}", "Amplifier integral gain"},
              {Ac7cParameters::VaMax, "p.u.", "V_A^{\\max}", "Maximum amplifier output"},
              {Ac7cParameters::VaMin, "p.u.", "V_A^{\\min}", "Minimum amplifier output"},
              {Ac7cParameters::Kp, "p.u.", "K_P", "Potential source gain"},
              {Ac7cParameters::Kl, "p.u.", "K_L", "Exciter field-voltage lower-limit gain"},
              {Ac7cParameters::KF1, "p.u.", "K_\\mathrm{F1}", "Field-voltage feedback gain"},
              {Ac7cParameters::KF2, "p.u.", "K_\\mathrm{F2}", "Exciter field-current feedback gain"},
              {Ac7cParameters::KF3, "p.u.", "K_\\mathrm{F3}", "Rate feedback gain"},
              {Ac7cParameters::Tf, "s", "T_F", "Rate feedback time constant"},
              {Ac7cParameters::KC, "p.u.", "K_C", "Rectifier loading factor"},
              {Ac7cParameters::Kd, "p.u.", "K_D", "Demagnetizing factor"},
              {Ac7cParameters::Ke, "p.u.", "K_E", "Exciter field resistance constant"},
              {Ac7cParameters::Te, "s", "T_E", "Exciter time constant"},
              {Ac7cParameters::Vfemax, "p.u.", "V_\\mathrm{FE}^{\\max}", "Maximum exciter field-current feedback"},
              {Ac7cParameters::Vemin, "p.u.", "V_E^{\\min}", "Minimum alternator voltage"},
              {Ac7cParameters::E1, "p.u.", "E_1", "First saturation voltage point"},
              {Ac7cParameters::SE1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
              {Ac7cParameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
              {Ac7cParameters::SE2, "p.u.", "S_E(E_2)", "Saturation coefficient at E2"},
              {Ac7cParameters::Ki, "p.u.", "K_I", "Current source gain"},
              {Ac7cParameters::XL, "p.u.", "X_L", "Potential source reactance"},
              {Ac7cParameters::ThetaP, "deg", "\\theta_P", "Potential source phase angle"},
              {Ac7cParameters::KC1, "p.u.", "K_\\mathrm{C1}", "Potential source rectifier loading factor"},
              {Ac7cParameters::Vbmax, "p.u.", "V_B^{\\max}", "Maximum rectified source voltage"},
              {Ac7cParameters::Kr, "p.u.", "K_R", "Exciter output voltage supply gain"},
              {Ac7cParameters::Spdmlt, "boolean", "s_\\mathrm{spd}", "Speed-multiplier flag"},
          }},
          .buses          = {{
              {Ac7cBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Ac7cSignalInputs::speed, "Machine speed deviation"},
              {Ac7cSignalInputs::ifd, "Machine field current"},
              {Ac7cSignalInputs::ir, "Machine terminal current, real component, system base"},
              {Ac7cSignalInputs::ii, "Machine terminal current, imaginary component, system base"},
              {Ac7cSignalInputs::vref, "Voltage-control reference"},
              {Ac7cSignalInputs::vs, "Stabilizer input signal"},
              {Ac7cSignalInputs::vuel, "Under-excitation limiter input"},
              {Ac7cSignalInputs::voel, "Over-excitation limiter input"},
              {Ac7cSignalInputs::vscl, "Stator-current limiter summation input"},
              {Ac7cSignalInputs::vscluel, "Stator-current limiter under-excitation gate input"},
              {Ac7cSignalInputs::vscloel, "Stator-current limiter over-excitation gate input"},
          }},
          .outputs        = {{
              {Ac7cSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Ac7cMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Ac7cMonitorableVariables::ve, "p.u.", "Alternator voltage behind commutation"},
              {Ac7cMonitorableVariables::efe, "p.u.", "Exciter field voltage"},
              {Ac7cMonitorableVariables::vfe, "p.u.", "Exciter field-current feedback"},
              {Ac7cMonitorableVariables::vpid, "p.u.", "Voltage-regulator output"},
              {Ac7cMonitorableVariables::va, "p.u.", "Amplifier output"},
              {Ac7cMonitorableVariables::vb, "p.u.", "Rectified source voltage"},
          }},
          .initial_values = {{
              {Ac7cInitialValues::efd, "p.u.", "Field-voltage output"},
              {Ac7cInitialValues::speed, "p.u.", "Machine speed deviation"},
              {Ac7cInitialValues::ifd, "p.u.", "Machine field current"},
              {Ac7cInitialValues::ir, "p.u.", "Machine terminal current, real component"},
              {Ac7cInitialValues::ii, "p.u.", "Machine terminal current, imaginary component"},
              {Ac7cInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Ac7cInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {Ac7cInitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {Ac7cInitialValues::vscl, "p.u.", "Stator-current limiter summation input"},
              {Ac7cInitialValues::vscluel, "p.u.", "Stator-current limiter under-excitation gate input"},
              {Ac7cInitialValues::vscloel, "p.u.", "Stator-current limiter over-excitation gate input"},
              {Ac7cInitialValues::vref, "p.u.", "Voltage-control reference"},
              {Ac7cInitialValues::ve, "p.u.", "Alternator voltage behind commutation"},
          }},
      };

      static_assert(AC7C_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
