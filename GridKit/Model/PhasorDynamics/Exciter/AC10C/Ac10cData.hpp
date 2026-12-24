/**
 * @file Ac10cData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the AC10C exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the AC10C exciter model.
      enum class Ac10cParameters : size_t
      {
        mva,    ///< \f$S^\mathrm{rate}\f$ Machine power base
        OEL,    ///< \f$I_\mathrm{oel}\f$ Over-excitation limiter input location
        UEL,    ///< \f$I_\mathrm{uel}\f$ Under-excitation limiter input location
        VOS,    ///< \f$I_\mathrm{vos}\f$ Stabilizer input location
        SCL,    ///< \f$I_\mathrm{scl}\f$ Stator-current limiter input location
        Tr,     ///< \f$T_R\f$ Voltage transducer time constant
        Kr,     ///< \f$K_R\f$ Regulator gain
        TB1,    ///< \f$T_{B1}\f$ Regulator lag time constant 1
        TC1,    ///< \f$T_{C1}\f$ Regulator lead time constant 1
        TB2,    ///< \f$T_{B2}\f$ Regulator lag time constant 2
        TC2,    ///< \f$T_{C2}\f$ Regulator lead time constant 2
        TUB1,   ///< \f$T_{UB1}\f$ Under-excitation lag time constant 1
        TUC1,   ///< \f$T_{UC1}\f$ Under-excitation lead time constant 1
        TUB2,   ///< \f$T_{UB2}\f$ Under-excitation lag time constant 2
        TUC2,   ///< \f$T_{UC2}\f$ Under-excitation lead time constant 2
        TOB1,   ///< \f$T_{OB1}\f$ Over-excitation lag time constant 1
        TOC1,   ///< \f$T_{OC1}\f$ Over-excitation lead time constant 1
        TOB2,   ///< \f$T_{OB2}\f$ Over-excitation lag time constant 2
        TOC2,   ///< \f$T_{OC2}\f$ Over-excitation lead time constant 2
        VRmax,  ///< \f$V_R^{\max}\f$ Maximum regulator output
        VRmin,  ///< \f$V_R^{\min}\f$ Minimum regulator output
        VRSmax, ///< \f$V_\mathrm{RS}^{\max}\f$ Maximum stabilizer path output
        VRSmin, ///< \f$V_\mathrm{RS}^{\min}\f$ Minimum stabilizer path output
        TE,     ///< \f$T_E\f$ Exciter time constant
        KC,     ///< \f$K_C\f$ Rectifier loading factor
        Kd,     ///< \f$K_D\f$ Demagnetizing factor
        Ke,     ///< \f$K_E\f$ Exciter field resistance constant
        Vfemax, ///< \f$V_\mathrm{FE}^{\max}\f$ Maximum exciter field-current feedback
        E1,     ///< \f$E_1\f$ First saturation voltage point
        SE1,    ///< \f$S_E(E_1)\f$ Saturation coefficient at E1
        E2,     ///< \f$E_2\f$ Second saturation voltage point
        SE2,    ///< \f$S_E(E_2)\f$ Saturation coefficient at E2
        SW1,    ///< \f$S_\mathrm{W1}\f$ Power source selector
        Kp,     ///< \f$K_P\f$ Potential source gain
        ThetaP, ///< \f$\theta_P\f$ Potential source phase angle
        KI,     ///< \f$K_I\f$ Current gain of the first source
        XL,     ///< \f$X_L\f$ Potential source reactance
        KC1,    ///< \f$K_\mathrm{C1}\f$ Potential source rectifier loading factor
        VbMax1, ///< \f$V_\mathrm{B1}^{\max}\f$ Maximum rectified voltage of the first source
        KI2,    ///< \f$K_\mathrm{I2}\f$ Current gain of the second source
        KC2,    ///< \f$K_\mathrm{C2}\f$ Current source rectifier loading factor
        VbMax2, ///< \f$V_\mathrm{B2}^{\max}\f$ Maximum rectified voltage of the second source
        SWEXC,  ///< \f$S_\mathrm{EXC}\f$ Current control feedback selector
        TEXC,   ///< \f$T_\mathrm{EXC}\f$ Current control feedback time constant
        KEXC,   ///< \f$K_\mathrm{EXC}\f$ Current control feedback gain
        KCR,    ///< \f$K_\mathrm{CR}\f$ Current control gain
        Tf1,    ///< \f$T_{F1}\f$ Current control lead time constant
        Tf2,    ///< \f$T_{F2}\f$ Current control lag time constant
        KVFE,   ///< \f$K_\mathrm{VFE}\f$ Exciter field-current limiter feedback gain
        KLIM,   ///< \f$K_\mathrm{LIM}\f$ Exciter field-current limiter gain
        Vfelim, ///< \f$V_\mathrm{FELIM}\f$ Exciter field-current limiter reference
        Vemin,  ///< \f$V_E^{\min}\f$ Minimum alternator voltage
        Spdmlt, ///< \f$s_\mathrm{spd}\f$ Speed-multiplier flag
      };

      /// Buses for the AC10C exciter model.
      enum class Ac10cBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the AC10C exciter model.
      enum class Ac10cSignalInputs : size_t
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

      /// Signal outputs for the AC10C exciter model.
      enum class Ac10cSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Ac10cMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        ve,  ///< Alternator voltage behind commutation
        efe, ///< Exciter field voltage
        vfe, ///< Exciter field-current feedback
        vr,  ///< Regulator output
        vr1, ///< Current control input
        vr2, ///< Current control output
        vb1, ///< Rectified voltage of the first source
        vb2, ///< Rectified voltage of the second source
      };

      /// Initial values for the AC10C exciter model.
      enum class Ac10cInitialValues : size_t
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
       * @brief Model data for AC10C: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Ac10c
       */
      template <typename real_type, typename index_type>
      using Ac10cData =
          ComponentData<real_type,
                        index_type,
                        Ac10cParameters,
                        Ac10cBuses,
                        Ac10cSignalInputs,
                        Ac10cSignalOutputs,
                        Ac10cMonitorableVariables,
                        Ac10cInitialValues>;

      /// Type of the manifest of the AC10C data
      using Ac10cManifest = ComponentManifest<Ac10cParameters,
                                              Ac10cBuses,
                                              Ac10cSignalInputs,
                                              Ac10cSignalOutputs,
                                              Ac10cMonitorableVariables,
                                              Ac10cInitialValues>;

      /// Units, symbols and descriptions of the AC10C data
      inline constexpr Ac10cManifest AC10C_MANIFEST{
          .class_name     = "Ac10c",
          .description    = "IEEE AC10C alternator-rectifier excitation-system model with limiter-dependent lead-lag paths, field-current control, and two power sources",
          .parameters     = {{
              {Ac10cParameters::mva, "MVA", "S^\\mathrm{rate}", "Machine power base"},
              {Ac10cParameters::OEL, "integer", "I_\\mathrm{oel}", "Over-excitation limiter input location"},
              {Ac10cParameters::UEL, "integer", "I_\\mathrm{uel}", "Under-excitation limiter input location"},
              {Ac10cParameters::VOS, "integer", "I_\\mathrm{vos}", "Stabilizer input location"},
              {Ac10cParameters::SCL, "integer", "I_\\mathrm{scl}", "Stator-current limiter input location"},
              {Ac10cParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Ac10cParameters::Kr, "p.u.", "K_R", "Regulator gain"},
              {Ac10cParameters::TB1, "s", "T_{B1}", "Regulator lag time constant 1"},
              {Ac10cParameters::TC1, "s", "T_{C1}", "Regulator lead time constant 1"},
              {Ac10cParameters::TB2, "s", "T_{B2}", "Regulator lag time constant 2"},
              {Ac10cParameters::TC2, "s", "T_{C2}", "Regulator lead time constant 2"},
              {Ac10cParameters::TUB1, "s", "T_{UB1}", "Under-excitation lag time constant 1"},
              {Ac10cParameters::TUC1, "s", "T_{UC1}", "Under-excitation lead time constant 1"},
              {Ac10cParameters::TUB2, "s", "T_{UB2}", "Under-excitation lag time constant 2"},
              {Ac10cParameters::TUC2, "s", "T_{UC2}", "Under-excitation lead time constant 2"},
              {Ac10cParameters::TOB1, "s", "T_{OB1}", "Over-excitation lag time constant 1"},
              {Ac10cParameters::TOC1, "s", "T_{OC1}", "Over-excitation lead time constant 1"},
              {Ac10cParameters::TOB2, "s", "T_{OB2}", "Over-excitation lag time constant 2"},
              {Ac10cParameters::TOC2, "s", "T_{OC2}", "Over-excitation lead time constant 2"},
              {Ac10cParameters::VRmax, "p.u.", "V_R^{\\max}", "Maximum regulator output"},
              {Ac10cParameters::VRmin, "p.u.", "V_R^{\\min}", "Minimum regulator output"},
              {Ac10cParameters::VRSmax, "p.u.", "V_\\mathrm{RS}^{\\max}", "Maximum stabilizer path output"},
              {Ac10cParameters::VRSmin, "p.u.", "V_\\mathrm{RS}^{\\min}", "Minimum stabilizer path output"},
              {Ac10cParameters::TE, "s", "T_E", "Exciter time constant"},
              {Ac10cParameters::KC, "p.u.", "K_C", "Rectifier loading factor"},
              {Ac10cParameters::Kd, "p.u.", "K_D", "Demagnetizing factor"},
              {Ac10cParameters::Ke, "p.u.", "K_E", "Exciter field resistance constant"},
              {Ac10cParameters::Vfemax, "p.u.", "V_\\mathrm{FE}^{\\max}", "Maximum exciter field-current feedback"},
              {Ac10cParameters::E1, "p.u.", "E_1", "First saturation voltage point"},
              {Ac10cParameters::SE1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
              {Ac10cParameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
              {Ac10cParameters::SE2, "p.u.", "S_E(E_2)", "Saturation coefficient at E2"},
              {Ac10cParameters::SW1, "integer", "S_\\mathrm{W1}", "Power source selector"},
              {Ac10cParameters::Kp, "p.u.", "K_P", "Potential source gain"},
              {Ac10cParameters::ThetaP, "deg", "\\theta_P", "Potential source phase angle"},
              {Ac10cParameters::KI, "p.u.", "K_I", "Current gain of the first source"},
              {Ac10cParameters::XL, "p.u.", "X_L", "Potential source reactance"},
              {Ac10cParameters::KC1, "p.u.", "K_\\mathrm{C1}", "Potential source rectifier loading factor"},
              {Ac10cParameters::VbMax1, "p.u.", "V_\\mathrm{B1}^{\\max}", "Maximum rectified voltage of the first source"},
              {Ac10cParameters::KI2, "p.u.", "K_\\mathrm{I2}", "Current gain of the second source"},
              {Ac10cParameters::KC2, "p.u.", "K_\\mathrm{C2}", "Current source rectifier loading factor"},
              {Ac10cParameters::VbMax2, "p.u.", "V_\\mathrm{B2}^{\\max}", "Maximum rectified voltage of the second source"},
              {Ac10cParameters::SWEXC, "integer", "S_\\mathrm{EXC}", "Current control feedback selector"},
              {Ac10cParameters::TEXC, "s", "T_\\mathrm{EXC}", "Current control feedback time constant"},
              {Ac10cParameters::KEXC, "p.u.", "K_\\mathrm{EXC}", "Current control feedback gain"},
              {Ac10cParameters::KCR, "p.u.", "K_\\mathrm{CR}", "Current control gain"},
              {Ac10cParameters::Tf1, "s", "T_{F1}", "Current control lead time constant"},
              {Ac10cParameters::Tf2, "s", "T_{F2}", "Current control lag time constant"},
              {Ac10cParameters::KVFE, "p.u.", "K_\\mathrm{VFE}", "Exciter field-current limiter feedback gain"},
              {Ac10cParameters::KLIM, "p.u.", "K_\\mathrm{LIM}", "Exciter field-current limiter gain"},
              {Ac10cParameters::Vfelim, "p.u.", "V_\\mathrm{FELIM}", "Exciter field-current limiter reference"},
              {Ac10cParameters::Vemin, "p.u.", "V_E^{\\min}", "Minimum alternator voltage"},
              {Ac10cParameters::Spdmlt, "boolean", "s_\\mathrm{spd}", "Speed-multiplier flag"},
          }},
          .buses          = {{
              {Ac10cBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Ac10cSignalInputs::speed, "Machine speed deviation"},
              {Ac10cSignalInputs::ifd, "Machine field current"},
              {Ac10cSignalInputs::ir, "Machine terminal current, real component, system base"},
              {Ac10cSignalInputs::ii, "Machine terminal current, imaginary component, system base"},
              {Ac10cSignalInputs::vref, "Voltage-control reference"},
              {Ac10cSignalInputs::vs, "Stabilizer input signal"},
              {Ac10cSignalInputs::vuel, "Under-excitation limiter input"},
              {Ac10cSignalInputs::voel, "Over-excitation limiter input"},
              {Ac10cSignalInputs::vscl, "Stator-current limiter summation input"},
              {Ac10cSignalInputs::vscluel, "Stator-current limiter under-excitation gate input"},
              {Ac10cSignalInputs::vscloel, "Stator-current limiter over-excitation gate input"},
          }},
          .outputs        = {{
              {Ac10cSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Ac10cMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Ac10cMonitorableVariables::ve, "p.u.", "Alternator voltage behind commutation"},
              {Ac10cMonitorableVariables::efe, "p.u.", "Exciter field voltage"},
              {Ac10cMonitorableVariables::vfe, "p.u.", "Exciter field-current feedback"},
              {Ac10cMonitorableVariables::vr, "p.u.", "Regulator output"},
              {Ac10cMonitorableVariables::vr1, "p.u.", "Current control input"},
              {Ac10cMonitorableVariables::vr2, "p.u.", "Current control output"},
              {Ac10cMonitorableVariables::vb1, "p.u.", "Rectified voltage of the first source"},
              {Ac10cMonitorableVariables::vb2, "p.u.", "Rectified voltage of the second source"},
          }},
          .initial_values = {{
              {Ac10cInitialValues::efd, "p.u.", "Field-voltage output"},
              {Ac10cInitialValues::speed, "p.u.", "Machine speed deviation"},
              {Ac10cInitialValues::ifd, "p.u.", "Machine field current"},
              {Ac10cInitialValues::ir, "p.u.", "Machine terminal current, real component"},
              {Ac10cInitialValues::ii, "p.u.", "Machine terminal current, imaginary component"},
              {Ac10cInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Ac10cInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {Ac10cInitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {Ac10cInitialValues::vscl, "p.u.", "Stator-current limiter summation input"},
              {Ac10cInitialValues::vscluel, "p.u.", "Stator-current limiter under-excitation gate input"},
              {Ac10cInitialValues::vscloel, "p.u.", "Stator-current limiter over-excitation gate input"},
              {Ac10cInitialValues::vref, "p.u.", "Voltage-control reference"},
              {Ac10cInitialValues::ve, "p.u.", "Alternator voltage behind commutation"},
          }},
      };

      static_assert(AC10C_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
