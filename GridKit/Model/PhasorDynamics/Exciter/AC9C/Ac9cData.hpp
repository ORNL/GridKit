/**
 * @file Ac9cData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the AC9C exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the AC9C exciter model.
      enum class Ac9cParameters : size_t
      {
        mva,     ///< \f$S^\mathrm{rate}\f$ Machine power base
        OEL,     ///< \f$I_\mathrm{oel}\f$ Over-excitation limiter input location
        UEL,     ///< \f$I_\mathrm{uel}\f$ Under-excitation limiter input location
        SCL,     ///< \f$I_\mathrm{scl}\f$ Stator-current limiter input location
        SW1,     ///< \f$S_\mathrm{W1}\f$ Power source selector
        Tr,      ///< \f$T_R\f$ Voltage transducer time constant
        Kpr,     ///< \f$K_\mathrm{PR}\f$ Voltage-regulator proportional gain
        Kir,     ///< \f$K_\mathrm{IR}\f$ Voltage-regulator integral gain
        Kdr,     ///< \f$K_\mathrm{DR}\f$ Voltage-regulator derivative gain
        Tdr,     ///< \f$T_\mathrm{DR}\f$ Voltage-regulator derivative time constant
        Vpidmax, ///< \f$V_\mathrm{PID}^{\max}\f$ Maximum PID regulator output
        Vpidmin, ///< \f$V_\mathrm{PID}^{\min}\f$ Minimum PID regulator output
        KPA,     ///< \f$K_\mathrm{PA}\f$ Field-current regulator proportional gain
        KIA,     ///< \f$K_\mathrm{IA}\f$ Field-current regulator integral gain
        VaMax,   ///< \f$V_A^{\max}\f$ Maximum field-current regulator output
        VaMin,   ///< \f$V_A^{\min}\f$ Minimum field-current regulator output
        Ka,      ///< \f$K_A\f$ Amplifier gain
        Ta,      ///< \f$T_A\f$ Amplifier time constant
        Vrmax,   ///< \f$V_R^{\max}\f$ Maximum amplifier output
        Vrmin,   ///< \f$V_R^{\min}\f$ Minimum amplifier output
        KF,      ///< \f$K_F\f$ Exciter field-current feedback gain
        Tf,      ///< \f$T_F\f$ Exciter field-current feedback time constant
        KFW,     ///< \f$K_\mathrm{FW}\f$ Freewheeling voltage gain
        VFWmax,  ///< \f$V_\mathrm{FW}^{\max}\f$ Maximum freewheeling voltage
        VFWmin,  ///< \f$V_\mathrm{FW}^{\min}\f$ Minimum freewheeling voltage
        SCT,     ///< \f$S_\mathrm{CT}\f$ Power stage selector
        KC,      ///< \f$K_C\f$ Rectifier loading factor
        Kd,      ///< \f$K_D\f$ Demagnetizing factor
        Ke,      ///< \f$K_E\f$ Exciter field resistance constant
        Te,      ///< \f$T_E\f$ Exciter time constant
        Vfemax,  ///< \f$V_\mathrm{FE}^{\max}\f$ Maximum exciter field-current feedback
        Vemin,   ///< \f$V_E^{\min}\f$ Minimum alternator voltage
        E1,      ///< \f$E_1\f$ First saturation voltage point
        SE1,     ///< \f$S_E(E_1)\f$ Saturation coefficient at E1
        E2,      ///< \f$E_2\f$ Second saturation voltage point
        SE2,     ///< \f$S_E(E_2)\f$ Saturation coefficient at E2
        KP,      ///< \f$K_P\f$ Potential source gain
        KI1,     ///< \f$K_I\f$ Current gain of the first source
        KI2,     ///< \f$K_\mathrm{I2}\f$ Current gain of the second source
        KC1,     ///< \f$K_\mathrm{C1}\f$ Potential source rectifier loading factor
        KC2,     ///< \f$K_\mathrm{C2}\f$ Current source rectifier loading factor
        XL,      ///< \f$X_L\f$ Potential source reactance
        ThetaP,  ///< \f$\theta_P\f$ Potential source phase angle
        VbMax1,  ///< \f$V_\mathrm{B1}^{\max}\f$ Maximum rectified voltage of the first source
        VbMax2,  ///< \f$V_\mathrm{B2}^{\max}\f$ Maximum rectified voltage of the second source
        Vlim1,   ///< \f$V_\mathrm{lim1}\f$ Upper threshold of the chopper stage
        Vlim2,   ///< \f$V_\mathrm{lim2}\f$ Lower threshold of the chopper stage
        Spdmlt,  ///< \f$s_\mathrm{spd}\f$ Speed-multiplier flag
      };

      /// Buses for the AC9C exciter model.
      enum class Ac9cBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the AC9C exciter model.
      enum class Ac9cSignalInputs : size_t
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

      /// Signal outputs for the AC9C exciter model.
      enum class Ac9cSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Ac9cMonitorableVariables : size_t
      {
        efd,  ///< Field-voltage output
        ve,   ///< Alternator voltage behind commutation
        efe,  ///< Exciter field voltage
        vfe,  ///< Exciter field-current feedback
        vpid, ///< Field-current reference
        vavr, ///< Field-current regulator output
        vr,   ///< Amplifier output
        vb1,  ///< Rectified voltage of the first source
        vb2,  ///< Rectified voltage of the second source
      };

      /// Initial values for the AC9C exciter model.
      enum class Ac9cInitialValues : size_t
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
       * @brief Model data for AC9C: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Ac9c
       */
      template <typename real_type, typename index_type>
      using Ac9cData =
          ComponentData<real_type,
                        index_type,
                        Ac9cParameters,
                        Ac9cBuses,
                        Ac9cSignalInputs,
                        Ac9cSignalOutputs,
                        Ac9cMonitorableVariables,
                        Ac9cInitialValues>;

      /// Type of the manifest of the AC9C data
      using Ac9cManifest = ComponentManifest<Ac9cParameters,
                                             Ac9cBuses,
                                             Ac9cSignalInputs,
                                             Ac9cSignalOutputs,
                                             Ac9cMonitorableVariables,
                                             Ac9cInitialValues>;

      /// Units, symbols and descriptions of the AC9C data
      inline constexpr Ac9cManifest AC9C_MANIFEST{
          .class_name     = "Ac9c",
          .description    = "IEEE AC9C alternator-rectifier excitation-system model with PID and PI regulators, two power sources, and a selectable power stage",
          .parameters     = {{
              {Ac9cParameters::mva, "MVA", "S^\\mathrm{rate}", "Machine power base"},
              {Ac9cParameters::OEL, "integer", "I_\\mathrm{oel}", "Over-excitation limiter input location"},
              {Ac9cParameters::UEL, "integer", "I_\\mathrm{uel}", "Under-excitation limiter input location"},
              {Ac9cParameters::SCL, "integer", "I_\\mathrm{scl}", "Stator-current limiter input location"},
              {Ac9cParameters::SW1, "integer", "S_\\mathrm{W1}", "Power source selector"},
              {Ac9cParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Ac9cParameters::Kpr, "p.u.", "K_\\mathrm{PR}", "Voltage-regulator proportional gain"},
              {Ac9cParameters::Kir, "p.u./s", "K_\\mathrm{IR}", "Voltage-regulator integral gain"},
              {Ac9cParameters::Kdr, "s", "K_\\mathrm{DR}", "Voltage-regulator derivative gain"},
              {Ac9cParameters::Tdr, "s", "T_\\mathrm{DR}", "Voltage-regulator derivative time constant"},
              {Ac9cParameters::Vpidmax, "p.u.", "V_\\mathrm{PID}^{\\max}", "Maximum PID regulator output"},
              {Ac9cParameters::Vpidmin, "p.u.", "V_\\mathrm{PID}^{\\min}", "Minimum PID regulator output"},
              {Ac9cParameters::KPA, "p.u.", "K_\\mathrm{PA}", "Field-current regulator proportional gain"},
              {Ac9cParameters::KIA, "p.u./s", "K_\\mathrm{IA}", "Field-current regulator integral gain"},
              {Ac9cParameters::VaMax, "p.u.", "V_A^{\\max}", "Maximum field-current regulator output"},
              {Ac9cParameters::VaMin, "p.u.", "V_A^{\\min}", "Minimum field-current regulator output"},
              {Ac9cParameters::Ka, "p.u.", "K_A", "Amplifier gain"},
              {Ac9cParameters::Ta, "s", "T_A", "Amplifier time constant"},
              {Ac9cParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum amplifier output"},
              {Ac9cParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum amplifier output"},
              {Ac9cParameters::KF, "p.u.", "K_F", "Exciter field-current feedback gain"},
              {Ac9cParameters::Tf, "s", "T_F", "Exciter field-current feedback time constant"},
              {Ac9cParameters::KFW, "p.u.", "K_\\mathrm{FW}", "Freewheeling voltage gain"},
              {Ac9cParameters::VFWmax, "p.u.", "V_\\mathrm{FW}^{\\max}", "Maximum freewheeling voltage"},
              {Ac9cParameters::VFWmin, "p.u.", "V_\\mathrm{FW}^{\\min}", "Minimum freewheeling voltage"},
              {Ac9cParameters::SCT, "integer", "S_\\mathrm{CT}", "Power stage selector"},
              {Ac9cParameters::KC, "p.u.", "K_C", "Rectifier loading factor"},
              {Ac9cParameters::Kd, "p.u.", "K_D", "Demagnetizing factor"},
              {Ac9cParameters::Ke, "p.u.", "K_E", "Exciter field resistance constant"},
              {Ac9cParameters::Te, "s", "T_E", "Exciter time constant"},
              {Ac9cParameters::Vfemax, "p.u.", "V_\\mathrm{FE}^{\\max}", "Maximum exciter field-current feedback"},
              {Ac9cParameters::Vemin, "p.u.", "V_E^{\\min}", "Minimum alternator voltage"},
              {Ac9cParameters::E1, "p.u.", "E_1", "First saturation voltage point"},
              {Ac9cParameters::SE1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
              {Ac9cParameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
              {Ac9cParameters::SE2, "p.u.", "S_E(E_2)", "Saturation coefficient at E2"},
              {Ac9cParameters::KP, "p.u.", "K_P", "Potential source gain"},
              {Ac9cParameters::KI1, "p.u.", "K_I", "Current gain of the first source"},
              {Ac9cParameters::KI2, "p.u.", "K_\\mathrm{I2}", "Current gain of the second source"},
              {Ac9cParameters::KC1, "p.u.", "K_\\mathrm{C1}", "Potential source rectifier loading factor"},
              {Ac9cParameters::KC2, "p.u.", "K_\\mathrm{C2}", "Current source rectifier loading factor"},
              {Ac9cParameters::XL, "p.u.", "X_L", "Potential source reactance"},
              {Ac9cParameters::ThetaP, "deg", "\\theta_P", "Potential source phase angle"},
              {Ac9cParameters::VbMax1, "p.u.", "V_\\mathrm{B1}^{\\max}", "Maximum rectified voltage of the first source"},
              {Ac9cParameters::VbMax2, "p.u.", "V_\\mathrm{B2}^{\\max}", "Maximum rectified voltage of the second source"},
              {Ac9cParameters::Vlim1, "p.u.", "V_\\mathrm{lim1}", "Upper threshold of the chopper stage"},
              {Ac9cParameters::Vlim2, "p.u.", "V_\\mathrm{lim2}", "Lower threshold of the chopper stage"},
              {Ac9cParameters::Spdmlt, "boolean", "s_\\mathrm{spd}", "Speed-multiplier flag"},
          }},
          .buses          = {{
              {Ac9cBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Ac9cSignalInputs::speed, "Machine speed deviation"},
              {Ac9cSignalInputs::ifd, "Machine field current"},
              {Ac9cSignalInputs::ir, "Machine terminal current, real component, system base"},
              {Ac9cSignalInputs::ii, "Machine terminal current, imaginary component, system base"},
              {Ac9cSignalInputs::vref, "Voltage-control reference"},
              {Ac9cSignalInputs::vs, "Stabilizer input signal"},
              {Ac9cSignalInputs::vuel, "Under-excitation limiter input"},
              {Ac9cSignalInputs::voel, "Over-excitation limiter input"},
              {Ac9cSignalInputs::vscl, "Stator-current limiter summation input"},
              {Ac9cSignalInputs::vscluel, "Stator-current limiter under-excitation gate input"},
              {Ac9cSignalInputs::vscloel, "Stator-current limiter over-excitation gate input"},
          }},
          .outputs        = {{
              {Ac9cSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Ac9cMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Ac9cMonitorableVariables::ve, "p.u.", "Alternator voltage behind commutation"},
              {Ac9cMonitorableVariables::efe, "p.u.", "Exciter field voltage"},
              {Ac9cMonitorableVariables::vfe, "p.u.", "Exciter field-current feedback"},
              {Ac9cMonitorableVariables::vpid, "p.u.", "Field-current reference"},
              {Ac9cMonitorableVariables::vavr, "p.u.", "Field-current regulator output"},
              {Ac9cMonitorableVariables::vr, "p.u.", "Amplifier output"},
              {Ac9cMonitorableVariables::vb1, "p.u.", "Rectified voltage of the first source"},
              {Ac9cMonitorableVariables::vb2, "p.u.", "Rectified voltage of the second source"},
          }},
          .initial_values = {{
              {Ac9cInitialValues::efd, "p.u.", "Field-voltage output"},
              {Ac9cInitialValues::speed, "p.u.", "Machine speed deviation"},
              {Ac9cInitialValues::ifd, "p.u.", "Machine field current"},
              {Ac9cInitialValues::ir, "p.u.", "Machine terminal current, real component"},
              {Ac9cInitialValues::ii, "p.u.", "Machine terminal current, imaginary component"},
              {Ac9cInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Ac9cInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {Ac9cInitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {Ac9cInitialValues::vscl, "p.u.", "Stator-current limiter summation input"},
              {Ac9cInitialValues::vscluel, "p.u.", "Stator-current limiter under-excitation gate input"},
              {Ac9cInitialValues::vscloel, "p.u.", "Stator-current limiter over-excitation gate input"},
              {Ac9cInitialValues::vref, "p.u.", "Voltage-control reference"},
              {Ac9cInitialValues::ve, "p.u.", "Alternator voltage behind commutation"},
          }},
      };

      static_assert(AC9C_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
