/**
 * @file Ac8cData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the AC8C exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the AC8C exciter model.
      enum class Ac8cParameters : size_t
      {
        mva,     ///< \f$S^\mathrm{rate}\f$ Machine power base
        OEL,     ///< \f$I_\mathrm{oel}\f$ Over-excitation limiter input location
        UEL,     ///< \f$I_\mathrm{uel}\f$ Under-excitation limiter input location
        SCL,     ///< \f$I_\mathrm{scl}\f$ Stator-current limiter input location
        VOS,     ///< \f$I_\mathrm{vos}\f$ Stabilizer input location
        SW1,     ///< \f$S_\mathrm{W1}\f$ Power source selector
        Tr,      ///< \f$T_R\f$ Voltage transducer time constant
        Kpr,     ///< \f$K_\mathrm{PR}\f$ Voltage-regulator proportional gain
        Kir,     ///< \f$K_\mathrm{IR}\f$ Voltage-regulator integral gain
        Kdr,     ///< \f$K_\mathrm{DR}\f$ Voltage-regulator derivative gain
        Tdr,     ///< \f$T_\mathrm{DR}\f$ Voltage-regulator derivative time constant
        Vpidmax, ///< \f$V_\mathrm{PID}^{\max}\f$ Maximum PID regulator output
        Vpidmin, ///< \f$V_\mathrm{PID}^{\min}\f$ Minimum PID regulator output
        Ka,      ///< \f$K_A\f$ Amplifier gain
        Ta,      ///< \f$T_A\f$ Amplifier time constant
        Vrmax,   ///< \f$V_R^{\max}\f$ Maximum amplifier output
        Vrmin,   ///< \f$V_R^{\min}\f$ Minimum amplifier output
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
        Kp,      ///< \f$K_P\f$ Potential source gain
        Ki,      ///< \f$K_I\f$ Current source gain
        XL,      ///< \f$X_L\f$ Potential source reactance
        ThetaP,  ///< \f$\theta_P\f$ Potential source phase angle
        KC1,     ///< \f$K_\mathrm{C1}\f$ Potential source rectifier loading factor
        Vbmax,   ///< \f$V_B^{\max}\f$ Maximum rectified source voltage
        Spdmlt,  ///< \f$s_\mathrm{spd}\f$ Speed-multiplier flag
      };

      /// Buses for the AC8C exciter model.
      enum class Ac8cBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the AC8C exciter model.
      enum class Ac8cSignalInputs : size_t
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

      /// Signal outputs for the AC8C exciter model.
      enum class Ac8cSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Ac8cMonitorableVariables : size_t
      {
        efd,  ///< Field-voltage output
        ve,   ///< Alternator voltage behind commutation
        efe,  ///< Exciter field voltage
        vfe,  ///< Exciter field-current feedback
        vpid, ///< PID regulator output
        vr,   ///< Amplifier output
        vb,   ///< Rectified source voltage
      };

      /// Initial values for the AC8C exciter model.
      enum class Ac8cInitialValues : size_t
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
       * @brief Model data for AC8C: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Ac8c
       */
      template <typename real_type, typename index_type>
      using Ac8cData =
          ComponentData<real_type,
                        index_type,
                        Ac8cParameters,
                        Ac8cBuses,
                        Ac8cSignalInputs,
                        Ac8cSignalOutputs,
                        Ac8cMonitorableVariables,
                        Ac8cInitialValues>;

      /// Type of the manifest of the AC8C data
      using Ac8cManifest = ComponentManifest<Ac8cParameters,
                                             Ac8cBuses,
                                             Ac8cSignalInputs,
                                             Ac8cSignalOutputs,
                                             Ac8cMonitorableVariables,
                                             Ac8cInitialValues>;

      /// Units, symbols and descriptions of the AC8C data
      inline constexpr Ac8cManifest AC8C_MANIFEST{
          .class_name     = "Ac8c",
          .description    = "IEEE AC8C alternator-rectifier excitation-system model with a PID voltage regulator and selectable limiter and stabilizer inputs",
          .parameters     = {{
              {Ac8cParameters::mva, "MVA", "S^\\mathrm{rate}", "Machine power base"},
              {Ac8cParameters::OEL, "integer", "I_\\mathrm{oel}", "Over-excitation limiter input location"},
              {Ac8cParameters::UEL, "integer", "I_\\mathrm{uel}", "Under-excitation limiter input location"},
              {Ac8cParameters::SCL, "integer", "I_\\mathrm{scl}", "Stator-current limiter input location"},
              {Ac8cParameters::VOS, "integer", "I_\\mathrm{vos}", "Stabilizer input location"},
              {Ac8cParameters::SW1, "integer", "S_\\mathrm{W1}", "Power source selector"},
              {Ac8cParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Ac8cParameters::Kpr, "p.u.", "K_\\mathrm{PR}", "Voltage-regulator proportional gain"},
              {Ac8cParameters::Kir, "p.u./s", "K_\\mathrm{IR}", "Voltage-regulator integral gain"},
              {Ac8cParameters::Kdr, "s", "K_\\mathrm{DR}", "Voltage-regulator derivative gain"},
              {Ac8cParameters::Tdr, "s", "T_\\mathrm{DR}", "Voltage-regulator derivative time constant"},
              {Ac8cParameters::Vpidmax, "p.u.", "V_\\mathrm{PID}^{\\max}", "Maximum PID regulator output"},
              {Ac8cParameters::Vpidmin, "p.u.", "V_\\mathrm{PID}^{\\min}", "Minimum PID regulator output"},
              {Ac8cParameters::Ka, "p.u.", "K_A", "Amplifier gain"},
              {Ac8cParameters::Ta, "s", "T_A", "Amplifier time constant"},
              {Ac8cParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum amplifier output"},
              {Ac8cParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum amplifier output"},
              {Ac8cParameters::KC, "p.u.", "K_C", "Rectifier loading factor"},
              {Ac8cParameters::Kd, "p.u.", "K_D", "Demagnetizing factor"},
              {Ac8cParameters::Ke, "p.u.", "K_E", "Exciter field resistance constant"},
              {Ac8cParameters::Te, "s", "T_E", "Exciter time constant"},
              {Ac8cParameters::Vfemax, "p.u.", "V_\\mathrm{FE}^{\\max}", "Maximum exciter field-current feedback"},
              {Ac8cParameters::Vemin, "p.u.", "V_E^{\\min}", "Minimum alternator voltage"},
              {Ac8cParameters::E1, "p.u.", "E_1", "First saturation voltage point"},
              {Ac8cParameters::SE1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
              {Ac8cParameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
              {Ac8cParameters::SE2, "p.u.", "S_E(E_2)", "Saturation coefficient at E2"},
              {Ac8cParameters::Kp, "p.u.", "K_P", "Potential source gain"},
              {Ac8cParameters::Ki, "p.u.", "K_I", "Current source gain"},
              {Ac8cParameters::XL, "p.u.", "X_L", "Potential source reactance"},
              {Ac8cParameters::ThetaP, "deg", "\\theta_P", "Potential source phase angle"},
              {Ac8cParameters::KC1, "p.u.", "K_\\mathrm{C1}", "Potential source rectifier loading factor"},
              {Ac8cParameters::Vbmax, "p.u.", "V_B^{\\max}", "Maximum rectified source voltage"},
              {Ac8cParameters::Spdmlt, "boolean", "s_\\mathrm{spd}", "Speed-multiplier flag"},
          }},
          .buses          = {{
              {Ac8cBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Ac8cSignalInputs::speed, "Machine speed deviation"},
              {Ac8cSignalInputs::ifd, "Machine field current"},
              {Ac8cSignalInputs::ir, "Machine terminal current, real component, system base"},
              {Ac8cSignalInputs::ii, "Machine terminal current, imaginary component, system base"},
              {Ac8cSignalInputs::vref, "Voltage-control reference"},
              {Ac8cSignalInputs::vs, "Stabilizer input signal"},
              {Ac8cSignalInputs::vuel, "Under-excitation limiter input"},
              {Ac8cSignalInputs::voel, "Over-excitation limiter input"},
              {Ac8cSignalInputs::vscl, "Stator-current limiter summation input"},
              {Ac8cSignalInputs::vscluel, "Stator-current limiter under-excitation gate input"},
              {Ac8cSignalInputs::vscloel, "Stator-current limiter over-excitation gate input"},
          }},
          .outputs        = {{
              {Ac8cSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Ac8cMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Ac8cMonitorableVariables::ve, "p.u.", "Alternator voltage behind commutation"},
              {Ac8cMonitorableVariables::efe, "p.u.", "Exciter field voltage"},
              {Ac8cMonitorableVariables::vfe, "p.u.", "Exciter field-current feedback"},
              {Ac8cMonitorableVariables::vpid, "p.u.", "PID regulator output"},
              {Ac8cMonitorableVariables::vr, "p.u.", "Amplifier output"},
              {Ac8cMonitorableVariables::vb, "p.u.", "Rectified source voltage"},
          }},
          .initial_values = {{
              {Ac8cInitialValues::efd, "p.u.", "Field-voltage output"},
              {Ac8cInitialValues::speed, "p.u.", "Machine speed deviation"},
              {Ac8cInitialValues::ifd, "p.u.", "Machine field current"},
              {Ac8cInitialValues::ir, "p.u.", "Machine terminal current, real component"},
              {Ac8cInitialValues::ii, "p.u.", "Machine terminal current, imaginary component"},
              {Ac8cInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Ac8cInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {Ac8cInitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {Ac8cInitialValues::vscl, "p.u.", "Stator-current limiter summation input"},
              {Ac8cInitialValues::vscluel, "p.u.", "Stator-current limiter under-excitation gate input"},
              {Ac8cInitialValues::vscloel, "p.u.", "Stator-current limiter over-excitation gate input"},
              {Ac8cInitialValues::vref, "p.u.", "Voltage-control reference"},
              {Ac8cInitialValues::ve, "p.u.", "Alternator voltage behind commutation"},
          }},
      };

      static_assert(AC8C_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
