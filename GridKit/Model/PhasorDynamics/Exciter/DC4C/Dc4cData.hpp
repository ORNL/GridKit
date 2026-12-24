/**
 * @file Dc4cData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the DC4C exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the DC4C exciter model.
      enum class Dc4cParameters : size_t
      {
        mva,    ///< \f$S^\mathrm{rate}\f$ Machine power base
        OEL,    ///< \f$I_\mathrm{oel}\f$ Over-excitation limiter input location
        UEL,    ///< \f$I_\mathrm{uel}\f$ Under-excitation limiter input location
        SCL,    ///< \f$I_\mathrm{scl}\f$ Stator-current limiter input location
        SW1,    ///< \f$S_\mathrm{W1}\f$ Power source selector
        Tr,     ///< \f$T_R\f$ Voltage transducer time constant
        Kpr,    ///< \f$K_\mathrm{PR}\f$ Voltage-regulator proportional gain
        Kir,    ///< \f$K_\mathrm{IR}\f$ Voltage-regulator integral gain
        KDR,    ///< \f$K_\mathrm{DR}\f$ Voltage-regulator derivative gain
        TDR,    ///< \f$T_\mathrm{DR}\f$ Voltage-regulator derivative time constant
        Vrmax,  ///< \f$V_R^{\max}\f$ Maximum amplifier output
        Vrmin,  ///< \f$V_R^{\min}\f$ Minimum amplifier output
        Ka,     ///< \f$K_A\f$ Amplifier gain
        Ta,     ///< \f$T_A\f$ Amplifier time constant
        Ke,     ///< \f$K_E\f$ Exciter field resistance constant
        Te,     ///< \f$T_E\f$ Exciter time constant
        Kf,     ///< \f$K_F\f$ Rate feedback gain
        Tf,     ///< \f$T_F\f$ Rate feedback time constant
        Vemin,  ///< \f$E_\mathrm{fd}^{\min}\f$ Minimum exciter voltage
        E1,     ///< \f$E_1\f$ First saturation voltage point
        SE1,    ///< \f$S_E(E_1)\f$ Saturation coefficient at E1
        E2,     ///< \f$E_2\f$ Second saturation voltage point
        SE2,    ///< \f$S_E(E_2)\f$ Saturation coefficient at E2
        Kp,     ///< \f$K_P\f$ Potential source gain
        Ki,     ///< \f$K_I\f$ Current source gain
        XL,     ///< \f$X_L\f$ Potential source reactance
        ThetaP, ///< \f$\theta_P\f$ Potential source phase angle
        KC1,    ///< \f$K_\mathrm{C1}\f$ Rectifier loading factor
        Vbmax,  ///< \f$V_B^{\max}\f$ Maximum rectified source voltage
        Spdmlt, ///< \f$s_\mathrm{spd}\f$ Speed-multiplier flag
      };

      /// Buses for the DC4C exciter model.
      enum class Dc4cBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the DC4C exciter model.
      enum class Dc4cSignalInputs : size_t
      {
        speed,   ///< Optional machine speed deviation signal ID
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

      /// Signal outputs for the DC4C exciter model.
      enum class Dc4cSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Dc4cMonitorableVariables : size_t
      {
        efd,  ///< Field-voltage output
        vr,   ///< Amplifier output
        vpid, ///< Limited PID regulator output
        vb,   ///< Rectified source voltage
      };

      /// Initial values for the DC4C exciter model.
      enum class Dc4cInitialValues : size_t
      {
        efd,     ///< Field-voltage output
        speed,   ///< Machine speed deviation
        ir,      ///< Machine terminal current, real component
        ii,      ///< Machine terminal current, imaginary component
        vs,      ///< Stabilizer input signal
        vuel,    ///< Under-excitation limiter input
        voel,    ///< Over-excitation limiter input
        vscl,    ///< Stator-current limiter summation input
        vscluel, ///< Stator-current limiter under-excitation gate input
        vscloel, ///< Stator-current limiter over-excitation gate input
        vref,    ///< Voltage-control reference
      };

      /**
       * @brief Model data for DC4C: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Dc4c
       */
      template <typename real_type, typename index_type>
      using Dc4cData =
          ComponentData<real_type,
                        index_type,
                        Dc4cParameters,
                        Dc4cBuses,
                        Dc4cSignalInputs,
                        Dc4cSignalOutputs,
                        Dc4cMonitorableVariables,
                        Dc4cInitialValues>;

      /// Type of the manifest of the DC4C data
      using Dc4cManifest = ComponentManifest<Dc4cParameters,
                                             Dc4cBuses,
                                             Dc4cSignalInputs,
                                             Dc4cSignalOutputs,
                                             Dc4cMonitorableVariables,
                                             Dc4cInitialValues>;

      /// Units, symbols and descriptions of the DC4C data
      inline constexpr Dc4cManifest DC4C_MANIFEST{
          .class_name     = "Dc4c",
          .description    = "IEEE DC4C DC-commutator excitation-system model with a PID regulator and selectable limiter inputs",
          .parameters     = {{
              {Dc4cParameters::mva, "MVA", "S^\\mathrm{rate}", "Machine power base"},
              {Dc4cParameters::OEL, "integer", "I_\\mathrm{oel}", "Over-excitation limiter input location"},
              {Dc4cParameters::UEL, "integer", "I_\\mathrm{uel}", "Under-excitation limiter input location"},
              {Dc4cParameters::SCL, "integer", "I_\\mathrm{scl}", "Stator-current limiter input location"},
              {Dc4cParameters::SW1, "integer", "S_\\mathrm{W1}", "Power source selector"},
              {Dc4cParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Dc4cParameters::Kpr, "p.u.", "K_\\mathrm{PR}", "Voltage-regulator proportional gain"},
              {Dc4cParameters::Kir, "p.u./s", "K_\\mathrm{IR}", "Voltage-regulator integral gain"},
              {Dc4cParameters::KDR, "s", "K_\\mathrm{DR}", "Voltage-regulator derivative gain"},
              {Dc4cParameters::TDR, "s", "T_\\mathrm{DR}", "Voltage-regulator derivative time constant"},
              {Dc4cParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum amplifier output"},
              {Dc4cParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum amplifier output"},
              {Dc4cParameters::Ka, "p.u.", "K_A", "Amplifier gain"},
              {Dc4cParameters::Ta, "s", "T_A", "Amplifier time constant"},
              {Dc4cParameters::Ke, "p.u.", "K_E", "Exciter field resistance constant"},
              {Dc4cParameters::Te, "s", "T_E", "Exciter time constant"},
              {Dc4cParameters::Kf, "p.u.", "K_F", "Rate feedback gain"},
              {Dc4cParameters::Tf, "s", "T_F", "Rate feedback time constant"},
              {Dc4cParameters::Vemin, "p.u.", "E_\\mathrm{fd}^{\\min}", "Minimum exciter voltage"},
              {Dc4cParameters::E1, "p.u.", "E_1", "First saturation voltage point"},
              {Dc4cParameters::SE1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
              {Dc4cParameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
              {Dc4cParameters::SE2, "p.u.", "S_E(E_2)", "Saturation coefficient at E2"},
              {Dc4cParameters::Kp, "p.u.", "K_P", "Potential source gain"},
              {Dc4cParameters::Ki, "p.u.", "K_I", "Current source gain"},
              {Dc4cParameters::XL, "p.u.", "X_L", "Potential source reactance"},
              {Dc4cParameters::ThetaP, "deg", "\\theta_P", "Potential source phase angle"},
              {Dc4cParameters::KC1, "p.u.", "K_\\mathrm{C1}", "Rectifier loading factor"},
              {Dc4cParameters::Vbmax, "p.u.", "V_B^{\\max}", "Maximum rectified source voltage"},
              {Dc4cParameters::Spdmlt, "boolean", "s_\\mathrm{spd}", "Speed-multiplier flag"},
          }},
          .buses          = {{
              {Dc4cBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Dc4cSignalInputs::speed, "Machine speed deviation"},
              {Dc4cSignalInputs::ir, "Machine terminal current, real component, system base"},
              {Dc4cSignalInputs::ii, "Machine terminal current, imaginary component, system base"},
              {Dc4cSignalInputs::vref, "Voltage-control reference"},
              {Dc4cSignalInputs::vs, "Stabilizer input signal"},
              {Dc4cSignalInputs::vuel, "Under-excitation limiter input"},
              {Dc4cSignalInputs::voel, "Over-excitation limiter input"},
              {Dc4cSignalInputs::vscl, "Stator-current limiter summation input"},
              {Dc4cSignalInputs::vscluel, "Stator-current limiter under-excitation gate input"},
              {Dc4cSignalInputs::vscloel, "Stator-current limiter over-excitation gate input"},
          }},
          .outputs        = {{
              {Dc4cSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Dc4cMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Dc4cMonitorableVariables::vr, "p.u.", "Amplifier output"},
              {Dc4cMonitorableVariables::vpid, "p.u.", "Limited PID regulator output"},
              {Dc4cMonitorableVariables::vb, "p.u.", "Rectified source voltage"},
          }},
          .initial_values = {{
              {Dc4cInitialValues::efd, "p.u.", "Field-voltage output"},
              {Dc4cInitialValues::speed, "p.u.", "Machine speed deviation"},
              {Dc4cInitialValues::ir, "p.u.", "Machine terminal current, real component"},
              {Dc4cInitialValues::ii, "p.u.", "Machine terminal current, imaginary component"},
              {Dc4cInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Dc4cInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {Dc4cInitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {Dc4cInitialValues::vscl, "p.u.", "Stator-current limiter summation input"},
              {Dc4cInitialValues::vscluel, "p.u.", "Stator-current limiter under-excitation gate input"},
              {Dc4cInitialValues::vscloel, "p.u.", "Stator-current limiter over-excitation gate input"},
              {Dc4cInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(DC4C_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
