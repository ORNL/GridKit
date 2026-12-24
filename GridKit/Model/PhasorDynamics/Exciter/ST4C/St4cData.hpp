/**
 * @file St4cData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the ST4C exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the ST4C exciter model.
      enum class St4cParameters : size_t
      {
        mva,       ///< \f$S^\mathrm{rate}\f$ Machine power base
        VOS,       ///< \f$I_\mathrm{vos}\f$ Stabilizer input location
        OEL,       ///< \f$I_\mathrm{oel}\f$ Over-excitation limiter input location
        UEL,       ///< \f$I_\mathrm{uel}\f$ Under-excitation limiter input location
        SCL,       ///< \f$I_\mathrm{scl}\f$ Stator-current limiter input location
        SW1,       ///< \f$S_\mathrm{W1}\f$ Power source selector
        Tr,        ///< \f$T_R\f$ Voltage transducer time constant
        Kpr,       ///< \f$K_\mathrm{PR}\f$ Voltage-regulator proportional gain
        Kir,       ///< \f$K_\mathrm{IR}\f$ Voltage-regulator integral gain
        Vrmax,     ///< \f$V_R^{\max}\f$ Maximum regulator output
        Vrmin,     ///< \f$V_R^{\min}\f$ Minimum regulator output
        Kpm,       ///< \f$K_\mathrm{PM}\f$ Inner regulator proportional gain
        Kim,       ///< \f$K_\mathrm{IM}\f$ Inner regulator integral gain
        VmMax,     ///< \f$V_M^{\max}\f$ Maximum inner regulator output
        VmMin,     ///< \f$V_M^{\min}\f$ Minimum inner regulator output
        Ta,        ///< \f$T_A\f$ Rectifier firing time constant
        VaMax,     ///< \f$V_A^{\max}\f$ Maximum rectifier control signal
        VaMin,     ///< \f$V_A^{\min}\f$ Minimum rectifier control signal
        Kg,        ///< \f$K_G\f$ Field-voltage feedback gain
        Tg,        ///< \f$T_G\f$ Field-voltage feedback time constant
        VgMax,     ///< \f$V_G^{\max}\f$ Maximum field-voltage feedback
        Kp,        ///< \f$K_P\f$ Potential source gain
        Ki,        ///< \f$K_I\f$ Current source gain
        Xl,        ///< \f$X_L\f$ Potential source reactance
        ThetaPDeg, ///< \f$\theta_P\f$ Potential source phase angle
        Kc,        ///< \f$K_C\f$ Rectifier loading factor
        VbMax,     ///< \f$V_B^{\max}\f$ Maximum rectified source voltage
      };

      /// Buses for the ST4C exciter model.
      enum class St4cBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the ST4C exciter model.
      enum class St4cSignalInputs : size_t
      {
        ir,      ///< Optional machine terminal current, real component signal ID
        ii,      ///< Optional machine terminal current, imaginary component signal ID
        ifd,     ///< Optional machine field current signal ID
        vref,    ///< Optional voltage-control reference signal ID
        vs,      ///< Optional stabilizer input signal signal ID
        vuel,    ///< Optional under-excitation limiter input signal ID
        voel,    ///< Optional over-excitation limiter input signal ID
        vscl,    ///< Optional stator-current limiter summation input signal ID
        vscluel, ///< Optional stator-current limiter under-excitation gate input signal ID
        vscloel, ///< Optional stator-current limiter over-excitation gate input signal ID
      };

      /// Signal outputs for the ST4C exciter model.
      enum class St4cSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class St4cMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        vr,  ///< Voltage-regulator output
        vm,  ///< Inner regulator output
        vg,  ///< Field-voltage feedback
        vb,  ///< Rectified source voltage
      };

      /// Initial values for the ST4C exciter model.
      enum class St4cInitialValues : size_t
      {
        efd,     ///< Field-voltage output
        ir,      ///< Machine terminal current, real component
        ii,      ///< Machine terminal current, imaginary component
        ifd,     ///< Machine field current
        vs,      ///< Stabilizer input signal
        vuel,    ///< Under-excitation limiter input
        voel,    ///< Over-excitation limiter input
        vscl,    ///< Stator-current limiter summation input
        vscluel, ///< Stator-current limiter under-excitation gate input
        vscloel, ///< Stator-current limiter over-excitation gate input
        vref,    ///< Voltage-control reference
      };

      /**
       * @brief Model data for ST4C: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see St4c
       */
      template <typename real_type, typename index_type>
      using St4cData =
          ComponentData<real_type,
                        index_type,
                        St4cParameters,
                        St4cBuses,
                        St4cSignalInputs,
                        St4cSignalOutputs,
                        St4cMonitorableVariables,
                        St4cInitialValues>;

      /// Type of the manifest of the ST4C data
      using St4cManifest = ComponentManifest<St4cParameters,
                                             St4cBuses,
                                             St4cSignalInputs,
                                             St4cSignalOutputs,
                                             St4cMonitorableVariables,
                                             St4cInitialValues>;

      /// Units, symbols and descriptions of the ST4C data
      inline constexpr St4cManifest ST4C_MANIFEST{
          .class_name     = "St4c",
          .description    = "IEEE ST4C static excitation-system model with outer and inner regulators and selectable limiter inputs",
          .parameters     = {{
              {St4cParameters::mva, "MVA", "S^\\mathrm{rate}", "Machine power base"},
              {St4cParameters::VOS, "integer", "I_\\mathrm{vos}", "Stabilizer input location"},
              {St4cParameters::OEL, "integer", "I_\\mathrm{oel}", "Over-excitation limiter input location"},
              {St4cParameters::UEL, "integer", "I_\\mathrm{uel}", "Under-excitation limiter input location"},
              {St4cParameters::SCL, "integer", "I_\\mathrm{scl}", "Stator-current limiter input location"},
              {St4cParameters::SW1, "integer", "S_\\mathrm{W1}", "Power source selector"},
              {St4cParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {St4cParameters::Kpr, "p.u.", "K_\\mathrm{PR}", "Voltage-regulator proportional gain"},
              {St4cParameters::Kir, "p.u./s", "K_\\mathrm{IR}", "Voltage-regulator integral gain"},
              {St4cParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum regulator output"},
              {St4cParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum regulator output"},
              {St4cParameters::Kpm, "p.u.", "K_\\mathrm{PM}", "Inner regulator proportional gain"},
              {St4cParameters::Kim, "p.u./s", "K_\\mathrm{IM}", "Inner regulator integral gain"},
              {St4cParameters::VmMax, "p.u.", "V_M^{\\max}", "Maximum inner regulator output"},
              {St4cParameters::VmMin, "p.u.", "V_M^{\\min}", "Minimum inner regulator output"},
              {St4cParameters::Ta, "s", "T_A", "Rectifier firing time constant"},
              {St4cParameters::VaMax, "p.u.", "V_A^{\\max}", "Maximum rectifier control signal"},
              {St4cParameters::VaMin, "p.u.", "V_A^{\\min}", "Minimum rectifier control signal"},
              {St4cParameters::Kg, "p.u.", "K_G", "Field-voltage feedback gain"},
              {St4cParameters::Tg, "s", "T_G", "Field-voltage feedback time constant"},
              {St4cParameters::VgMax, "p.u.", "V_G^{\\max}", "Maximum field-voltage feedback"},
              {St4cParameters::Kp, "p.u.", "K_P", "Potential source gain"},
              {St4cParameters::Ki, "p.u.", "K_I", "Current source gain"},
              {St4cParameters::Xl, "p.u.", "X_L", "Potential source reactance"},
              {St4cParameters::ThetaPDeg, "deg", "\\theta_P", "Potential source phase angle"},
              {St4cParameters::Kc, "p.u.", "K_C", "Rectifier loading factor"},
              {St4cParameters::VbMax, "p.u.", "V_B^{\\max}", "Maximum rectified source voltage"},
          }},
          .buses          = {{
              {St4cBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {St4cSignalInputs::ir, "Machine terminal current, real component, system base"},
              {St4cSignalInputs::ii, "Machine terminal current, imaginary component, system base"},
              {St4cSignalInputs::ifd, "Machine field current"},
              {St4cSignalInputs::vref, "Voltage-control reference"},
              {St4cSignalInputs::vs, "Stabilizer input signal"},
              {St4cSignalInputs::vuel, "Under-excitation limiter input"},
              {St4cSignalInputs::voel, "Over-excitation limiter input"},
              {St4cSignalInputs::vscl, "Stator-current limiter summation input"},
              {St4cSignalInputs::vscluel, "Stator-current limiter under-excitation gate input"},
              {St4cSignalInputs::vscloel, "Stator-current limiter over-excitation gate input"},
          }},
          .outputs        = {{
              {St4cSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {St4cMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {St4cMonitorableVariables::vr, "p.u.", "Voltage-regulator output"},
              {St4cMonitorableVariables::vm, "p.u.", "Inner regulator output"},
              {St4cMonitorableVariables::vg, "p.u.", "Field-voltage feedback"},
              {St4cMonitorableVariables::vb, "p.u.", "Rectified source voltage"},
          }},
          .initial_values = {{
              {St4cInitialValues::efd, "p.u.", "Field-voltage output"},
              {St4cInitialValues::ir, "p.u.", "Machine terminal current, real component"},
              {St4cInitialValues::ii, "p.u.", "Machine terminal current, imaginary component"},
              {St4cInitialValues::ifd, "p.u.", "Machine field current"},
              {St4cInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {St4cInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {St4cInitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {St4cInitialValues::vscl, "p.u.", "Stator-current limiter summation input"},
              {St4cInitialValues::vscluel, "p.u.", "Stator-current limiter under-excitation gate input"},
              {St4cInitialValues::vscloel, "p.u.", "Stator-current limiter over-excitation gate input"},
              {St4cInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(ST4C_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
