/**
 * @file St6cData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the ST6C exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the ST6C exciter model.
      enum class St6cParameters : size_t
      {
        mva,       ///< \f$S^\mathrm{rate}\f$ Machine power base
        OEL,       ///< \f$I_\mathrm{oel}\f$ Over-excitation limiter input location
        UEL,       ///< \f$I_\mathrm{uel}\f$ Under-excitation limiter input location
        SCL,       ///< \f$I_\mathrm{scl}\f$ Stator-current limiter input location
        Tr,        ///< \f$T_R\f$ Voltage transducer time constant
        Kpa,       ///< \f$K_\mathrm{PA}\f$ Voltage-regulator proportional gain
        Kia,       ///< \f$K_\mathrm{IA}\f$ Voltage-regulator integral gain
        VaMax,     ///< \f$V_A^{\max}\f$ Maximum voltage-regulator output
        VaMin,     ///< \f$V_A^{\min}\f$ Minimum voltage-regulator output
        Kff,       ///< \f$K_\mathrm{FF}\f$ Inner regulator feedforward gain
        Km,        ///< \f$K_M\f$ Inner regulator gain
        Kcl,       ///< \f$K_\mathrm{CL}\f$ Field-current limiter conversion factor
        Klr,       ///< \f$K_\mathrm{LR}\f$ Field-current limiter gain
        Ilr,       ///< \f$I_\mathrm{LR}\f$ Field-current limiter setpoint
        Vrmax,     ///< \f$V_R^{\max}\f$ Maximum inner regulator output
        Vrmin,     ///< \f$V_R^{\min}\f$ Minimum inner regulator output
        Kg,        ///< \f$K_G\f$ Field-voltage feedback gain
        Tg,        ///< \f$T_G\f$ Field-voltage feedback time constant
        VmMax,     ///< \f$V_M^{\max}\f$ Maximum rectifier control signal
        VmMin,     ///< \f$V_M^{\min}\f$ Minimum rectifier control signal
        Ta,        ///< \f$T_A\f$ Rectifier firing time constant
        Kc,        ///< \f$K_C\f$ Rectifier loading factor
        Kp,        ///< \f$K_P\f$ Potential source gain
        Ki,        ///< \f$K_I\f$ Current source gain
        Xl,        ///< \f$X_L\f$ Potential source reactance
        ThetaPDeg, ///< \f$\theta_P\f$ Potential source phase angle
        VbMax,     ///< \f$V_B^{\max}\f$ Maximum rectified source voltage
        SW1,       ///< \f$S_\mathrm{W1}\f$ Power source selector
      };

      /// Buses for the ST6C exciter model.
      enum class St6cBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the ST6C exciter model.
      enum class St6cSignalInputs : size_t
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

      /// Signal outputs for the ST6C exciter model.
      enum class St6cSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class St6cMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        va,  ///< Voltage-regulator output
        vr,  ///< Second low-value gate output
        vm,  ///< Rectifier control signal
        vg,  ///< Field-voltage feedback
        vb,  ///< Rectified source voltage
      };

      /// Initial values for the ST6C exciter model.
      enum class St6cInitialValues : size_t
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
       * @brief Model data for ST6C: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see St6c
       */
      template <typename real_type, typename index_type>
      using St6cData =
          ComponentData<real_type,
                        index_type,
                        St6cParameters,
                        St6cBuses,
                        St6cSignalInputs,
                        St6cSignalOutputs,
                        St6cMonitorableVariables,
                        St6cInitialValues>;

      /// Type of the manifest of the ST6C data
      using St6cManifest = ComponentManifest<St6cParameters,
                                             St6cBuses,
                                             St6cSignalInputs,
                                             St6cSignalOutputs,
                                             St6cMonitorableVariables,
                                             St6cInitialValues>;

      /// Units, symbols and descriptions of the ST6C data
      inline constexpr St6cManifest ST6C_MANIFEST{
          .class_name     = "St6c",
          .description    = "IEEE ST6C static excitation-system model with an inner field-voltage regulator and selectable limiter inputs",
          .parameters     = {{
              {St6cParameters::mva, "MVA", "S^\\mathrm{rate}", "Machine power base"},
              {St6cParameters::OEL, "integer", "I_\\mathrm{oel}", "Over-excitation limiter input location"},
              {St6cParameters::UEL, "integer", "I_\\mathrm{uel}", "Under-excitation limiter input location"},
              {St6cParameters::SCL, "integer", "I_\\mathrm{scl}", "Stator-current limiter input location"},
              {St6cParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {St6cParameters::Kpa, "p.u.", "K_\\mathrm{PA}", "Voltage-regulator proportional gain"},
              {St6cParameters::Kia, "p.u./s", "K_\\mathrm{IA}", "Voltage-regulator integral gain"},
              {St6cParameters::VaMax, "p.u.", "V_A^{\\max}", "Maximum voltage-regulator output"},
              {St6cParameters::VaMin, "p.u.", "V_A^{\\min}", "Minimum voltage-regulator output"},
              {St6cParameters::Kff, "p.u.", "K_\\mathrm{FF}", "Inner regulator feedforward gain"},
              {St6cParameters::Km, "p.u.", "K_M", "Inner regulator gain"},
              {St6cParameters::Kcl, "p.u.", "K_\\mathrm{CL}", "Field-current limiter conversion factor"},
              {St6cParameters::Klr, "p.u.", "K_\\mathrm{LR}", "Field-current limiter gain"},
              {St6cParameters::Ilr, "p.u.", "I_\\mathrm{LR}", "Field-current limiter setpoint"},
              {St6cParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum inner regulator output"},
              {St6cParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum inner regulator output"},
              {St6cParameters::Kg, "p.u.", "K_G", "Field-voltage feedback gain"},
              {St6cParameters::Tg, "s", "T_G", "Field-voltage feedback time constant"},
              {St6cParameters::VmMax, "p.u.", "V_M^{\\max}", "Maximum rectifier control signal"},
              {St6cParameters::VmMin, "p.u.", "V_M^{\\min}", "Minimum rectifier control signal"},
              {St6cParameters::Ta, "s", "T_A", "Rectifier firing time constant"},
              {St6cParameters::Kc, "p.u.", "K_C", "Rectifier loading factor"},
              {St6cParameters::Kp, "p.u.", "K_P", "Potential source gain"},
              {St6cParameters::Ki, "p.u.", "K_I", "Current source gain"},
              {St6cParameters::Xl, "p.u.", "X_L", "Potential source reactance"},
              {St6cParameters::ThetaPDeg, "deg", "\\theta_P", "Potential source phase angle"},
              {St6cParameters::VbMax, "p.u.", "V_B^{\\max}", "Maximum rectified source voltage"},
              {St6cParameters::SW1, "integer", "S_\\mathrm{W1}", "Power source selector"},
          }},
          .buses          = {{
              {St6cBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {St6cSignalInputs::ir, "Machine terminal current, real component, system base"},
              {St6cSignalInputs::ii, "Machine terminal current, imaginary component, system base"},
              {St6cSignalInputs::ifd, "Machine field current"},
              {St6cSignalInputs::vref, "Voltage-control reference"},
              {St6cSignalInputs::vs, "Stabilizer input signal"},
              {St6cSignalInputs::vuel, "Under-excitation limiter input"},
              {St6cSignalInputs::voel, "Over-excitation limiter input"},
              {St6cSignalInputs::vscl, "Stator-current limiter summation input"},
              {St6cSignalInputs::vscluel, "Stator-current limiter under-excitation gate input"},
              {St6cSignalInputs::vscloel, "Stator-current limiter over-excitation gate input"},
          }},
          .outputs        = {{
              {St6cSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {St6cMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {St6cMonitorableVariables::va, "p.u.", "Voltage-regulator output"},
              {St6cMonitorableVariables::vr, "p.u.", "Second low-value gate output"},
              {St6cMonitorableVariables::vm, "p.u.", "Rectifier control signal"},
              {St6cMonitorableVariables::vg, "p.u.", "Field-voltage feedback"},
              {St6cMonitorableVariables::vb, "p.u.", "Rectified source voltage"},
          }},
          .initial_values = {{
              {St6cInitialValues::efd, "p.u.", "Field-voltage output"},
              {St6cInitialValues::ir, "p.u.", "Machine terminal current, real component"},
              {St6cInitialValues::ii, "p.u.", "Machine terminal current, imaginary component"},
              {St6cInitialValues::ifd, "p.u.", "Machine field current"},
              {St6cInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {St6cInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {St6cInitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {St6cInitialValues::vscl, "p.u.", "Stator-current limiter summation input"},
              {St6cInitialValues::vscluel, "p.u.", "Stator-current limiter under-excitation gate input"},
              {St6cInitialValues::vscloel, "p.u.", "Stator-current limiter over-excitation gate input"},
              {St6cInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(ST6C_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
