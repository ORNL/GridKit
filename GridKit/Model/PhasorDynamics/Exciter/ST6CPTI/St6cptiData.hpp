/**
 * @file St6cptiData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the ST6CPTI exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the ST6CPTI exciter model.
      enum class St6cptiParameters : size_t
      {
        mva,       ///< \f$S^\mathrm{rate}\f$ Machine power base
        OEL,       ///< \f$I_\mathrm{oel}\f$ Over-excitation limiter input location
        UEL,       ///< \f$I_\mathrm{uel}\f$ Under-excitation limiter input location
        SCL,       ///< \f$I_\mathrm{scl}\f$ Stator-current limiter input location
        SW1,       ///< \f$S_\mathrm{W1}\f$ Power source selector
        Tr,        ///< \f$T_R\f$ Voltage transducer time constant
        Kpa,       ///< \f$K_\mathrm{PA}\f$ Voltage-regulator proportional gain
        Kia,       ///< \f$K_\mathrm{IA}\f$ Voltage-regulator integral gain
        Kda,       ///< \f$K_\mathrm{DA}\f$ Voltage-regulator derivative gain
        Tda,       ///< \f$T_\mathrm{DA}\f$ Voltage-regulator derivative time constant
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
        Kp,        ///< \f$K_P\f$ Potential source gain
        Ki,        ///< \f$K_I\f$ Current source gain
        Xl,        ///< \f$X_L\f$ Potential source reactance
        ThetaPDeg, ///< \f$\theta_P\f$ Potential source phase angle
        Kc,        ///< \f$K_C\f$ Rectifier loading factor
        VbMax,     ///< \f$V_B^{\max}\f$ Maximum rectified source voltage
      };

      /// Buses for the ST6CPTI exciter model.
      enum class St6cptiBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the ST6CPTI exciter model.
      enum class St6cptiSignalInputs : size_t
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

      /// Signal outputs for the ST6CPTI exciter model.
      enum class St6cptiSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class St6cptiMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        va,  ///< Voltage-regulator output
        vr,  ///< Second low-value gate output
        vm,  ///< Rectifier control signal
        vg,  ///< Field-voltage feedback
        vb,  ///< Rectified source voltage
      };

      /// Initial values for the ST6CPTI exciter model.
      enum class St6cptiInitialValues : size_t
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
       * @brief Model data for ST6CPTI: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see St6cpti
       */
      template <typename real_type, typename index_type>
      using St6cptiData =
          ComponentData<real_type,
                        index_type,
                        St6cptiParameters,
                        St6cptiBuses,
                        St6cptiSignalInputs,
                        St6cptiSignalOutputs,
                        St6cptiMonitorableVariables,
                        St6cptiInitialValues>;

      /// Type of the manifest of the ST6CPTI data
      using St6cptiManifest = ComponentManifest<St6cptiParameters,
                                                St6cptiBuses,
                                                St6cptiSignalInputs,
                                                St6cptiSignalOutputs,
                                                St6cptiMonitorableVariables,
                                                St6cptiInitialValues>;

      /// Units, symbols and descriptions of the ST6CPTI data
      inline constexpr St6cptiManifest ST6CPTI_MANIFEST{
          .class_name     = "St6cpti",
          .description    = "PSS/E variant of the IEEE ST6C static excitation-system model with a proportional-integral-derivative voltage regulator",
          .parameters     = {{
              {St6cptiParameters::mva, "MVA", "S^\\mathrm{rate}", "Machine power base"},
              {St6cptiParameters::OEL, "integer", "I_\\mathrm{oel}", "Over-excitation limiter input location"},
              {St6cptiParameters::UEL, "integer", "I_\\mathrm{uel}", "Under-excitation limiter input location"},
              {St6cptiParameters::SCL, "integer", "I_\\mathrm{scl}", "Stator-current limiter input location"},
              {St6cptiParameters::SW1, "integer", "S_\\mathrm{W1}", "Power source selector"},
              {St6cptiParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {St6cptiParameters::Kpa, "p.u.", "K_\\mathrm{PA}", "Voltage-regulator proportional gain"},
              {St6cptiParameters::Kia, "p.u./s", "K_\\mathrm{IA}", "Voltage-regulator integral gain"},
              {St6cptiParameters::Kda, "s", "K_\\mathrm{DA}", "Voltage-regulator derivative gain"},
              {St6cptiParameters::Tda, "s", "T_\\mathrm{DA}", "Voltage-regulator derivative time constant"},
              {St6cptiParameters::VaMax, "p.u.", "V_A^{\\max}", "Maximum voltage-regulator output"},
              {St6cptiParameters::VaMin, "p.u.", "V_A^{\\min}", "Minimum voltage-regulator output"},
              {St6cptiParameters::Kff, "p.u.", "K_\\mathrm{FF}", "Inner regulator feedforward gain"},
              {St6cptiParameters::Km, "p.u.", "K_M", "Inner regulator gain"},
              {St6cptiParameters::Kcl, "p.u.", "K_\\mathrm{CL}", "Field-current limiter conversion factor"},
              {St6cptiParameters::Klr, "p.u.", "K_\\mathrm{LR}", "Field-current limiter gain"},
              {St6cptiParameters::Ilr, "p.u.", "I_\\mathrm{LR}", "Field-current limiter setpoint"},
              {St6cptiParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum inner regulator output"},
              {St6cptiParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum inner regulator output"},
              {St6cptiParameters::Kg, "p.u.", "K_G", "Field-voltage feedback gain"},
              {St6cptiParameters::Tg, "s", "T_G", "Field-voltage feedback time constant"},
              {St6cptiParameters::VmMax, "p.u.", "V_M^{\\max}", "Maximum rectifier control signal"},
              {St6cptiParameters::VmMin, "p.u.", "V_M^{\\min}", "Minimum rectifier control signal"},
              {St6cptiParameters::Ta, "s", "T_A", "Rectifier firing time constant"},
              {St6cptiParameters::Kp, "p.u.", "K_P", "Potential source gain"},
              {St6cptiParameters::Ki, "p.u.", "K_I", "Current source gain"},
              {St6cptiParameters::Xl, "p.u.", "X_L", "Potential source reactance"},
              {St6cptiParameters::ThetaPDeg, "deg", "\\theta_P", "Potential source phase angle"},
              {St6cptiParameters::Kc, "p.u.", "K_C", "Rectifier loading factor"},
              {St6cptiParameters::VbMax, "p.u.", "V_B^{\\max}", "Maximum rectified source voltage"},
          }},
          .buses          = {{
              {St6cptiBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {St6cptiSignalInputs::ir, "Machine terminal current, real component, system base"},
              {St6cptiSignalInputs::ii, "Machine terminal current, imaginary component, system base"},
              {St6cptiSignalInputs::ifd, "Machine field current"},
              {St6cptiSignalInputs::vref, "Voltage-control reference"},
              {St6cptiSignalInputs::vs, "Stabilizer input signal"},
              {St6cptiSignalInputs::vuel, "Under-excitation limiter input"},
              {St6cptiSignalInputs::voel, "Over-excitation limiter input"},
              {St6cptiSignalInputs::vscl, "Stator-current limiter summation input"},
              {St6cptiSignalInputs::vscluel, "Stator-current limiter under-excitation gate input"},
              {St6cptiSignalInputs::vscloel, "Stator-current limiter over-excitation gate input"},
          }},
          .outputs        = {{
              {St6cptiSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {St6cptiMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {St6cptiMonitorableVariables::va, "p.u.", "Voltage-regulator output"},
              {St6cptiMonitorableVariables::vr, "p.u.", "Second low-value gate output"},
              {St6cptiMonitorableVariables::vm, "p.u.", "Rectifier control signal"},
              {St6cptiMonitorableVariables::vg, "p.u.", "Field-voltage feedback"},
              {St6cptiMonitorableVariables::vb, "p.u.", "Rectified source voltage"},
          }},
          .initial_values = {{
              {St6cptiInitialValues::efd, "p.u.", "Field-voltage output"},
              {St6cptiInitialValues::ir, "p.u.", "Machine terminal current, real component"},
              {St6cptiInitialValues::ii, "p.u.", "Machine terminal current, imaginary component"},
              {St6cptiInitialValues::ifd, "p.u.", "Machine field current"},
              {St6cptiInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {St6cptiInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {St6cptiInitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {St6cptiInitialValues::vscl, "p.u.", "Stator-current limiter summation input"},
              {St6cptiInitialValues::vscluel, "p.u.", "Stator-current limiter under-excitation gate input"},
              {St6cptiInitialValues::vscloel, "p.u.", "Stator-current limiter over-excitation gate input"},
              {St6cptiInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(ST6CPTI_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
