/**
 * @file St3cData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the ST3C exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the ST3C exciter model.
      enum class St3cParameters : size_t
      {
        mva,       ///< \f$S^\mathrm{rate}\f$ Machine power base
        OEL,       ///< \f$I_\mathrm{oel}\f$ Over-excitation limiter input location
        UEL,       ///< \f$I_\mathrm{uel}\f$ Under-excitation limiter input location
        SCL,       ///< \f$I_\mathrm{scl}\f$ Stator-current limiter input location
        Tr,        ///< \f$T_R\f$ Voltage transducer time constant
        ViMax,     ///< \f$V_I^{\max}\f$ Maximum voltage error
        ViMin,     ///< \f$V_I^{\min}\f$ Minimum voltage error
        Km,        ///< \f$K_M\f$ Inner regulator gain
        Tc,        ///< \f$T_C\f$ Lead-lag numerator time constant
        Tb,        ///< \f$T_B\f$ Lead-lag denominator time constant
        Ka,        ///< \f$K_A\f$ Voltage-regulator gain
        Ta,        ///< \f$T_A\f$ Voltage-regulator time constant
        Vrmax,     ///< \f$V_R^{\max}\f$ Maximum regulator output
        Vrmin,     ///< \f$V_R^{\min}\f$ Minimum regulator output
        Kg,        ///< \f$K_G\f$ Field-voltage feedback gain
        Kp,        ///< \f$K_P\f$ Potential source gain
        Ki,        ///< \f$K_I\f$ Current source gain
        VbMax,     ///< \f$V_B^{\max}\f$ Maximum rectified source voltage
        Kc,        ///< \f$K_C\f$ Rectifier loading factor
        Xl,        ///< \f$X_L\f$ Potential source reactance
        VgMax,     ///< \f$V_G^{\max}\f$ Maximum field-voltage feedback
        ThetaPDeg, ///< \f$\theta_P\f$ Potential source phase angle
        Tm,        ///< \f$T_M\f$ Inner regulator time constant
        VmMax,     ///< \f$V_M^{\max}\f$ Maximum inner regulator output
        VmMin,     ///< \f$V_M^{\min}\f$ Minimum inner regulator output
        Kpr,       ///< \f$K_\mathrm{PR}\f$ Voltage-regulator proportional gain
        Kir,       ///< \f$K_\mathrm{IR}\f$ Voltage-regulator integral gain
        Vpidmax,   ///< \f$V_\mathrm{PI}^{\max}\f$ Maximum PI regulator output
        Vpidmin,   ///< \f$V_\mathrm{PI}^{\min}\f$ Minimum PI regulator output
        SW1,       ///< \f$S_\mathrm{W1}\f$ Power source selector
      };

      /// Buses for the ST3C exciter model.
      enum class St3cBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the ST3C exciter model.
      enum class St3cSignalInputs : size_t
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

      /// Signal outputs for the ST3C exciter model.
      enum class St3cSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class St3cMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        vm,  ///< Inner regulator output
        vr,  ///< Voltage-regulator output
        vb,  ///< Rectified source voltage
      };

      /// Initial values for the ST3C exciter model.
      enum class St3cInitialValues : size_t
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
       * @brief Model data for ST3C: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see St3c
       */
      template <typename real_type, typename index_type>
      using St3cData =
          ComponentData<real_type,
                        index_type,
                        St3cParameters,
                        St3cBuses,
                        St3cSignalInputs,
                        St3cSignalOutputs,
                        St3cMonitorableVariables,
                        St3cInitialValues>;

      /// Type of the manifest of the ST3C data
      using St3cManifest = ComponentManifest<St3cParameters,
                                             St3cBuses,
                                             St3cSignalInputs,
                                             St3cSignalOutputs,
                                             St3cMonitorableVariables,
                                             St3cInitialValues>;

      /// Units, symbols and descriptions of the ST3C data
      inline constexpr St3cManifest ST3C_MANIFEST{
          .class_name     = "St3c",
          .description    = "IEEE ST3C static excitation-system model with an inner field-voltage regulator and selectable limiter inputs",
          .parameters     = {{
              {St3cParameters::mva, "MVA", "S^\\mathrm{rate}", "Machine power base"},
              {St3cParameters::OEL, "integer", "I_\\mathrm{oel}", "Over-excitation limiter input location"},
              {St3cParameters::UEL, "integer", "I_\\mathrm{uel}", "Under-excitation limiter input location"},
              {St3cParameters::SCL, "integer", "I_\\mathrm{scl}", "Stator-current limiter input location"},
              {St3cParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {St3cParameters::ViMax, "p.u.", "V_I^{\\max}", "Maximum voltage error"},
              {St3cParameters::ViMin, "p.u.", "V_I^{\\min}", "Minimum voltage error"},
              {St3cParameters::Km, "p.u.", "K_M", "Inner regulator gain"},
              {St3cParameters::Tc, "s", "T_C", "Lead-lag numerator time constant"},
              {St3cParameters::Tb, "s", "T_B", "Lead-lag denominator time constant"},
              {St3cParameters::Ka, "p.u.", "K_A", "Voltage-regulator gain"},
              {St3cParameters::Ta, "s", "T_A", "Voltage-regulator time constant"},
              {St3cParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum regulator output"},
              {St3cParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum regulator output"},
              {St3cParameters::Kg, "p.u.", "K_G", "Field-voltage feedback gain"},
              {St3cParameters::Kp, "p.u.", "K_P", "Potential source gain"},
              {St3cParameters::Ki, "p.u.", "K_I", "Current source gain"},
              {St3cParameters::VbMax, "p.u.", "V_B^{\\max}", "Maximum rectified source voltage"},
              {St3cParameters::Kc, "p.u.", "K_C", "Rectifier loading factor"},
              {St3cParameters::Xl, "p.u.", "X_L", "Potential source reactance"},
              {St3cParameters::VgMax, "p.u.", "V_G^{\\max}", "Maximum field-voltage feedback"},
              {St3cParameters::ThetaPDeg, "deg", "\\theta_P", "Potential source phase angle"},
              {St3cParameters::Tm, "s", "T_M", "Inner regulator time constant"},
              {St3cParameters::VmMax, "p.u.", "V_M^{\\max}", "Maximum inner regulator output"},
              {St3cParameters::VmMin, "p.u.", "V_M^{\\min}", "Minimum inner regulator output"},
              {St3cParameters::Kpr, "p.u.", "K_\\mathrm{PR}", "Voltage-regulator proportional gain"},
              {St3cParameters::Kir, "p.u./s", "K_\\mathrm{IR}", "Voltage-regulator integral gain"},
              {St3cParameters::Vpidmax, "p.u.", "V_\\mathrm{PI}^{\\max}", "Maximum PI regulator output"},
              {St3cParameters::Vpidmin, "p.u.", "V_\\mathrm{PI}^{\\min}", "Minimum PI regulator output"},
              {St3cParameters::SW1, "integer", "S_\\mathrm{W1}", "Power source selector"},
          }},
          .buses          = {{
              {St3cBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {St3cSignalInputs::ir, "Machine terminal current, real component, system base"},
              {St3cSignalInputs::ii, "Machine terminal current, imaginary component, system base"},
              {St3cSignalInputs::ifd, "Machine field current"},
              {St3cSignalInputs::vref, "Voltage-control reference"},
              {St3cSignalInputs::vs, "Stabilizer input signal"},
              {St3cSignalInputs::vuel, "Under-excitation limiter input"},
              {St3cSignalInputs::voel, "Over-excitation limiter input"},
              {St3cSignalInputs::vscl, "Stator-current limiter summation input"},
              {St3cSignalInputs::vscluel, "Stator-current limiter under-excitation gate input"},
              {St3cSignalInputs::vscloel, "Stator-current limiter over-excitation gate input"},
          }},
          .outputs        = {{
              {St3cSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {St3cMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {St3cMonitorableVariables::vm, "p.u.", "Inner regulator output"},
              {St3cMonitorableVariables::vr, "p.u.", "Voltage-regulator output"},
              {St3cMonitorableVariables::vb, "p.u.", "Rectified source voltage"},
          }},
          .initial_values = {{
              {St3cInitialValues::efd, "p.u.", "Field-voltage output"},
              {St3cInitialValues::ir, "p.u.", "Machine terminal current, real component"},
              {St3cInitialValues::ii, "p.u.", "Machine terminal current, imaginary component"},
              {St3cInitialValues::ifd, "p.u.", "Machine field current"},
              {St3cInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {St3cInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {St3cInitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {St3cInitialValues::vscl, "p.u.", "Stator-current limiter summation input"},
              {St3cInitialValues::vscluel, "p.u.", "Stator-current limiter under-excitation gate input"},
              {St3cInitialValues::vscloel, "p.u.", "Stator-current limiter over-excitation gate input"},
              {St3cInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(ST3C_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
