/**
 * @file St10cData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the ST10C exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the ST10C exciter model.
      enum class St10cParameters : size_t
      {
        mva,    ///< \f$S^\mathrm{rate}\f$ Machine power base
        VOS,    ///< \f$I_\mathrm{vos}\f$ Stabilizer input location
        OEL,    ///< \f$I_\mathrm{oel}\f$ Over-excitation limiter input location
        UEL,    ///< \f$I_\mathrm{uel}\f$ Under-excitation limiter input location
        SCL,    ///< \f$I_\mathrm{scl}\f$ Stator-current limiter input location
        SW1,    ///< \f$S_\mathrm{W1}\f$ Power source selector
        Tr,     ///< \f$T_R\f$ Voltage transducer time constant
        Kr,     ///< \f$K_R\f$ Regulator gain
        TC1,    ///< \f$T_{C1}\f$ Regulator numerator time constant, stage 1
        TB1,    ///< \f$T_{B1}\f$ Regulator denominator time constant, stage 1
        TC2,    ///< \f$T_{C2}\f$ Regulator numerator time constant, stage 2
        TB2,    ///< \f$T_{B2}\f$ Regulator denominator time constant, stage 2
        TUC1,   ///< \f$T_{UC1}\f$ Under-excitation numerator time constant, stage 1
        TUB1,   ///< \f$T_{UB1}\f$ Under-excitation denominator time constant, stage 1
        TUC2,   ///< \f$T_{UC2}\f$ Under-excitation numerator time constant, stage 2
        TUB2,   ///< \f$T_{UB2}\f$ Under-excitation denominator time constant, stage 2
        TOC1,   ///< \f$T_{OC1}\f$ Over-excitation numerator time constant, stage 1
        TOB1,   ///< \f$T_{OB1}\f$ Over-excitation denominator time constant, stage 1
        TOC2,   ///< \f$T_{OC2}\f$ Over-excitation numerator time constant, stage 2
        TOB2,   ///< \f$T_{OB2}\f$ Over-excitation denominator time constant, stage 2
        VRSmax, ///< \f$V_\mathrm{RS}^{\max}\f$ Maximum stabilizer branch output
        VRSmin, ///< \f$V_\mathrm{RS}^{\min}\f$ Minimum stabilizer branch output
        VRmax,  ///< \f$V_R^{\max}\f$ Maximum regulator output
        VRmin,  ///< \f$V_R^{\min}\f$ Minimum regulator output
        T1,     ///< \f$T_1\f$ Firing circuit time constant
        Kp,     ///< \f$K_P\f$ Potential source gain
        KC,     ///< \f$K_C\f$ Rectifier loading factor
        KI,     ///< \f$K_I\f$ Current source gain
        XL,     ///< \f$X_L\f$ Potential source reactance
        ThetaP, ///< \f$\theta_P\f$ Potential source phase angle
        VbMax,  ///< \f$V_B^{\max}\f$ Maximum rectified source voltage
      };

      /// Buses for the ST10C exciter model.
      enum class St10cBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the ST10C exciter model.
      enum class St10cSignalInputs : size_t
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

      /// Signal outputs for the ST10C exciter model.
      enum class St10cSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class St10cMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        vr,  ///< Regulator output
        vas, ///< Rectifier control signal
        vb,  ///< Rectified source voltage
      };

      /// Initial values for the ST10C exciter model.
      enum class St10cInitialValues : size_t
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
       * @brief Model data for ST10C: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see St10c
       */
      template <typename real_type, typename index_type>
      using St10cData =
          ComponentData<real_type,
                        index_type,
                        St10cParameters,
                        St10cBuses,
                        St10cSignalInputs,
                        St10cSignalOutputs,
                        St10cMonitorableVariables,
                        St10cInitialValues>;

      /// Type of the manifest of the ST10C data
      using St10cManifest = ComponentManifest<St10cParameters,
                                              St10cBuses,
                                              St10cSignalInputs,
                                              St10cSignalOutputs,
                                              St10cMonitorableVariables,
                                              St10cInitialValues>;

      /// Units, symbols and descriptions of the ST10C data
      inline constexpr St10cManifest ST10C_MANIFEST{
          .class_name     = "St10c",
          .description    = "IEEE ST10C static excitation-system model with limiter-dependent lead-lag compensation, a separate stabilizer branch, and selectable limiter inputs",
          .parameters     = {{
              {St10cParameters::mva, "MVA", "S^\\mathrm{rate}", "Machine power base"},
              {St10cParameters::VOS, "integer", "I_\\mathrm{vos}", "Stabilizer input location"},
              {St10cParameters::OEL, "integer", "I_\\mathrm{oel}", "Over-excitation limiter input location"},
              {St10cParameters::UEL, "integer", "I_\\mathrm{uel}", "Under-excitation limiter input location"},
              {St10cParameters::SCL, "integer", "I_\\mathrm{scl}", "Stator-current limiter input location"},
              {St10cParameters::SW1, "integer", "S_\\mathrm{W1}", "Power source selector"},
              {St10cParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {St10cParameters::Kr, "p.u.", "K_R", "Regulator gain"},
              {St10cParameters::TC1, "s", "T_{C1}", "Regulator numerator time constant, stage 1"},
              {St10cParameters::TB1, "s", "T_{B1}", "Regulator denominator time constant, stage 1"},
              {St10cParameters::TC2, "s", "T_{C2}", "Regulator numerator time constant, stage 2"},
              {St10cParameters::TB2, "s", "T_{B2}", "Regulator denominator time constant, stage 2"},
              {St10cParameters::TUC1, "s", "T_{UC1}", "Under-excitation numerator time constant, stage 1"},
              {St10cParameters::TUB1, "s", "T_{UB1}", "Under-excitation denominator time constant, stage 1"},
              {St10cParameters::TUC2, "s", "T_{UC2}", "Under-excitation numerator time constant, stage 2"},
              {St10cParameters::TUB2, "s", "T_{UB2}", "Under-excitation denominator time constant, stage 2"},
              {St10cParameters::TOC1, "s", "T_{OC1}", "Over-excitation numerator time constant, stage 1"},
              {St10cParameters::TOB1, "s", "T_{OB1}", "Over-excitation denominator time constant, stage 1"},
              {St10cParameters::TOC2, "s", "T_{OC2}", "Over-excitation numerator time constant, stage 2"},
              {St10cParameters::TOB2, "s", "T_{OB2}", "Over-excitation denominator time constant, stage 2"},
              {St10cParameters::VRSmax, "p.u.", "V_\\mathrm{RS}^{\\max}", "Maximum stabilizer branch output"},
              {St10cParameters::VRSmin, "p.u.", "V_\\mathrm{RS}^{\\min}", "Minimum stabilizer branch output"},
              {St10cParameters::VRmax, "p.u.", "V_R^{\\max}", "Maximum regulator output"},
              {St10cParameters::VRmin, "p.u.", "V_R^{\\min}", "Minimum regulator output"},
              {St10cParameters::T1, "s", "T_1", "Firing circuit time constant"},
              {St10cParameters::Kp, "p.u.", "K_P", "Potential source gain"},
              {St10cParameters::KC, "p.u.", "K_C", "Rectifier loading factor"},
              {St10cParameters::KI, "p.u.", "K_I", "Current source gain"},
              {St10cParameters::XL, "p.u.", "X_L", "Potential source reactance"},
              {St10cParameters::ThetaP, "deg", "\\theta_P", "Potential source phase angle"},
              {St10cParameters::VbMax, "p.u.", "V_B^{\\max}", "Maximum rectified source voltage"},
          }},
          .buses          = {{
              {St10cBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {St10cSignalInputs::ir, "Machine terminal current, real component, system base"},
              {St10cSignalInputs::ii, "Machine terminal current, imaginary component, system base"},
              {St10cSignalInputs::ifd, "Machine field current"},
              {St10cSignalInputs::vref, "Voltage-control reference"},
              {St10cSignalInputs::vs, "Stabilizer input signal"},
              {St10cSignalInputs::vuel, "Under-excitation limiter input"},
              {St10cSignalInputs::voel, "Over-excitation limiter input"},
              {St10cSignalInputs::vscl, "Stator-current limiter summation input"},
              {St10cSignalInputs::vscluel, "Stator-current limiter under-excitation gate input"},
              {St10cSignalInputs::vscloel, "Stator-current limiter over-excitation gate input"},
          }},
          .outputs        = {{
              {St10cSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {St10cMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {St10cMonitorableVariables::vr, "p.u.", "Regulator output"},
              {St10cMonitorableVariables::vas, "p.u.", "Rectifier control signal"},
              {St10cMonitorableVariables::vb, "p.u.", "Rectified source voltage"},
          }},
          .initial_values = {{
              {St10cInitialValues::efd, "p.u.", "Field-voltage output"},
              {St10cInitialValues::ir, "p.u.", "Machine terminal current, real component"},
              {St10cInitialValues::ii, "p.u.", "Machine terminal current, imaginary component"},
              {St10cInitialValues::ifd, "p.u.", "Machine field current"},
              {St10cInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {St10cInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {St10cInitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {St10cInitialValues::vscl, "p.u.", "Stator-current limiter summation input"},
              {St10cInitialValues::vscluel, "p.u.", "Stator-current limiter under-excitation gate input"},
              {St10cInitialValues::vscloel, "p.u.", "Stator-current limiter over-excitation gate input"},
              {St10cInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(ST10C_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
