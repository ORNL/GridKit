/**
 * @file St8cData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the ST8C exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the ST8C exciter model.
      enum class St8cParameters : size_t
      {
        mva,       ///< \f$S^\mathrm{rate}\f$ Machine power base
        OEL,       ///< \f$I_\mathrm{oel}\f$ Over-excitation limiter input location
        UEL,       ///< \f$I_\mathrm{uel}\f$ Under-excitation limiter input location
        SCL,       ///< \f$I_\mathrm{scl}\f$ Stator-current limiter input location
        SW1,       ///< \f$S_\mathrm{W1}\f$ Power source selector
        Tr,        ///< \f$T_R\f$ Voltage transducer time constant
        Kpr,       ///< \f$K_\mathrm{PR}\f$ Voltage-regulator proportional gain
        Kir,       ///< \f$K_\mathrm{IR}\f$ Voltage-regulator integral gain
        VPImax,    ///< \f$V_\mathrm{PI}^{\max}\f$ Maximum field-current reference
        VPImin,    ///< \f$V_\mathrm{PI}^{\min}\f$ Minimum field-current reference
        Kpa,       ///< \f$K_\mathrm{PA}\f$ Field-current regulator proportional gain
        Kia,       ///< \f$K_\mathrm{IA}\f$ Field-current regulator integral gain
        VaMax,     ///< \f$V_A^{\max}\f$ Maximum field-current regulator output
        VaMin,     ///< \f$V_A^{\min}\f$ Minimum field-current regulator output
        Ka,        ///< \f$K_A\f$ Rectifier gain
        Ta,        ///< \f$T_A\f$ Rectifier time constant
        Vrmax,     ///< \f$V_R^{\max}\f$ Maximum rectifier control signal
        Vrmin,     ///< \f$V_R^{\min}\f$ Minimum rectifier control signal
        Kf,        ///< \f$K_F\f$ Field-current feedback gain
        Tf,        ///< \f$T_F\f$ Field-current feedback time constant
        KC1,       ///< \f$K_{C1}\f$ Potential source rectifier loading factor
        Kp,        ///< \f$K_P\f$ Potential source gain
        KI1,       ///< \f$K_{I1}\f$ Potential circuit current gain
        Xl,        ///< \f$X_L\f$ Potential source reactance
        ThetaPDeg, ///< \f$\theta_P\f$ Potential source phase angle
        VB1max,    ///< \f$V_{B1}^{\max}\f$ Maximum potential source voltage
        KC2,       ///< \f$K_{C2}\f$ Current source rectifier loading factor
        KI2,       ///< \f$K_{I2}\f$ Current source gain
        VB2max,    ///< \f$V_{B2}^{\max}\f$ Maximum current source voltage
      };

      /// Buses for the ST8C exciter model.
      enum class St8cBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the ST8C exciter model.
      enum class St8cSignalInputs : size_t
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

      /// Signal outputs for the ST8C exciter model.
      enum class St8cSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class St8cMonitorableVariables : size_t
      {
        efd,    ///< Field-voltage output
        ifdref, ///< Field-current reference
        va,     ///< Field-current regulator output
        vr,     ///< Rectifier control signal
        vb1,    ///< Potential source voltage
        vb2,    ///< Current source voltage
      };

      /// Initial values for the ST8C exciter model.
      enum class St8cInitialValues : size_t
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
       * @brief Model data for ST8C: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see St8c
       */
      template <typename real_type, typename index_type>
      using St8cData =
          ComponentData<real_type,
                        index_type,
                        St8cParameters,
                        St8cBuses,
                        St8cSignalInputs,
                        St8cSignalOutputs,
                        St8cMonitorableVariables,
                        St8cInitialValues>;

      /// Type of the manifest of the ST8C data
      using St8cManifest = ComponentManifest<St8cParameters,
                                             St8cBuses,
                                             St8cSignalInputs,
                                             St8cSignalOutputs,
                                             St8cMonitorableVariables,
                                             St8cInitialValues>;

      /// Units, symbols and descriptions of the ST8C data
      inline constexpr St8cManifest ST8C_MANIFEST{
          .class_name     = "St8c",
          .description    = "IEEE ST8C static excitation-system model with an inner field-current regulator and selectable limiter inputs",
          .parameters     = {{
              {St8cParameters::mva, "MVA", "S^\\mathrm{rate}", "Machine power base"},
              {St8cParameters::OEL, "integer", "I_\\mathrm{oel}", "Over-excitation limiter input location"},
              {St8cParameters::UEL, "integer", "I_\\mathrm{uel}", "Under-excitation limiter input location"},
              {St8cParameters::SCL, "integer", "I_\\mathrm{scl}", "Stator-current limiter input location"},
              {St8cParameters::SW1, "integer", "S_\\mathrm{W1}", "Power source selector"},
              {St8cParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {St8cParameters::Kpr, "p.u.", "K_\\mathrm{PR}", "Voltage-regulator proportional gain"},
              {St8cParameters::Kir, "p.u./s", "K_\\mathrm{IR}", "Voltage-regulator integral gain"},
              {St8cParameters::VPImax, "p.u.", "V_\\mathrm{PI}^{\\max}", "Maximum field-current reference"},
              {St8cParameters::VPImin, "p.u.", "V_\\mathrm{PI}^{\\min}", "Minimum field-current reference"},
              {St8cParameters::Kpa, "p.u.", "K_\\mathrm{PA}", "Field-current regulator proportional gain"},
              {St8cParameters::Kia, "p.u./s", "K_\\mathrm{IA}", "Field-current regulator integral gain"},
              {St8cParameters::VaMax, "p.u.", "V_A^{\\max}", "Maximum field-current regulator output"},
              {St8cParameters::VaMin, "p.u.", "V_A^{\\min}", "Minimum field-current regulator output"},
              {St8cParameters::Ka, "p.u.", "K_A", "Rectifier gain"},
              {St8cParameters::Ta, "s", "T_A", "Rectifier time constant"},
              {St8cParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum rectifier control signal"},
              {St8cParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum rectifier control signal"},
              {St8cParameters::Kf, "p.u.", "K_F", "Field-current feedback gain"},
              {St8cParameters::Tf, "s", "T_F", "Field-current feedback time constant"},
              {St8cParameters::KC1, "p.u.", "K_{C1}", "Potential source rectifier loading factor"},
              {St8cParameters::Kp, "p.u.", "K_P", "Potential source gain"},
              {St8cParameters::KI1, "p.u.", "K_{I1}", "Potential circuit current gain"},
              {St8cParameters::Xl, "p.u.", "X_L", "Potential source reactance"},
              {St8cParameters::ThetaPDeg, "deg", "\\theta_P", "Potential source phase angle"},
              {St8cParameters::VB1max, "p.u.", "V_{B1}^{\\max}", "Maximum potential source voltage"},
              {St8cParameters::KC2, "p.u.", "K_{C2}", "Current source rectifier loading factor"},
              {St8cParameters::KI2, "p.u.", "K_{I2}", "Current source gain"},
              {St8cParameters::VB2max, "p.u.", "V_{B2}^{\\max}", "Maximum current source voltage"},
          }},
          .buses          = {{
              {St8cBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {St8cSignalInputs::ir, "Machine terminal current, real component, system base"},
              {St8cSignalInputs::ii, "Machine terminal current, imaginary component, system base"},
              {St8cSignalInputs::ifd, "Machine field current"},
              {St8cSignalInputs::vref, "Voltage-control reference"},
              {St8cSignalInputs::vs, "Stabilizer input signal"},
              {St8cSignalInputs::vuel, "Under-excitation limiter input"},
              {St8cSignalInputs::voel, "Over-excitation limiter input"},
              {St8cSignalInputs::vscl, "Stator-current limiter summation input"},
              {St8cSignalInputs::vscluel, "Stator-current limiter under-excitation gate input"},
              {St8cSignalInputs::vscloel, "Stator-current limiter over-excitation gate input"},
          }},
          .outputs        = {{
              {St8cSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {St8cMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {St8cMonitorableVariables::ifdref, "p.u.", "Field-current reference"},
              {St8cMonitorableVariables::va, "p.u.", "Field-current regulator output"},
              {St8cMonitorableVariables::vr, "p.u.", "Rectifier control signal"},
              {St8cMonitorableVariables::vb1, "p.u.", "Potential source voltage"},
              {St8cMonitorableVariables::vb2, "p.u.", "Current source voltage"},
          }},
          .initial_values = {{
              {St8cInitialValues::efd, "p.u.", "Field-voltage output"},
              {St8cInitialValues::ir, "p.u.", "Machine terminal current, real component"},
              {St8cInitialValues::ii, "p.u.", "Machine terminal current, imaginary component"},
              {St8cInitialValues::ifd, "p.u.", "Machine field current"},
              {St8cInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {St8cInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {St8cInitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {St8cInitialValues::vscl, "p.u.", "Stator-current limiter summation input"},
              {St8cInitialValues::vscluel, "p.u.", "Stator-current limiter under-excitation gate input"},
              {St8cInitialValues::vscloel, "p.u.", "Stator-current limiter over-excitation gate input"},
              {St8cInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(ST8C_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
