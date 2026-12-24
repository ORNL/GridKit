/**
 * @file St9cData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the ST9C exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the ST9C exciter model.
      enum class St9cParameters : size_t
      {
        mva,       ///< \f$S^\mathrm{rate}\f$ Machine power base
        OEL,       ///< \f$I_\mathrm{oel}\f$ Over-excitation limiter input location
        UEL,       ///< \f$I_\mathrm{uel}\f$ Under-excitation limiter input location
        SCL,       ///< \f$I_\mathrm{scl}\f$ Stator-current limiter input location
        SW1,       ///< \f$S_\mathrm{W1}\f$ Power source selector
        Tr,        ///< \f$T_R\f$ Voltage transducer time constant
        Tcd,       ///< \f$T_\mathrm{CD}\f$ Differential part time constant
        Tbd,       ///< \f$T_\mathrm{BD}\f$ Differential part filter time constant
        Za,        ///< \f$Z_A\f$ Differential part deadband
        Ka,        ///< \f$K_A\f$ Voltage-regulator gain
        Ku,        ///< \f$K_U\f$ Under-excitation take-over activation gain
        Ta,        ///< \f$T_A\f$ Voltage-regulator integral time constant
        Tauel,     ///< \f$T_\mathrm{AUEL}\f$ Under-excitation limiter integral time constant
        Vrmax,     ///< \f$V_R^{\max}\f$ Maximum regulator output
        Vrmin,     ///< \f$V_R^{\min}\f$ Minimum regulator output
        Kas,       ///< \f$K_\mathrm{AS}\f$ Power converter gain
        Tas,       ///< \f$T_\mathrm{AS}\f$ Power converter firing time constant
        Kp,        ///< \f$K_P\f$ Potential source gain
        ThetaPDeg, ///< \f$\theta_P\f$ Potential source phase angle
        Ki,        ///< \f$K_I\f$ Current source gain
        Xl,        ///< \f$X_L\f$ Potential source reactance
        Kc,        ///< \f$K_C\f$ Rectifier loading factor
        VbMax,     ///< \f$V_B^{\max}\f$ Maximum rectified source voltage
      };

      /// Buses for the ST9C exciter model.
      enum class St9cBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the ST9C exciter model.
      enum class St9cSignalInputs : size_t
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

      /// Signal outputs for the ST9C exciter model.
      enum class St9cSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class St9cMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        vas, ///< Power converter control signal
        vb,  ///< Rectified source voltage
      };

      /// Initial values for the ST9C exciter model.
      enum class St9cInitialValues : size_t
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
       * @brief Model data for ST9C: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see St9c
       */
      template <typename real_type, typename index_type>
      using St9cData =
          ComponentData<real_type,
                        index_type,
                        St9cParameters,
                        St9cBuses,
                        St9cSignalInputs,
                        St9cSignalOutputs,
                        St9cMonitorableVariables,
                        St9cInitialValues>;

      /// Type of the manifest of the ST9C data
      using St9cManifest = ComponentManifest<St9cParameters,
                                             St9cBuses,
                                             St9cSignalInputs,
                                             St9cSignalOutputs,
                                             St9cMonitorableVariables,
                                             St9cInitialValues>;

      /// Units, symbols and descriptions of the ST9C data
      inline constexpr St9cManifest ST9C_MANIFEST{
          .class_name     = "St9c",
          .description    = "IEEE ST9C static excitation-system model with a take-over dependent integral regulator and selectable limiter inputs",
          .parameters     = {{
              {St9cParameters::mva, "MVA", "S^\\mathrm{rate}", "Machine power base"},
              {St9cParameters::OEL, "integer", "I_\\mathrm{oel}", "Over-excitation limiter input location"},
              {St9cParameters::UEL, "integer", "I_\\mathrm{uel}", "Under-excitation limiter input location"},
              {St9cParameters::SCL, "integer", "I_\\mathrm{scl}", "Stator-current limiter input location"},
              {St9cParameters::SW1, "integer", "S_\\mathrm{W1}", "Power source selector"},
              {St9cParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {St9cParameters::Tcd, "s", "T_\\mathrm{CD}", "Differential part time constant"},
              {St9cParameters::Tbd, "s", "T_\\mathrm{BD}", "Differential part filter time constant"},
              {St9cParameters::Za, "p.u.", "Z_A", "Differential part deadband"},
              {St9cParameters::Ka, "p.u.", "K_A", "Voltage-regulator gain"},
              {St9cParameters::Ku, "p.u.", "K_U", "Under-excitation take-over activation gain"},
              {St9cParameters::Ta, "s", "T_A", "Voltage-regulator integral time constant"},
              {St9cParameters::Tauel, "s", "T_\\mathrm{AUEL}", "Under-excitation limiter integral time constant"},
              {St9cParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum regulator output"},
              {St9cParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum regulator output"},
              {St9cParameters::Kas, "p.u.", "K_\\mathrm{AS}", "Power converter gain"},
              {St9cParameters::Tas, "s", "T_\\mathrm{AS}", "Power converter firing time constant"},
              {St9cParameters::Kp, "p.u.", "K_P", "Potential source gain"},
              {St9cParameters::ThetaPDeg, "deg", "\\theta_P", "Potential source phase angle"},
              {St9cParameters::Ki, "p.u.", "K_I", "Current source gain"},
              {St9cParameters::Xl, "p.u.", "X_L", "Potential source reactance"},
              {St9cParameters::Kc, "p.u.", "K_C", "Rectifier loading factor"},
              {St9cParameters::VbMax, "p.u.", "V_B^{\\max}", "Maximum rectified source voltage"},
          }},
          .buses          = {{
              {St9cBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {St9cSignalInputs::ir, "Machine terminal current, real component, system base"},
              {St9cSignalInputs::ii, "Machine terminal current, imaginary component, system base"},
              {St9cSignalInputs::ifd, "Machine field current"},
              {St9cSignalInputs::vref, "Voltage-control reference"},
              {St9cSignalInputs::vs, "Stabilizer input signal"},
              {St9cSignalInputs::vuel, "Under-excitation limiter input"},
              {St9cSignalInputs::voel, "Over-excitation limiter input"},
              {St9cSignalInputs::vscl, "Stator-current limiter summation input"},
              {St9cSignalInputs::vscluel, "Stator-current limiter under-excitation gate input"},
              {St9cSignalInputs::vscloel, "Stator-current limiter over-excitation gate input"},
          }},
          .outputs        = {{
              {St9cSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {St9cMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {St9cMonitorableVariables::vas, "p.u.", "Power converter control signal"},
              {St9cMonitorableVariables::vb, "p.u.", "Rectified source voltage"},
          }},
          .initial_values = {{
              {St9cInitialValues::efd, "p.u.", "Field-voltage output"},
              {St9cInitialValues::ir, "p.u.", "Machine terminal current, real component"},
              {St9cInitialValues::ii, "p.u.", "Machine terminal current, imaginary component"},
              {St9cInitialValues::ifd, "p.u.", "Machine field current"},
              {St9cInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {St9cInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {St9cInitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {St9cInitialValues::vscl, "p.u.", "Stator-current limiter summation input"},
              {St9cInitialValues::vscluel, "p.u.", "Stator-current limiter under-excitation gate input"},
              {St9cInitialValues::vscloel, "p.u.", "Stator-current limiter over-excitation gate input"},
              {St9cInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(ST9C_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
