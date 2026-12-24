/**
 * @file St2cData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the ST2C exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the ST2C exciter model.
      enum class St2cParameters : size_t
      {
        mva,       ///< \f$S^\mathrm{rate}\f$ Machine power base
        OEL,       ///< \f$I_\mathrm{oel}\f$ Over-excitation limiter input location
        UEL,       ///< \f$I_\mathrm{uel}\f$ Under-excitation limiter input location
        SCL,       ///< \f$I_\mathrm{scl}\f$ Stator-current limiter input location
        Tr,        ///< \f$T_R\f$ Voltage transducer time constant
        Ka,        ///< \f$K_A\f$ Voltage-regulator gain
        Ta,        ///< \f$T_A\f$ Voltage-regulator time constant
        Vrmax,     ///< \f$V_R^{\max}\f$ Maximum regulator output
        Vrmin,     ///< \f$V_R^{\min}\f$ Minimum regulator output
        Ke,        ///< \f$K_E\f$ Exciter field resistance constant
        Te,        ///< \f$T_E\f$ Exciter time constant
        Kf,        ///< \f$K_F\f$ Rate feedback gain
        Tf,        ///< \f$T_F\f$ Rate feedback time constant
        Kp,        ///< \f$K_P\f$ Potential source gain
        ThetaPDeg, ///< \f$\theta_P\f$ Potential source phase angle
        Ki,        ///< \f$K_I\f$ Current source gain
        Xl,        ///< \f$X_L\f$ Potential source reactance
        Kc,        ///< \f$K_C\f$ Rectifier loading factor
        Efdmax,    ///< \f$E_\mathrm{fd}^{\max}\f$ Maximum field voltage
        VbMax,     ///< \f$V_B^{\max}\f$ Maximum rectified source voltage
        Kpr,       ///< \f$K_\mathrm{PR}\f$ Voltage-regulator proportional gain
        Kir,       ///< \f$K_\mathrm{IR}\f$ Voltage-regulator integral gain
        Vpidmax,   ///< \f$V_\mathrm{PI}^{\max}\f$ Maximum PI regulator output
        Vpidmin,   ///< \f$V_\mathrm{PI}^{\min}\f$ Minimum PI regulator output
      };

      /// Buses for the ST2C exciter model.
      enum class St2cBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the ST2C exciter model.
      enum class St2cSignalInputs : size_t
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

      /// Signal outputs for the ST2C exciter model.
      enum class St2cSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class St2cMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        vr,  ///< Regulator output
        vpi, ///< Limited PI regulator output
        vb,  ///< Rectified source voltage
      };

      /// Initial values for the ST2C exciter model.
      enum class St2cInitialValues : size_t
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
       * @brief Model data for ST2C: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see St2c
       */
      template <typename real_type, typename index_type>
      using St2cData =
          ComponentData<real_type,
                        index_type,
                        St2cParameters,
                        St2cBuses,
                        St2cSignalInputs,
                        St2cSignalOutputs,
                        St2cMonitorableVariables,
                        St2cInitialValues>;

      /// Type of the manifest of the ST2C data
      using St2cManifest = ComponentManifest<St2cParameters,
                                             St2cBuses,
                                             St2cSignalInputs,
                                             St2cSignalOutputs,
                                             St2cMonitorableVariables,
                                             St2cInitialValues>;

      /// Units, symbols and descriptions of the ST2C data
      inline constexpr St2cManifest ST2C_MANIFEST{
          .class_name     = "St2c",
          .description    = "IEEE ST2C compound-source static excitation-system model with selectable limiter inputs",
          .parameters     = {{
              {St2cParameters::mva, "MVA", "S^\\mathrm{rate}", "Machine power base"},
              {St2cParameters::OEL, "integer", "I_\\mathrm{oel}", "Over-excitation limiter input location"},
              {St2cParameters::UEL, "integer", "I_\\mathrm{uel}", "Under-excitation limiter input location"},
              {St2cParameters::SCL, "integer", "I_\\mathrm{scl}", "Stator-current limiter input location"},
              {St2cParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {St2cParameters::Ka, "p.u.", "K_A", "Voltage-regulator gain"},
              {St2cParameters::Ta, "s", "T_A", "Voltage-regulator time constant"},
              {St2cParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum regulator output"},
              {St2cParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum regulator output"},
              {St2cParameters::Ke, "p.u.", "K_E", "Exciter field resistance constant"},
              {St2cParameters::Te, "s", "T_E", "Exciter time constant"},
              {St2cParameters::Kf, "p.u.", "K_F", "Rate feedback gain"},
              {St2cParameters::Tf, "s", "T_F", "Rate feedback time constant"},
              {St2cParameters::Kp, "p.u.", "K_P", "Potential source gain"},
              {St2cParameters::ThetaPDeg, "deg", "\\theta_P", "Potential source phase angle"},
              {St2cParameters::Ki, "p.u.", "K_I", "Current source gain"},
              {St2cParameters::Xl, "p.u.", "X_L", "Potential source reactance"},
              {St2cParameters::Kc, "p.u.", "K_C", "Rectifier loading factor"},
              {St2cParameters::Efdmax, "p.u.", "E_\\mathrm{fd}^{\\max}", "Maximum field voltage"},
              {St2cParameters::VbMax, "p.u.", "V_B^{\\max}", "Maximum rectified source voltage"},
              {St2cParameters::Kpr, "p.u.", "K_\\mathrm{PR}", "Voltage-regulator proportional gain"},
              {St2cParameters::Kir, "p.u./s", "K_\\mathrm{IR}", "Voltage-regulator integral gain"},
              {St2cParameters::Vpidmax, "p.u.", "V_\\mathrm{PI}^{\\max}", "Maximum PI regulator output"},
              {St2cParameters::Vpidmin, "p.u.", "V_\\mathrm{PI}^{\\min}", "Minimum PI regulator output"},
          }},
          .buses          = {{
              {St2cBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {St2cSignalInputs::ir, "Machine terminal current, real component, system base"},
              {St2cSignalInputs::ii, "Machine terminal current, imaginary component, system base"},
              {St2cSignalInputs::ifd, "Machine field current"},
              {St2cSignalInputs::vref, "Voltage-control reference"},
              {St2cSignalInputs::vs, "Stabilizer input signal"},
              {St2cSignalInputs::vuel, "Under-excitation limiter input"},
              {St2cSignalInputs::voel, "Over-excitation limiter input"},
              {St2cSignalInputs::vscl, "Stator-current limiter summation input"},
              {St2cSignalInputs::vscluel, "Stator-current limiter under-excitation gate input"},
              {St2cSignalInputs::vscloel, "Stator-current limiter over-excitation gate input"},
          }},
          .outputs        = {{
              {St2cSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {St2cMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {St2cMonitorableVariables::vr, "p.u.", "Regulator output"},
              {St2cMonitorableVariables::vpi, "p.u.", "Limited PI regulator output"},
              {St2cMonitorableVariables::vb, "p.u.", "Rectified source voltage"},
          }},
          .initial_values = {{
              {St2cInitialValues::efd, "p.u.", "Field-voltage output"},
              {St2cInitialValues::ir, "p.u.", "Machine terminal current, real component"},
              {St2cInitialValues::ii, "p.u.", "Machine terminal current, imaginary component"},
              {St2cInitialValues::ifd, "p.u.", "Machine field current"},
              {St2cInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {St2cInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {St2cInitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {St2cInitialValues::vscl, "p.u.", "Stator-current limiter summation input"},
              {St2cInitialValues::vscluel, "p.u.", "Stator-current limiter under-excitation gate input"},
              {St2cInitialValues::vscloel, "p.u.", "Stator-current limiter over-excitation gate input"},
              {St2cInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(ST2C_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
