/**
 * @file Exst3Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the EXST3 exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the EXST3 exciter model.
      enum class Exst3Parameters : size_t
      {
        mva,       ///< \f$S^\mathrm{rate}\f$ Machine power base
        Tr,        ///< \f$T_R\f$ Voltage transducer time constant
        ViMax,     ///< \f$V_I^{\max}\f$ Maximum voltage error
        ViMin,     ///< \f$V_I^{\min}\f$ Minimum voltage error
        Kj,        ///< \f$K_J\f$ Voltage-regulator gain
        Tc,        ///< \f$T_C\f$ Lead-lag numerator time constant
        Tb,        ///< \f$T_B\f$ Lead-lag denominator time constant
        Ka,        ///< \f$K_A\f$ Inner regulator gain
        Ta,        ///< \f$T_A\f$ Inner regulator time constant
        Vrmax,     ///< \f$V_R^{\max}\f$ Maximum inner regulator output
        Vrmin,     ///< \f$V_R^{\min}\f$ Minimum inner regulator output
        Kg,        ///< \f$K_G\f$ Field-voltage feedback gain
        Kp,        ///< \f$K_P\f$ Potential source gain
        Ki,        ///< \f$K_I\f$ Current source gain
        Efdmax,    ///< \f$E_\mathrm{fd}^{\max}\f$ Maximum field voltage
        Kc,        ///< \f$K_C\f$ Rectifier loading factor
        Xl,        ///< \f$X_L\f$ Potential source reactance
        VgMax,     ///< \f$V_G^{\max}\f$ Maximum field-voltage feedback
        ThetaPDeg, ///< \f$\theta_P\f$ Potential source phase angle
        Spdmlt,    ///< \f$s_\mathrm{spd}\f$ Speed-multiplier flag
      };

      /// Buses for the EXST3 exciter model.
      enum class Exst3Buses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the EXST3 exciter model.
      enum class Exst3SignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        ir,    ///< Optional machine terminal current, real component signal ID
        ii,    ///< Optional machine terminal current, imaginary component signal ID
        ifd,   ///< Optional machine field current signal ID
        vref,  ///< Optional voltage-control reference signal ID
        vs,    ///< Optional stabilizer input signal signal ID
        vuel,  ///< Optional under-excitation limiter input signal ID
        voel,  ///< Optional over-excitation limiter input signal ID
      };

      /// Signal outputs for the EXST3 exciter model.
      enum class Exst3SignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Exst3MonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        vr,  ///< Inner regulator output
        vb,  ///< Rectified source voltage
        vi,  ///< Limited voltage error
      };

      /// Initial values for the EXST3 exciter model.
      enum class Exst3InitialValues : size_t
      {
        efd,   ///< Field-voltage output
        speed, ///< Machine speed deviation
        ir,    ///< Machine terminal current, real component
        ii,    ///< Machine terminal current, imaginary component
        ifd,   ///< Machine field current
        vs,    ///< Stabilizer input signal
        vuel,  ///< Under-excitation limiter input
        voel,  ///< Over-excitation limiter input
        vref,  ///< Voltage-control reference
      };

      /**
       * @brief Model data for EXST3: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Exst3
       */
      template <typename real_type, typename index_type>
      using Exst3Data =
          ComponentData<real_type,
                        index_type,
                        Exst3Parameters,
                        Exst3Buses,
                        Exst3SignalInputs,
                        Exst3SignalOutputs,
                        Exst3MonitorableVariables,
                        Exst3InitialValues>;

      /// Type of the manifest of the EXST3 data
      using Exst3Manifest = ComponentManifest<Exst3Parameters,
                                              Exst3Buses,
                                              Exst3SignalInputs,
                                              Exst3SignalOutputs,
                                              Exst3MonitorableVariables,
                                              Exst3InitialValues>;

      /// Units, symbols and descriptions of the EXST3 data
      inline constexpr Exst3Manifest EXST3_MANIFEST{
          .class_name     = "Exst3",
          .description    = "IEEE type ST3 compound-source static excitation-system model with an inner field-voltage regulator",
          .parameters     = {{
              {Exst3Parameters::mva, "MVA", "S^\\mathrm{rate}", "Machine power base"},
              {Exst3Parameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Exst3Parameters::ViMax, "p.u.", "V_I^{\\max}", "Maximum voltage error"},
              {Exst3Parameters::ViMin, "p.u.", "V_I^{\\min}", "Minimum voltage error"},
              {Exst3Parameters::Kj, "p.u.", "K_J", "Voltage-regulator gain"},
              {Exst3Parameters::Tc, "s", "T_C", "Lead-lag numerator time constant"},
              {Exst3Parameters::Tb, "s", "T_B", "Lead-lag denominator time constant"},
              {Exst3Parameters::Ka, "p.u.", "K_A", "Inner regulator gain"},
              {Exst3Parameters::Ta, "s", "T_A", "Inner regulator time constant"},
              {Exst3Parameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum inner regulator output"},
              {Exst3Parameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum inner regulator output"},
              {Exst3Parameters::Kg, "p.u.", "K_G", "Field-voltage feedback gain"},
              {Exst3Parameters::Kp, "p.u.", "K_P", "Potential source gain"},
              {Exst3Parameters::Ki, "p.u.", "K_I", "Current source gain"},
              {Exst3Parameters::Efdmax, "p.u.", "E_\\mathrm{fd}^{\\max}", "Maximum field voltage"},
              {Exst3Parameters::Kc, "p.u.", "K_C", "Rectifier loading factor"},
              {Exst3Parameters::Xl, "p.u.", "X_L", "Potential source reactance"},
              {Exst3Parameters::VgMax, "p.u.", "V_G^{\\max}", "Maximum field-voltage feedback"},
              {Exst3Parameters::ThetaPDeg, "deg", "\\theta_P", "Potential source phase angle"},
              {Exst3Parameters::Spdmlt, "boolean", "s_\\mathrm{spd}", "Speed-multiplier flag"},
          }},
          .buses          = {{
              {Exst3Buses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Exst3SignalInputs::speed, "Machine speed deviation"},
              {Exst3SignalInputs::ir, "Machine terminal current, real component, system base"},
              {Exst3SignalInputs::ii, "Machine terminal current, imaginary component, system base"},
              {Exst3SignalInputs::ifd, "Machine field current"},
              {Exst3SignalInputs::vref, "Voltage-control reference"},
              {Exst3SignalInputs::vs, "Stabilizer input signal"},
              {Exst3SignalInputs::vuel, "Under-excitation limiter input"},
              {Exst3SignalInputs::voel, "Over-excitation limiter input"},
          }},
          .outputs        = {{
              {Exst3SignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Exst3MonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Exst3MonitorableVariables::vr, "p.u.", "Inner regulator output"},
              {Exst3MonitorableVariables::vb, "p.u.", "Rectified source voltage"},
              {Exst3MonitorableVariables::vi, "p.u.", "Limited voltage error"},
          }},
          .initial_values = {{
              {Exst3InitialValues::efd, "p.u.", "Field-voltage output"},
              {Exst3InitialValues::speed, "p.u.", "Machine speed deviation"},
              {Exst3InitialValues::ir, "p.u.", "Machine terminal current, real component"},
              {Exst3InitialValues::ii, "p.u.", "Machine terminal current, imaginary component"},
              {Exst3InitialValues::ifd, "p.u.", "Machine field current"},
              {Exst3InitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Exst3InitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {Exst3InitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {Exst3InitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(EXST3_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
