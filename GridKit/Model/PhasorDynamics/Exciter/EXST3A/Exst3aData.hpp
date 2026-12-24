/**
 * @file Exst3aData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the EXST3A exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the EXST3A exciter model.
      enum class Exst3aParameters : size_t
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
        VbMax,     ///< \f$V_B^{\max}\f$ Maximum rectified source voltage
        Kc,        ///< \f$K_C\f$ Rectifier loading factor
        Xl,        ///< \f$X_L\f$ Potential source reactance
        VgMax,     ///< \f$V_G^{\max}\f$ Maximum field-voltage feedback
        ThetaPDeg, ///< \f$\theta_P\f$ Potential source phase angle
      };

      /// Buses for the EXST3A exciter model.
      enum class Exst3aBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the EXST3A exciter model.
      enum class Exst3aSignalInputs : size_t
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

      /// Signal outputs for the EXST3A exciter model.
      enum class Exst3aSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Exst3aMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        vr,  ///< Inner regulator output
        vb,  ///< Limited rectified source voltage
        vi,  ///< Limited voltage error
      };

      /// Initial values for the EXST3A exciter model.
      enum class Exst3aInitialValues : size_t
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
       * @brief Model data for EXST3A: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Exst3a
       */
      template <typename real_type, typename index_type>
      using Exst3aData =
          ComponentData<real_type,
                        index_type,
                        Exst3aParameters,
                        Exst3aBuses,
                        Exst3aSignalInputs,
                        Exst3aSignalOutputs,
                        Exst3aMonitorableVariables,
                        Exst3aInitialValues>;

      /// Type of the manifest of the EXST3A data
      using Exst3aManifest = ComponentManifest<Exst3aParameters,
                                               Exst3aBuses,
                                               Exst3aSignalInputs,
                                               Exst3aSignalOutputs,
                                               Exst3aMonitorableVariables,
                                               Exst3aInitialValues>;

      /// Units, symbols and descriptions of the EXST3A data
      inline constexpr Exst3aManifest EXST3A_MANIFEST{
          .class_name     = "Exst3a",
          .description    = "IEEE type ST3 compound-source static excitation-system model with a speed-dependent source",
          .parameters     = {{
              {Exst3aParameters::mva, "MVA", "S^\\mathrm{rate}", "Machine power base"},
              {Exst3aParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Exst3aParameters::ViMax, "p.u.", "V_I^{\\max}", "Maximum voltage error"},
              {Exst3aParameters::ViMin, "p.u.", "V_I^{\\min}", "Minimum voltage error"},
              {Exst3aParameters::Kj, "p.u.", "K_J", "Voltage-regulator gain"},
              {Exst3aParameters::Tc, "s", "T_C", "Lead-lag numerator time constant"},
              {Exst3aParameters::Tb, "s", "T_B", "Lead-lag denominator time constant"},
              {Exst3aParameters::Ka, "p.u.", "K_A", "Inner regulator gain"},
              {Exst3aParameters::Ta, "s", "T_A", "Inner regulator time constant"},
              {Exst3aParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum inner regulator output"},
              {Exst3aParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum inner regulator output"},
              {Exst3aParameters::Kg, "p.u.", "K_G", "Field-voltage feedback gain"},
              {Exst3aParameters::Kp, "p.u.", "K_P", "Potential source gain"},
              {Exst3aParameters::Ki, "p.u.", "K_I", "Current source gain"},
              {Exst3aParameters::VbMax, "p.u.", "V_B^{\\max}", "Maximum rectified source voltage"},
              {Exst3aParameters::Kc, "p.u.", "K_C", "Rectifier loading factor"},
              {Exst3aParameters::Xl, "p.u.", "X_L", "Potential source reactance"},
              {Exst3aParameters::VgMax, "p.u.", "V_G^{\\max}", "Maximum field-voltage feedback"},
              {Exst3aParameters::ThetaPDeg, "deg", "\\theta_P", "Potential source phase angle"},
          }},
          .buses          = {{
              {Exst3aBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Exst3aSignalInputs::speed, "Machine speed deviation"},
              {Exst3aSignalInputs::ir, "Machine terminal current, real component, system base"},
              {Exst3aSignalInputs::ii, "Machine terminal current, imaginary component, system base"},
              {Exst3aSignalInputs::ifd, "Machine field current"},
              {Exst3aSignalInputs::vref, "Voltage-control reference"},
              {Exst3aSignalInputs::vs, "Stabilizer input signal"},
              {Exst3aSignalInputs::vuel, "Under-excitation limiter input"},
              {Exst3aSignalInputs::voel, "Over-excitation limiter input"},
          }},
          .outputs        = {{
              {Exst3aSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Exst3aMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Exst3aMonitorableVariables::vr, "p.u.", "Inner regulator output"},
              {Exst3aMonitorableVariables::vb, "p.u.", "Limited rectified source voltage"},
              {Exst3aMonitorableVariables::vi, "p.u.", "Limited voltage error"},
          }},
          .initial_values = {{
              {Exst3aInitialValues::efd, "p.u.", "Field-voltage output"},
              {Exst3aInitialValues::speed, "p.u.", "Machine speed deviation"},
              {Exst3aInitialValues::ir, "p.u.", "Machine terminal current, real component"},
              {Exst3aInitialValues::ii, "p.u.", "Machine terminal current, imaginary component"},
              {Exst3aInitialValues::ifd, "p.u.", "Machine field current"},
              {Exst3aInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Exst3aInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {Exst3aInitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {Exst3aInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(EXST3A_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
