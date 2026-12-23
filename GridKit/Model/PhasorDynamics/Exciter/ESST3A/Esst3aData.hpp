/**
 * @file Esst3aData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the ESST3A exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the ESST3A exciter model.
      enum class Esst3aParameters : size_t
      {
        mva,       ///< \f$S^\mathrm{rate}\f$ Machine power base
        Tr,        ///< \f$T_R\f$ Voltage transducer time constant
        ViMax,     ///< \f$V_I^{\max}\f$ Maximum voltage error
        ViMin,     ///< \f$V_I^{\min}\f$ Minimum voltage error
        Km,        ///< \f$K_M\f$ Inner regulator gain
        Tc,        ///< \f$T_C\f$ Lead-lag numerator time constant
        Tb,        ///< \f$T_B\f$ Lead-lag denominator time constant
        Ka,        ///< \f$K_A\f$ Voltage-regulator gain
        Ta,        ///< \f$T_A\f$ Voltage-regulator time constant
        Vrmax,     ///< \f$V_R^{\max}\f$ Maximum voltage-regulator output
        Vrmin,     ///< \f$V_R^{\min}\f$ Minimum voltage-regulator output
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
      };

      /// Buses for the ESST3A exciter model.
      enum class Esst3aBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the ESST3A exciter model.
      enum class Esst3aSignalInputs : size_t
      {
        ir,   ///< Optional machine terminal current, real component signal ID
        ii,   ///< Optional machine terminal current, imaginary component signal ID
        ifd,  ///< Optional machine field current signal ID
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional stabilizer input signal signal ID
        vuel, ///< Optional under-excitation limiter input signal ID
      };

      /// Signal outputs for the ESST3A exciter model.
      enum class Esst3aSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Esst3aMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        vm,  ///< Inner regulator output
        vr,  ///< Voltage-regulator output
        vb,  ///< Rectified source voltage
      };

      /// Initial values for the ESST3A exciter model.
      enum class Esst3aInitialValues : size_t
      {
        efd,  ///< Field-voltage output
        ir,   ///< Machine terminal current, real component
        ii,   ///< Machine terminal current, imaginary component
        ifd,  ///< Machine field current
        vs,   ///< Stabilizer input signal
        vuel, ///< Under-excitation limiter input
        vref, ///< Voltage-control reference
      };

      /**
       * @brief Model data for ESST3A: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Esst3a
       */
      template <typename real_type, typename index_type>
      using Esst3aData =
          ComponentData<real_type,
                        index_type,
                        Esst3aParameters,
                        Esst3aBuses,
                        Esst3aSignalInputs,
                        Esst3aSignalOutputs,
                        Esst3aMonitorableVariables,
                        Esst3aInitialValues>;

      /// Type of the manifest of the ESST3A data
      using Esst3aManifest = ComponentManifest<Esst3aParameters,
                                               Esst3aBuses,
                                               Esst3aSignalInputs,
                                               Esst3aSignalOutputs,
                                               Esst3aMonitorableVariables,
                                               Esst3aInitialValues>;

      /// Units, symbols and descriptions of the ESST3A data
      inline constexpr Esst3aManifest ESST3A_MANIFEST{
          .class_name     = "Esst3a",
          .description    = "IEEE ST3A compound-source static excitation-system model with an inner field-voltage regulator",
          .parameters     = {{
              {Esst3aParameters::mva, "MVA", "S^\\mathrm{rate}", "Machine power base"},
              {Esst3aParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Esst3aParameters::ViMax, "p.u.", "V_I^{\\max}", "Maximum voltage error"},
              {Esst3aParameters::ViMin, "p.u.", "V_I^{\\min}", "Minimum voltage error"},
              {Esst3aParameters::Km, "p.u.", "K_M", "Inner regulator gain"},
              {Esst3aParameters::Tc, "s", "T_C", "Lead-lag numerator time constant"},
              {Esst3aParameters::Tb, "s", "T_B", "Lead-lag denominator time constant"},
              {Esst3aParameters::Ka, "p.u.", "K_A", "Voltage-regulator gain"},
              {Esst3aParameters::Ta, "s", "T_A", "Voltage-regulator time constant"},
              {Esst3aParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum voltage-regulator output"},
              {Esst3aParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum voltage-regulator output"},
              {Esst3aParameters::Kg, "p.u.", "K_G", "Field-voltage feedback gain"},
              {Esst3aParameters::Kp, "p.u.", "K_P", "Potential source gain"},
              {Esst3aParameters::Ki, "p.u.", "K_I", "Current source gain"},
              {Esst3aParameters::VbMax, "p.u.", "V_B^{\\max}", "Maximum rectified source voltage"},
              {Esst3aParameters::Kc, "p.u.", "K_C", "Rectifier loading factor"},
              {Esst3aParameters::Xl, "p.u.", "X_L", "Potential source reactance"},
              {Esst3aParameters::VgMax, "p.u.", "V_G^{\\max}", "Maximum field-voltage feedback"},
              {Esst3aParameters::ThetaPDeg, "deg", "\\theta_P", "Potential source phase angle"},
              {Esst3aParameters::Tm, "s", "T_M", "Inner regulator time constant"},
              {Esst3aParameters::VmMax, "p.u.", "V_M^{\\max}", "Maximum inner regulator output"},
              {Esst3aParameters::VmMin, "p.u.", "V_M^{\\min}", "Minimum inner regulator output"},
          }},
          .buses          = {{
              {Esst3aBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Esst3aSignalInputs::ir, "Machine terminal current, real component, system base"},
              {Esst3aSignalInputs::ii, "Machine terminal current, imaginary component, system base"},
              {Esst3aSignalInputs::ifd, "Machine field current"},
              {Esst3aSignalInputs::vref, "Voltage-control reference"},
              {Esst3aSignalInputs::vs, "Stabilizer input signal"},
              {Esst3aSignalInputs::vuel, "Under-excitation limiter input"},
          }},
          .outputs        = {{
              {Esst3aSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Esst3aMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Esst3aMonitorableVariables::vm, "p.u.", "Inner regulator output"},
              {Esst3aMonitorableVariables::vr, "p.u.", "Voltage-regulator output"},
              {Esst3aMonitorableVariables::vb, "p.u.", "Rectified source voltage"},
          }},
          .initial_values = {{
              {Esst3aInitialValues::efd, "p.u.", "Field-voltage output"},
              {Esst3aInitialValues::ir, "p.u.", "Machine terminal current, real component"},
              {Esst3aInitialValues::ii, "p.u.", "Machine terminal current, imaginary component"},
              {Esst3aInitialValues::ifd, "p.u.", "Machine field current"},
              {Esst3aInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Esst3aInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {Esst3aInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(ESST3A_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
