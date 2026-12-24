/**
 * @file Exst2aData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the EXST2A exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the EXST2A exciter model.
      enum class Exst2aParameters : size_t
      {
        mva,    ///< \f$S^\mathrm{rate}\f$ Machine power base
        Tr,     ///< \f$T_R\f$ Voltage transducer time constant
        Ka,     ///< \f$K_A\f$ Voltage-regulator gain
        Ta,     ///< \f$T_A\f$ Voltage-regulator time constant
        Vrmax,  ///< \f$V_R^{\max}\f$ Maximum voltage-regulator output
        Vrmin,  ///< \f$V_R^{\min}\f$ Minimum voltage-regulator output
        Ke,     ///< \f$K_E\f$ Exciter field resistance constant
        Te,     ///< \f$T_E\f$ Exciter time constant
        Kf,     ///< \f$K_F\f$ Rate feedback gain
        Tf,     ///< \f$T_F\f$ Rate feedback time constant
        Kp,     ///< \f$K_P\f$ Potential source gain
        Ki,     ///< \f$K_I\f$ Current source gain
        Kc,     ///< \f$K_C\f$ Rectifier loading factor
        Efdmax, ///< \f$E_\mathrm{fd}^{\max}\f$ Maximum field voltage
        Tb,     ///< \f$T_B\f$ Lead-lag denominator time constant
        Tc,     ///< \f$T_C\f$ Lead-lag numerator time constant
      };

      /// Buses for the EXST2A exciter model.
      enum class Exst2aBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the EXST2A exciter model.
      enum class Exst2aSignalInputs : size_t
      {
        ir,   ///< Optional machine terminal current, real component signal ID
        ii,   ///< Optional machine terminal current, imaginary component signal ID
        ifd,  ///< Optional machine field current signal ID
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional stabilizer input signal signal ID
        vuel, ///< Optional under-excitation limiter input signal ID
        voel, ///< Optional over-excitation limiter input signal ID
      };

      /// Signal outputs for the EXST2A exciter model.
      enum class Exst2aSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Exst2aMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        vr,  ///< Voltage-regulator output
        vb,  ///< Rectified source voltage
      };

      /// Initial values for the EXST2A exciter model.
      enum class Exst2aInitialValues : size_t
      {
        efd,  ///< Field-voltage output
        ir,   ///< Machine terminal current, real component
        ii,   ///< Machine terminal current, imaginary component
        ifd,  ///< Machine field current
        vs,   ///< Stabilizer input signal
        vuel, ///< Under-excitation limiter input
        voel, ///< Over-excitation limiter input
        vref, ///< Voltage-control reference
      };

      /**
       * @brief Model data for EXST2A: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Exst2a
       */
      template <typename real_type, typename index_type>
      using Exst2aData =
          ComponentData<real_type,
                        index_type,
                        Exst2aParameters,
                        Exst2aBuses,
                        Exst2aSignalInputs,
                        Exst2aSignalOutputs,
                        Exst2aMonitorableVariables,
                        Exst2aInitialValues>;

      /// Type of the manifest of the EXST2A data
      using Exst2aManifest = ComponentManifest<Exst2aParameters,
                                               Exst2aBuses,
                                               Exst2aSignalInputs,
                                               Exst2aSignalOutputs,
                                               Exst2aMonitorableVariables,
                                               Exst2aInitialValues>;

      /// Units, symbols and descriptions of the EXST2A data
      inline constexpr Exst2aManifest EXST2A_MANIFEST{
          .class_name     = "Exst2a",
          .description    = "Modified IEEE type ST2 compound-source static excitation-system model",
          .parameters     = {{
              {Exst2aParameters::mva, "MVA", "S^\\mathrm{rate}", "Machine power base"},
              {Exst2aParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Exst2aParameters::Ka, "p.u.", "K_A", "Voltage-regulator gain"},
              {Exst2aParameters::Ta, "s", "T_A", "Voltage-regulator time constant"},
              {Exst2aParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum voltage-regulator output"},
              {Exst2aParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum voltage-regulator output"},
              {Exst2aParameters::Ke, "p.u.", "K_E", "Exciter field resistance constant"},
              {Exst2aParameters::Te, "s", "T_E", "Exciter time constant"},
              {Exst2aParameters::Kf, "p.u.", "K_F", "Rate feedback gain"},
              {Exst2aParameters::Tf, "s", "T_F", "Rate feedback time constant"},
              {Exst2aParameters::Kp, "p.u.", "K_P", "Potential source gain"},
              {Exst2aParameters::Ki, "p.u.", "K_I", "Current source gain"},
              {Exst2aParameters::Kc, "p.u.", "K_C", "Rectifier loading factor"},
              {Exst2aParameters::Efdmax, "p.u.", "E_\\mathrm{fd}^{\\max}", "Maximum field voltage"},
              {Exst2aParameters::Tb, "s", "T_B", "Lead-lag denominator time constant"},
              {Exst2aParameters::Tc, "s", "T_C", "Lead-lag numerator time constant"},
          }},
          .buses          = {{
              {Exst2aBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Exst2aSignalInputs::ir, "Machine terminal current, real component, system base"},
              {Exst2aSignalInputs::ii, "Machine terminal current, imaginary component, system base"},
              {Exst2aSignalInputs::ifd, "Machine field current"},
              {Exst2aSignalInputs::vref, "Voltage-control reference"},
              {Exst2aSignalInputs::vs, "Stabilizer input signal"},
              {Exst2aSignalInputs::vuel, "Under-excitation limiter input"},
              {Exst2aSignalInputs::voel, "Over-excitation limiter input"},
          }},
          .outputs        = {{
              {Exst2aSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Exst2aMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Exst2aMonitorableVariables::vr, "p.u.", "Voltage-regulator output"},
              {Exst2aMonitorableVariables::vb, "p.u.", "Rectified source voltage"},
          }},
          .initial_values = {{
              {Exst2aInitialValues::efd, "p.u.", "Field-voltage output"},
              {Exst2aInitialValues::ir, "p.u.", "Machine terminal current, real component"},
              {Exst2aInitialValues::ii, "p.u.", "Machine terminal current, imaginary component"},
              {Exst2aInitialValues::ifd, "p.u.", "Machine field current"},
              {Exst2aInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Exst2aInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {Exst2aInitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {Exst2aInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(EXST2A_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
