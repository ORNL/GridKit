/**
 * @file Esst2aData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the ESST2A exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the ESST2A exciter model.
      enum class Esst2aParameters : size_t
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
        UEL,    ///< \f$I_\mathrm{uel}\f$ Under-excitation limiter input location
        Tb,     ///< \f$T_B\f$ Lead-lag denominator time constant
        Tc,     ///< \f$T_C\f$ Lead-lag numerator time constant
      };

      /// Buses for the ESST2A exciter model.
      enum class Esst2aBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the ESST2A exciter model.
      enum class Esst2aSignalInputs : size_t
      {
        ir,   ///< Optional machine terminal current, real component signal ID
        ii,   ///< Optional machine terminal current, imaginary component signal ID
        ifd,  ///< Optional machine field current signal ID
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional stabilizer input signal signal ID
        vuel, ///< Optional under-excitation limiter input signal ID
      };

      /// Signal outputs for the ESST2A exciter model.
      enum class Esst2aSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Esst2aMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        vr,  ///< Voltage-regulator output
        vb,  ///< Rectified source voltage
      };

      /// Initial values for the ESST2A exciter model.
      enum class Esst2aInitialValues : size_t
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
       * @brief Model data for ESST2A: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Esst2a
       */
      template <typename real_type, typename index_type>
      using Esst2aData =
          ComponentData<real_type,
                        index_type,
                        Esst2aParameters,
                        Esst2aBuses,
                        Esst2aSignalInputs,
                        Esst2aSignalOutputs,
                        Esst2aMonitorableVariables,
                        Esst2aInitialValues>;

      /// Type of the manifest of the ESST2A data
      using Esst2aManifest = ComponentManifest<Esst2aParameters,
                                               Esst2aBuses,
                                               Esst2aSignalInputs,
                                               Esst2aSignalOutputs,
                                               Esst2aMonitorableVariables,
                                               Esst2aInitialValues>;

      /// Units, symbols and descriptions of the ESST2A data
      inline constexpr Esst2aManifest ESST2A_MANIFEST{
          .class_name     = "Esst2a",
          .description    = "IEEE ST2A compound-source static excitation-system model",
          .parameters     = {{
              {Esst2aParameters::mva, "MVA", "S^\\mathrm{rate}", "Machine power base"},
              {Esst2aParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Esst2aParameters::Ka, "p.u.", "K_A", "Voltage-regulator gain"},
              {Esst2aParameters::Ta, "s", "T_A", "Voltage-regulator time constant"},
              {Esst2aParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum voltage-regulator output"},
              {Esst2aParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum voltage-regulator output"},
              {Esst2aParameters::Ke, "p.u.", "K_E", "Exciter field resistance constant"},
              {Esst2aParameters::Te, "s", "T_E", "Exciter time constant"},
              {Esst2aParameters::Kf, "p.u.", "K_F", "Rate feedback gain"},
              {Esst2aParameters::Tf, "s", "T_F", "Rate feedback time constant"},
              {Esst2aParameters::Kp, "p.u.", "K_P", "Potential source gain"},
              {Esst2aParameters::Ki, "p.u.", "K_I", "Current source gain"},
              {Esst2aParameters::Kc, "p.u.", "K_C", "Rectifier loading factor"},
              {Esst2aParameters::Efdmax, "p.u.", "E_\\mathrm{fd}^{\\max}", "Maximum field voltage"},
              {Esst2aParameters::UEL, "integer", "I_\\mathrm{uel}", "Under-excitation limiter input location"},
              {Esst2aParameters::Tb, "s", "T_B", "Lead-lag denominator time constant"},
              {Esst2aParameters::Tc, "s", "T_C", "Lead-lag numerator time constant"},
          }},
          .buses          = {{
              {Esst2aBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Esst2aSignalInputs::ir, "Machine terminal current, real component, system base"},
              {Esst2aSignalInputs::ii, "Machine terminal current, imaginary component, system base"},
              {Esst2aSignalInputs::ifd, "Machine field current"},
              {Esst2aSignalInputs::vref, "Voltage-control reference"},
              {Esst2aSignalInputs::vs, "Stabilizer input signal"},
              {Esst2aSignalInputs::vuel, "Under-excitation limiter input"},
          }},
          .outputs        = {{
              {Esst2aSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Esst2aMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Esst2aMonitorableVariables::vr, "p.u.", "Voltage-regulator output"},
              {Esst2aMonitorableVariables::vb, "p.u.", "Rectified source voltage"},
          }},
          .initial_values = {{
              {Esst2aInitialValues::efd, "p.u.", "Field-voltage output"},
              {Esst2aInitialValues::ir, "p.u.", "Machine terminal current, real component"},
              {Esst2aInitialValues::ii, "p.u.", "Machine terminal current, imaginary component"},
              {Esst2aInitialValues::ifd, "p.u.", "Machine field current"},
              {Esst2aInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Esst2aInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {Esst2aInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(ESST2A_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
