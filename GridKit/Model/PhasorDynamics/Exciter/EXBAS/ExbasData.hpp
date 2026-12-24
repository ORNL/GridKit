/**
 * @file ExbasData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the EXBAS exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the EXBAS exciter model.
      enum class ExbasParameters : size_t
      {
        Tr,    ///< \f$T_R\f$ Voltage transducer time constant
        Kp,    ///< \f$K_P\f$ Regulator proportional gain
        Ki,    ///< \f$K_I\f$ Regulator integral gain
        Ka,    ///< \f$K_A\f$ Bridge gain
        Ta,    ///< \f$T_A\f$ Bridge time constant
        Tb,    ///< \f$T_B\f$ Lead-lag denominator time constant
        Tc,    ///< \f$T_C\f$ Lead-lag numerator time constant
        Vrmax, ///< \f$V_R^{\max}\f$ Maximum bridge output
        Vrmin, ///< \f$V_R^{\min}\f$ Minimum bridge output
        Kf,    ///< \f$K_F\f$ Rate feedback gain
        Tf,    ///< \f$T_F\f$ Rate feedback time constant
        Tf1,   ///< \f$T_\mathrm{F1}\f$ Feedback lead time constant
        Tf2,   ///< \f$T_\mathrm{F2}\f$ Feedback lag time constant
        Ke,    ///< \f$K_E\f$ Exciter field resistance constant
        Te,    ///< \f$T_E\f$ Exciter time constant
        Kc,    ///< \f$K_C\f$ Rectifier loading factor
        Kd,    ///< \f$K_D\f$ Demagnetizing factor
        E1,    ///< \f$E_1\f$ First saturation voltage point
        SE1,   ///< \f$S_E(E_1)\f$ Saturation coefficient at E1
        E2,    ///< \f$E_2\f$ Second saturation voltage point
        SE2,   ///< \f$S_E(E_2)\f$ Saturation coefficient at E2
      };

      /// Buses for the EXBAS exciter model.
      enum class ExbasBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the EXBAS exciter model.
      enum class ExbasSignalInputs : size_t
      {
        ifd,  ///< Optional machine field current signal ID
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional stabilizer input signal signal ID
        vuel, ///< Optional under-excitation limiter input signal ID
        voel, ///< Optional over-excitation limiter input signal ID
      };

      /// Signal outputs for the EXBAS exciter model.
      enum class ExbasSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class ExbasMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        ve,  ///< Exciter voltage behind commutation
        vr,  ///< Bridge output
        vfe, ///< Exciter field-current feedback
      };

      /// Initial values for the EXBAS exciter model.
      enum class ExbasInitialValues : size_t
      {
        efd,  ///< Field-voltage output
        ifd,  ///< Machine field current
        vs,   ///< Stabilizer input signal
        vuel, ///< Under-excitation limiter input
        voel, ///< Over-excitation limiter input
        vref, ///< Voltage-control reference
        ve,   ///< Exciter voltage behind commutation
      };

      /**
       * @brief Model data for EXBAS: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Exbas
       */
      template <typename real_type, typename index_type>
      using ExbasData =
          ComponentData<real_type,
                        index_type,
                        ExbasParameters,
                        ExbasBuses,
                        ExbasSignalInputs,
                        ExbasSignalOutputs,
                        ExbasMonitorableVariables,
                        ExbasInitialValues>;

      /// Type of the manifest of the EXBAS data
      using ExbasManifest = ComponentManifest<ExbasParameters,
                                              ExbasBuses,
                                              ExbasSignalInputs,
                                              ExbasSignalOutputs,
                                              ExbasMonitorableVariables,
                                              ExbasInitialValues>;

      /// Units, symbols and descriptions of the EXBAS data
      inline constexpr ExbasManifest EXBAS_MANIFEST{
          .class_name     = "Exbas",
          .description    = "Basler static voltage regulator feeding a DC or AC rotating exciter",
          .parameters     = {{
              {ExbasParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {ExbasParameters::Kp, "p.u.", "K_P", "Regulator proportional gain"},
              {ExbasParameters::Ki, "p.u./s", "K_I", "Regulator integral gain"},
              {ExbasParameters::Ka, "p.u.", "K_A", "Bridge gain"},
              {ExbasParameters::Ta, "s", "T_A", "Bridge time constant"},
              {ExbasParameters::Tb, "s", "T_B", "Lead-lag denominator time constant"},
              {ExbasParameters::Tc, "s", "T_C", "Lead-lag numerator time constant"},
              {ExbasParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum bridge output"},
              {ExbasParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum bridge output"},
              {ExbasParameters::Kf, "p.u.", "K_F", "Rate feedback gain"},
              {ExbasParameters::Tf, "s", "T_F", "Rate feedback time constant"},
              {ExbasParameters::Tf1, "s", "T_\\mathrm{F1}", "Feedback lead time constant"},
              {ExbasParameters::Tf2, "s", "T_\\mathrm{F2}", "Feedback lag time constant"},
              {ExbasParameters::Ke, "p.u.", "K_E", "Exciter field resistance constant"},
              {ExbasParameters::Te, "s", "T_E", "Exciter time constant"},
              {ExbasParameters::Kc, "p.u.", "K_C", "Rectifier loading factor"},
              {ExbasParameters::Kd, "p.u.", "K_D", "Demagnetizing factor"},
              {ExbasParameters::E1, "p.u.", "E_1", "First saturation voltage point"},
              {ExbasParameters::SE1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
              {ExbasParameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
              {ExbasParameters::SE2, "p.u.", "S_E(E_2)", "Saturation coefficient at E2"},
          }},
          .buses          = {{
              {ExbasBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {ExbasSignalInputs::ifd, "Machine field current"},
              {ExbasSignalInputs::vref, "Voltage-control reference"},
              {ExbasSignalInputs::vs, "Stabilizer input signal"},
              {ExbasSignalInputs::vuel, "Under-excitation limiter input"},
              {ExbasSignalInputs::voel, "Over-excitation limiter input"},
          }},
          .outputs        = {{
              {ExbasSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {ExbasMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {ExbasMonitorableVariables::ve, "p.u.", "Exciter voltage behind commutation"},
              {ExbasMonitorableVariables::vr, "p.u.", "Bridge output"},
              {ExbasMonitorableVariables::vfe, "p.u.", "Exciter field-current feedback"},
          }},
          .initial_values = {{
              {ExbasInitialValues::efd, "p.u.", "Field-voltage output"},
              {ExbasInitialValues::ifd, "p.u.", "Machine field current"},
              {ExbasInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {ExbasInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {ExbasInitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {ExbasInitialValues::vref, "p.u.", "Voltage-control reference"},
              {ExbasInitialValues::ve, "p.u.", "Exciter voltage behind commutation"},
          }},
      };

      static_assert(EXBAS_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
