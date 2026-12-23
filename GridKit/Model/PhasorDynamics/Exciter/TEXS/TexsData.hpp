/**
 * @file TexsData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the TEXS exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the TEXS exciter model.
      enum class TexsParameters : size_t
      {
        Tr,    ///< \f$T_R\f$ Voltage transducer time constant
        Kvp,   ///< \f$K_\mathrm{VP}\f$ Voltage-regulator proportional gain
        Kvi,   ///< \f$K_\mathrm{VI}\f$ Voltage-regulator integral gain
        Kvd,   ///< \f$K_\mathrm{VD}\f$ Voltage-regulator derivative gain
        Tvd,   ///< \f$T_\mathrm{VD}\f$ Voltage-regulator derivative time constant
        ViMax, ///< \f$V_I^{\max}\f$ Voltage-regulator input limit
        Kff,   ///< \f$K_\mathrm{FF}\f$ Feedforward gain
        Km,    ///< \f$K_M\f$ DC converter gain
        Vrmax, ///< \f$V_R^{\max}\f$ Maximum control element output
        Vrmin, ///< \f$V_R^{\min}\f$ Minimum control element output
        Kg,    ///< \f$K_G\f$ Field-current regulator feedback gain
        Tg,    ///< \f$T_G\f$ Field-current feedback time constant
        Kcl,   ///< \f$K_\mathrm{CL}\f$ Field-current limit setpoint gain
        Klr,   ///< \f$K_\mathrm{LR}\f$ Gain on field-current limit
        Ilr,   ///< \f$I_\mathrm{LR}\f$ Maximum field current
        Xc,    ///< \f$X_C\f$ Exciter compounding reactance
        Flag,  ///< \f$s_V\f$ Excitation power source flag
      };

      /// Buses for the TEXS exciter model.
      enum class TexsBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the TEXS exciter model.
      enum class TexsSignalInputs : size_t
      {
        ifd,  ///< Required machine field current signal ID
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional stabilizer input signal signal ID
        vuel, ///< Optional under-excitation limiter input signal ID
        voel, ///< Optional over-excitation limiter input signal ID
      };

      /// Signal outputs for the TEXS exciter model.
      enum class TexsSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class TexsMonitorableVariables : size_t
      {
        efd,  ///< Field-voltage output
        vr,   ///< Low-value gate output
        vpid, ///< Voltage-regulator output
      };

      /// Initial values for the TEXS exciter model.
      enum class TexsInitialValues : size_t
      {
        efd,  ///< Field-voltage output
        ifd,  ///< Machine field current
        vs,   ///< Stabilizer input signal
        vuel, ///< Under-excitation limiter input
        voel, ///< Over-excitation limiter input
        vref, ///< Voltage-control reference
      };

      /**
       * @brief Model data for TEXS: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Texs
       */
      template <typename real_type, typename index_type>
      using TexsData =
          ComponentData<real_type,
                        index_type,
                        TexsParameters,
                        TexsBuses,
                        TexsSignalInputs,
                        TexsSignalOutputs,
                        TexsMonitorableVariables,
                        TexsInitialValues>;

      /// Type of the manifest of the TEXS data
      using TexsManifest = ComponentManifest<TexsParameters,
                                             TexsBuses,
                                             TexsSignalInputs,
                                             TexsSignalOutputs,
                                             TexsMonitorableVariables,
                                             TexsInitialValues>;

      /// Units, symbols and descriptions of the TEXS data
      inline constexpr TexsManifest TEXS_MANIFEST{
          .class_name     = "Texs",
          .description    = "General-purpose transformer-fed excitation-system model",
          .parameters     = {{
              {TexsParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {TexsParameters::Kvp, "p.u.", "K_\\mathrm{VP}", "Voltage-regulator proportional gain"},
              {TexsParameters::Kvi, "p.u./s", "K_\\mathrm{VI}", "Voltage-regulator integral gain"},
              {TexsParameters::Kvd, "s", "K_\\mathrm{VD}", "Voltage-regulator derivative gain"},
              {TexsParameters::Tvd, "s", "T_\\mathrm{VD}", "Voltage-regulator derivative time constant"},
              {TexsParameters::ViMax, "p.u.", "V_I^{\\max}", "Voltage-regulator input limit"},
              {TexsParameters::Kff, "p.u.", "K_\\mathrm{FF}", "Feedforward gain"},
              {TexsParameters::Km, "p.u.", "K_M", "DC converter gain"},
              {TexsParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum control element output"},
              {TexsParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum control element output"},
              {TexsParameters::Kg, "p.u.", "K_G", "Field-current regulator feedback gain"},
              {TexsParameters::Tg, "s", "T_G", "Field-current feedback time constant"},
              {TexsParameters::Kcl, "p.u.", "K_\\mathrm{CL}", "Field-current limit setpoint gain"},
              {TexsParameters::Klr, "p.u.", "K_\\mathrm{LR}", "Gain on field-current limit"},
              {TexsParameters::Ilr, "p.u.", "I_\\mathrm{LR}", "Maximum field current"},
              {TexsParameters::Xc, "p.u.", "X_C", "Exciter compounding reactance"},
              {TexsParameters::Flag, "boolean", "s_V", "Excitation power source flag"},
          }},
          .buses          = {{
              {TexsBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {TexsSignalInputs::ifd, "Machine field current"},
              {TexsSignalInputs::vref, "Voltage-control reference"},
              {TexsSignalInputs::vs, "Stabilizer input signal"},
              {TexsSignalInputs::vuel, "Under-excitation limiter input"},
              {TexsSignalInputs::voel, "Over-excitation limiter input"},
          }},
          .outputs        = {{
              {TexsSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {TexsMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {TexsMonitorableVariables::vr, "p.u.", "Low-value gate output"},
              {TexsMonitorableVariables::vpid, "p.u.", "Voltage-regulator output"},
          }},
          .initial_values = {{
              {TexsInitialValues::efd, "p.u.", "Field-voltage output"},
              {TexsInitialValues::ifd, "p.u.", "Machine field current"},
              {TexsInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {TexsInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {TexsInitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {TexsInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(TEXS_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
