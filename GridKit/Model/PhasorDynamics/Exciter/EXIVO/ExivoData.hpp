/**
 * @file ExivoData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the EXIVO exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the EXIVO exciter model.
      enum class ExivoParameters : size_t
      {
        Tr,    ///< \f$T_R\f$ Voltage transducer time constant
        K1,    ///< \f$K_1\f$ First stage gain
        A1,    ///< \f$A_1\f$ First stage numerator constant
        A2,    ///< \f$A_2\f$ First stage denominator constant
        T1,    ///< \f$T_1\f$ First stage numerator time constant
        T2,    ///< \f$T_2\f$ First stage denominator time constant
        VMax1, ///< \f$V_1^{\max}\f$ First stage maximum output
        VMin1, ///< \f$V_1^{\min}\f$ First stage minimum output
        K3,    ///< \f$K_3\f$ Second stage gain
        A3,    ///< \f$A_3\f$ Second stage numerator constant
        A4,    ///< \f$A_4\f$ Second stage denominator constant
        T3,    ///< \f$T_3\f$ Second stage numerator time constant
        T4,    ///< \f$T_4\f$ Second stage denominator time constant
        VMax3, ///< \f$V_3^{\max}\f$ Second stage maximum output
        VMin3, ///< \f$V_3^{\min}\f$ Second stage minimum output
        K5,    ///< \f$K_5\f$ Third stage gain
        A5,    ///< \f$A_5\f$ Third stage numerator constant
        A6,    ///< \f$A_6\f$ Third stage denominator constant
        T5,    ///< \f$T_5\f$ Third stage numerator time constant
        T6,    ///< \f$T_6\f$ Third stage denominator time constant
        VMax5, ///< \f$V_5^{\max}\f$ Third stage maximum output
        VMin5, ///< \f$V_5^{\min}\f$ Third stage minimum output
      };

      /// Buses for the EXIVO exciter model.
      enum class ExivoBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the EXIVO exciter model.
      enum class ExivoSignalInputs : size_t
      {
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional stabilizer input signal signal ID
        vuel, ///< Optional under-excitation limiter input signal ID
        voel, ///< Optional over-excitation limiter input signal ID
      };

      /// Signal outputs for the EXIVO exciter model.
      enum class ExivoSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class ExivoMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        v1,  ///< First stage output
        v3,  ///< Second stage output
      };

      /// Initial values for the EXIVO exciter model.
      enum class ExivoInitialValues : size_t
      {
        efd,  ///< Field-voltage output
        vs,   ///< Stabilizer input signal
        vuel, ///< Under-excitation limiter input
        voel, ///< Over-excitation limiter input
        vref, ///< Voltage-control reference
      };

      /**
       * @brief Model data for EXIVO: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Exivo
       */
      template <typename real_type, typename index_type>
      using ExivoData =
          ComponentData<real_type,
                        index_type,
                        ExivoParameters,
                        ExivoBuses,
                        ExivoSignalInputs,
                        ExivoSignalOutputs,
                        ExivoMonitorableVariables,
                        ExivoInitialValues>;

      /// Type of the manifest of the EXIVO data
      using ExivoManifest = ComponentManifest<ExivoParameters,
                                              ExivoBuses,
                                              ExivoSignalInputs,
                                              ExivoSignalOutputs,
                                              ExivoMonitorableVariables,
                                              ExivoInitialValues>;

      /// Units, symbols and descriptions of the EXIVO data
      inline constexpr ExivoManifest EXIVO_MANIFEST{
          .class_name     = "Exivo",
          .description    = "IVO excitation-system model with a transducer lag and three gain and lead-lag stages",
          .parameters     = {{
              {ExivoParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {ExivoParameters::K1, "p.u.", "K_1", "First stage gain"},
              {ExivoParameters::A1, "p.u.", "A_1", "First stage numerator constant"},
              {ExivoParameters::A2, "p.u.", "A_2", "First stage denominator constant"},
              {ExivoParameters::T1, "s", "T_1", "First stage numerator time constant"},
              {ExivoParameters::T2, "s", "T_2", "First stage denominator time constant"},
              {ExivoParameters::VMax1, "p.u.", "V_1^{\\max}", "First stage maximum output"},
              {ExivoParameters::VMin1, "p.u.", "V_1^{\\min}", "First stage minimum output"},
              {ExivoParameters::K3, "p.u.", "K_3", "Second stage gain"},
              {ExivoParameters::A3, "p.u.", "A_3", "Second stage numerator constant"},
              {ExivoParameters::A4, "p.u.", "A_4", "Second stage denominator constant"},
              {ExivoParameters::T3, "s", "T_3", "Second stage numerator time constant"},
              {ExivoParameters::T4, "s", "T_4", "Second stage denominator time constant"},
              {ExivoParameters::VMax3, "p.u.", "V_3^{\\max}", "Second stage maximum output"},
              {ExivoParameters::VMin3, "p.u.", "V_3^{\\min}", "Second stage minimum output"},
              {ExivoParameters::K5, "p.u.", "K_5", "Third stage gain"},
              {ExivoParameters::A5, "p.u.", "A_5", "Third stage numerator constant"},
              {ExivoParameters::A6, "p.u.", "A_6", "Third stage denominator constant"},
              {ExivoParameters::T5, "s", "T_5", "Third stage numerator time constant"},
              {ExivoParameters::T6, "s", "T_6", "Third stage denominator time constant"},
              {ExivoParameters::VMax5, "p.u.", "V_5^{\\max}", "Third stage maximum output"},
              {ExivoParameters::VMin5, "p.u.", "V_5^{\\min}", "Third stage minimum output"},
          }},
          .buses          = {{
              {ExivoBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {ExivoSignalInputs::vref, "Voltage-control reference"},
              {ExivoSignalInputs::vs, "Stabilizer input signal"},
              {ExivoSignalInputs::vuel, "Under-excitation limiter input"},
              {ExivoSignalInputs::voel, "Over-excitation limiter input"},
          }},
          .outputs        = {{
              {ExivoSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {ExivoMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {ExivoMonitorableVariables::v1, "p.u.", "First stage output"},
              {ExivoMonitorableVariables::v3, "p.u.", "Second stage output"},
          }},
          .initial_values = {{
              {ExivoInitialValues::efd, "p.u.", "Field-voltage output"},
              {ExivoInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {ExivoInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {ExivoInitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {ExivoInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(EXIVO_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
