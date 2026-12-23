/**
 * @file IvoexData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the IVOEX exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the IVOEX exciter model.
      enum class IvoexParameters : size_t
      {
        K1,   ///< \f$K_1\f$ First stage gain
        A1,   ///< \f$A_1\f$ First stage numerator constant
        A2,   ///< \f$A_2\f$ First stage denominator constant
        T1,   ///< \f$T_1\f$ First stage numerator time constant
        T2,   ///< \f$T_2\f$ First stage denominator time constant
        Max1, ///< \f$V_1^{\max}\f$ First stage maximum output
        Min1, ///< \f$V_1^{\min}\f$ First stage minimum output
        K3,   ///< \f$K_3\f$ Second stage gain
        A3,   ///< \f$A_3\f$ Second stage numerator constant
        A4,   ///< \f$A_4\f$ Second stage denominator constant
        T3,   ///< \f$T_3\f$ Second stage numerator time constant
        T4,   ///< \f$T_4\f$ Second stage denominator time constant
        Max3, ///< \f$V_3^{\max}\f$ Second stage maximum output
        Min3, ///< \f$V_3^{\min}\f$ Second stage minimum output
        K5,   ///< \f$K_5\f$ Third stage gain
        A5,   ///< \f$A_5\f$ Third stage numerator constant
        A6,   ///< \f$A_6\f$ Third stage denominator constant
        T5,   ///< \f$T_5\f$ Third stage numerator time constant
        T6,   ///< \f$T_6\f$ Third stage denominator time constant
        Max5, ///< \f$V_5^{\max}\f$ Third stage maximum output
        Min5, ///< \f$V_5^{\min}\f$ Third stage minimum output
      };

      /// Buses for the IVOEX exciter model.
      enum class IvoexBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the IVOEX exciter model.
      enum class IvoexSignalInputs : size_t
      {
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional stabilizer input signal signal ID
        vuel, ///< Optional under-excitation limiter input signal ID
        voel, ///< Optional over-excitation limiter input signal ID
      };

      /// Signal outputs for the IVOEX exciter model.
      enum class IvoexSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class IvoexMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        v1,  ///< First stage output
        v3,  ///< Second stage output
      };

      /// Initial values for the IVOEX exciter model.
      enum class IvoexInitialValues : size_t
      {
        efd,  ///< Field-voltage output
        vs,   ///< Stabilizer input signal
        vuel, ///< Under-excitation limiter input
        voel, ///< Over-excitation limiter input
        vref, ///< Voltage-control reference
      };

      /**
       * @brief Model data for IVOEX: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Ivoex
       */
      template <typename real_type, typename index_type>
      using IvoexData =
          ComponentData<real_type,
                        index_type,
                        IvoexParameters,
                        IvoexBuses,
                        IvoexSignalInputs,
                        IvoexSignalOutputs,
                        IvoexMonitorableVariables,
                        IvoexInitialValues>;

      /// Type of the manifest of the IVOEX data
      using IvoexManifest = ComponentManifest<IvoexParameters,
                                              IvoexBuses,
                                              IvoexSignalInputs,
                                              IvoexSignalOutputs,
                                              IvoexMonitorableVariables,
                                              IvoexInitialValues>;

      /// Units, symbols and descriptions of the IVOEX data
      inline constexpr IvoexManifest IVOEX_MANIFEST{
          .class_name     = "Ivoex",
          .description    = "IVO excitation-system model with three gain and lead-lag stages",
          .parameters     = {{
              {IvoexParameters::K1, "p.u.", "K_1", "First stage gain"},
              {IvoexParameters::A1, "p.u.", "A_1", "First stage numerator constant"},
              {IvoexParameters::A2, "p.u.", "A_2", "First stage denominator constant"},
              {IvoexParameters::T1, "s", "T_1", "First stage numerator time constant"},
              {IvoexParameters::T2, "s", "T_2", "First stage denominator time constant"},
              {IvoexParameters::Max1, "p.u.", "V_1^{\\max}", "First stage maximum output"},
              {IvoexParameters::Min1, "p.u.", "V_1^{\\min}", "First stage minimum output"},
              {IvoexParameters::K3, "p.u.", "K_3", "Second stage gain"},
              {IvoexParameters::A3, "p.u.", "A_3", "Second stage numerator constant"},
              {IvoexParameters::A4, "p.u.", "A_4", "Second stage denominator constant"},
              {IvoexParameters::T3, "s", "T_3", "Second stage numerator time constant"},
              {IvoexParameters::T4, "s", "T_4", "Second stage denominator time constant"},
              {IvoexParameters::Max3, "p.u.", "V_3^{\\max}", "Second stage maximum output"},
              {IvoexParameters::Min3, "p.u.", "V_3^{\\min}", "Second stage minimum output"},
              {IvoexParameters::K5, "p.u.", "K_5", "Third stage gain"},
              {IvoexParameters::A5, "p.u.", "A_5", "Third stage numerator constant"},
              {IvoexParameters::A6, "p.u.", "A_6", "Third stage denominator constant"},
              {IvoexParameters::T5, "s", "T_5", "Third stage numerator time constant"},
              {IvoexParameters::T6, "s", "T_6", "Third stage denominator time constant"},
              {IvoexParameters::Max5, "p.u.", "V_5^{\\max}", "Third stage maximum output"},
              {IvoexParameters::Min5, "p.u.", "V_5^{\\min}", "Third stage minimum output"},
          }},
          .buses          = {{
              {IvoexBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {IvoexSignalInputs::vref, "Voltage-control reference"},
              {IvoexSignalInputs::vs, "Stabilizer input signal"},
              {IvoexSignalInputs::vuel, "Under-excitation limiter input"},
              {IvoexSignalInputs::voel, "Over-excitation limiter input"},
          }},
          .outputs        = {{
              {IvoexSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {IvoexMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {IvoexMonitorableVariables::v1, "p.u.", "First stage output"},
              {IvoexMonitorableVariables::v3, "p.u.", "Second stage output"},
          }},
          .initial_values = {{
              {IvoexInitialValues::efd, "p.u.", "Field-voltage output"},
              {IvoexInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {IvoexInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {IvoexInitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {IvoexInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(IVOEX_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
