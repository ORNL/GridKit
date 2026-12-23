/**
 * @file Urst5tData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the URST5T exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the URST5T exciter model.
      enum class Urst5tParameters : size_t
      {
        Tr,    ///< \f$T_R\f$ Voltage transducer time constant
        Tc1,   ///< \f$T_{C1}\f$ First lead-lag numerator time constant
        Tb1,   ///< \f$T_{B1}\f$ First lead-lag denominator time constant
        Tc2,   ///< \f$T_{C2}\f$ Second lead-lag numerator time constant
        Tb2,   ///< \f$T_{B2}\f$ Second lead-lag denominator time constant
        Kr,    ///< \f$K_R\f$ Regulator gain
        Vrmax, ///< \f$V_R^{\max}\f$ Maximum regulator output
        Vrmin, ///< \f$V_R^{\min}\f$ Minimum regulator output
        T1,    ///< \f$T_1\f$ Firing circuit time constant
        Kc,    ///< \f$K_C\f$ Rectifier regulation factor
      };

      /// Buses for the URST5T exciter model.
      enum class Urst5tBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the URST5T exciter model.
      enum class Urst5tSignalInputs : size_t
      {
        ifd,  ///< Optional machine field current signal ID
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional stabilizer input signal signal ID
        vuel, ///< Optional under-excitation limiter input signal ID
        voel, ///< Optional over-excitation limiter input signal ID
      };

      /// Signal outputs for the URST5T exciter model.
      enum class Urst5tSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Urst5tMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        vr,  ///< Regulator output
      };

      /// Initial values for the URST5T exciter model.
      enum class Urst5tInitialValues : size_t
      {
        efd,  ///< Field-voltage output
        ifd,  ///< Machine field current
        vs,   ///< Stabilizer input signal
        vuel, ///< Under-excitation limiter input
        voel, ///< Over-excitation limiter input
        vref, ///< Voltage-control reference
      };

      /**
       * @brief Model data for URST5T: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Urst5t
       */
      template <typename real_type, typename index_type>
      using Urst5tData =
          ComponentData<real_type,
                        index_type,
                        Urst5tParameters,
                        Urst5tBuses,
                        Urst5tSignalInputs,
                        Urst5tSignalOutputs,
                        Urst5tMonitorableVariables,
                        Urst5tInitialValues>;

      /// Type of the manifest of the URST5T data
      using Urst5tManifest = ComponentManifest<Urst5tParameters,
                                               Urst5tBuses,
                                               Urst5tSignalInputs,
                                               Urst5tSignalOutputs,
                                               Urst5tMonitorableVariables,
                                               Urst5tInitialValues>;

      /// Units, symbols and descriptions of the URST5T data
      inline constexpr Urst5tManifest URST5T_MANIFEST{
          .class_name     = "Urst5t",
          .description    = "IEEE proposed ST5B static excitation-system model",
          .parameters     = {{
              {Urst5tParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Urst5tParameters::Tc1, "s", "T_{C1}", "First lead-lag numerator time constant"},
              {Urst5tParameters::Tb1, "s", "T_{B1}", "First lead-lag denominator time constant"},
              {Urst5tParameters::Tc2, "s", "T_{C2}", "Second lead-lag numerator time constant"},
              {Urst5tParameters::Tb2, "s", "T_{B2}", "Second lead-lag denominator time constant"},
              {Urst5tParameters::Kr, "p.u.", "K_R", "Regulator gain"},
              {Urst5tParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum regulator output"},
              {Urst5tParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum regulator output"},
              {Urst5tParameters::T1, "s", "T_1", "Firing circuit time constant"},
              {Urst5tParameters::Kc, "p.u.", "K_C", "Rectifier regulation factor"},
          }},
          .buses          = {{
              {Urst5tBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Urst5tSignalInputs::ifd, "Machine field current"},
              {Urst5tSignalInputs::vref, "Voltage-control reference"},
              {Urst5tSignalInputs::vs, "Stabilizer input signal"},
              {Urst5tSignalInputs::vuel, "Under-excitation limiter input"},
              {Urst5tSignalInputs::voel, "Over-excitation limiter input"},
          }},
          .outputs        = {{
              {Urst5tSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Urst5tMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Urst5tMonitorableVariables::vr, "p.u.", "Regulator output"},
          }},
          .initial_values = {{
              {Urst5tInitialValues::efd, "p.u.", "Field-voltage output"},
              {Urst5tInitialValues::ifd, "p.u.", "Machine field current"},
              {Urst5tInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Urst5tInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {Urst5tInitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {Urst5tInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(URST5T_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
