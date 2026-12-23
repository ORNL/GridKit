/**
 * @file Esac4aData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the ESAC4A exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the ESAC4A exciter model.
      enum class Esac4aParameters : size_t
      {
        Tr,    ///< \f$T_R\f$ Voltage transducer time constant
        ViMax, ///< \f$V_I^{\max}\f$ Maximum voltage error
        ViMin, ///< \f$V_I^{\min}\f$ Minimum voltage error
        Tc,    ///< \f$T_C\f$ Lead-lag numerator time constant
        Tb,    ///< \f$T_B\f$ Lead-lag denominator time constant
        Ka,    ///< \f$K_A\f$ Voltage-regulator gain
        Ta,    ///< \f$T_A\f$ Voltage-regulator time constant
        Vrmax, ///< \f$V_R^{\max}\f$ Maximum field voltage at zero field current
        Vrmin, ///< \f$V_R^{\min}\f$ Minimum field voltage
        Kc,    ///< \f$K_C\f$ Rectifier loading factor
      };

      /// Buses for the ESAC4A exciter model.
      enum class Esac4aBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the ESAC4A exciter model.
      enum class Esac4aSignalInputs : size_t
      {
        ifd,  ///< Optional machine field current signal ID
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional stabilizer input signal signal ID
        vuel, ///< Optional under-excitation limiter input signal ID
        voel, ///< Optional over-excitation limiter input signal ID
      };

      /// Signal outputs for the ESAC4A exciter model.
      enum class Esac4aSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Esac4aMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        vr,  ///< Voltage-regulator output
        vi,  ///< Limited voltage error
      };

      /// Initial values for the ESAC4A exciter model.
      enum class Esac4aInitialValues : size_t
      {
        efd,  ///< Field-voltage output
        ifd,  ///< Machine field current
        vs,   ///< Stabilizer input signal
        vuel, ///< Under-excitation limiter input
        voel, ///< Over-excitation limiter input
        vref, ///< Voltage-control reference
      };

      /**
       * @brief Model data for ESAC4A: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Esac4a
       */
      template <typename real_type, typename index_type>
      using Esac4aData =
          ComponentData<real_type,
                        index_type,
                        Esac4aParameters,
                        Esac4aBuses,
                        Esac4aSignalInputs,
                        Esac4aSignalOutputs,
                        Esac4aMonitorableVariables,
                        Esac4aInitialValues>;

      /// Type of the manifest of the ESAC4A data
      using Esac4aManifest = ComponentManifest<Esac4aParameters,
                                               Esac4aBuses,
                                               Esac4aSignalInputs,
                                               Esac4aSignalOutputs,
                                               Esac4aMonitorableVariables,
                                               Esac4aInitialValues>;

      /// Units, symbols and descriptions of the ESAC4A data
      inline constexpr Esac4aManifest ESAC4A_MANIFEST{
          .class_name     = "Esac4a",
          .description    = "IEEE AC4A alternator-supplied controlled-rectifier excitation-system model",
          .parameters     = {{
              {Esac4aParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Esac4aParameters::ViMax, "p.u.", "V_I^{\\max}", "Maximum voltage error"},
              {Esac4aParameters::ViMin, "p.u.", "V_I^{\\min}", "Minimum voltage error"},
              {Esac4aParameters::Tc, "s", "T_C", "Lead-lag numerator time constant"},
              {Esac4aParameters::Tb, "s", "T_B", "Lead-lag denominator time constant"},
              {Esac4aParameters::Ka, "p.u.", "K_A", "Voltage-regulator gain"},
              {Esac4aParameters::Ta, "s", "T_A", "Voltage-regulator time constant"},
              {Esac4aParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum field voltage at zero field current"},
              {Esac4aParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum field voltage"},
              {Esac4aParameters::Kc, "p.u.", "K_C", "Rectifier loading factor"},
          }},
          .buses          = {{
              {Esac4aBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Esac4aSignalInputs::ifd, "Machine field current"},
              {Esac4aSignalInputs::vref, "Voltage-control reference"},
              {Esac4aSignalInputs::vs, "Stabilizer input signal"},
              {Esac4aSignalInputs::vuel, "Under-excitation limiter input"},
              {Esac4aSignalInputs::voel, "Over-excitation limiter input"},
          }},
          .outputs        = {{
              {Esac4aSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Esac4aMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Esac4aMonitorableVariables::vr, "p.u.", "Voltage-regulator output"},
              {Esac4aMonitorableVariables::vi, "p.u.", "Limited voltage error"},
          }},
          .initial_values = {{
              {Esac4aInitialValues::efd, "p.u.", "Field-voltage output"},
              {Esac4aInitialValues::ifd, "p.u.", "Machine field current"},
              {Esac4aInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Esac4aInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {Esac4aInitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {Esac4aInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(ESAC4A_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
