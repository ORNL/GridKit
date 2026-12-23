/**
 * @file Esac5aData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the ESAC5A exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the ESAC5A exciter model.
      enum class Esac5aParameters : size_t
      {
        Tr,     ///< \f$T_R\f$ Voltage transducer time constant
        Ka,     ///< \f$K_A\f$ Voltage-regulator gain
        Ta,     ///< \f$T_A\f$ Voltage-regulator time constant
        Vrmax,  ///< \f$V_R^{\max}\f$ Maximum voltage-regulator output
        Vrmin,  ///< \f$V_R^{\min}\f$ Minimum voltage-regulator output
        Ke,     ///< \f$K_E\f$ Exciter field resistance constant
        Te,     ///< \f$T_E\f$ Exciter time constant
        Kf,     ///< \f$K_F\f$ Rate feedback gain
        Tf1,    ///< \f$T_\mathrm{F1}\f$ First rate feedback lag time constant
        Tf2,    ///< \f$T_\mathrm{F2}\f$ Second rate feedback lag time constant
        Tf3,    ///< \f$T_\mathrm{F3}\f$ Rate feedback lead time constant
        E1,     ///< \f$E_1\f$ First saturation voltage point
        SE1,    ///< \f$S_E(E_1)\f$ Saturation coefficient at E1
        E2,     ///< \f$E_2\f$ Second saturation voltage point
        SE2,    ///< \f$S_E(E_2)\f$ Saturation coefficient at E2
        Spdmlt, ///< \f$s_\mathrm{spd}\f$ Speed-multiplier flag
      };

      /// Buses for the ESAC5A exciter model.
      enum class Esac5aBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the ESAC5A exciter model.
      enum class Esac5aSignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        vref,  ///< Optional voltage-control reference signal ID
        vs,    ///< Optional stabilizer input signal signal ID
        vuel,  ///< Optional under-excitation limiter input signal ID
        voel,  ///< Optional over-excitation limiter input signal ID
      };

      /// Signal outputs for the ESAC5A exciter model.
      enum class Esac5aSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Esac5aMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        ve,  ///< Exciter output voltage
        vr,  ///< Voltage-regulator output
      };

      /// Initial values for the ESAC5A exciter model.
      enum class Esac5aInitialValues : size_t
      {
        efd,   ///< Field-voltage output
        speed, ///< Machine speed deviation
        vs,    ///< Stabilizer input signal
        vuel,  ///< Under-excitation limiter input
        voel,  ///< Over-excitation limiter input
        vref,  ///< Voltage-control reference
      };

      /**
       * @brief Model data for ESAC5A: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Esac5a
       */
      template <typename real_type, typename index_type>
      using Esac5aData =
          ComponentData<real_type,
                        index_type,
                        Esac5aParameters,
                        Esac5aBuses,
                        Esac5aSignalInputs,
                        Esac5aSignalOutputs,
                        Esac5aMonitorableVariables,
                        Esac5aInitialValues>;

      /// Type of the manifest of the ESAC5A data
      using Esac5aManifest = ComponentManifest<Esac5aParameters,
                                               Esac5aBuses,
                                               Esac5aSignalInputs,
                                               Esac5aSignalOutputs,
                                               Esac5aMonitorableVariables,
                                               Esac5aInitialValues>;

      /// Units, symbols and descriptions of the ESAC5A data
      inline constexpr Esac5aManifest ESAC5A_MANIFEST{
          .class_name     = "Esac5a",
          .description    = "IEEE AC5A simplified rotating-rectifier excitation-system model",
          .parameters     = {{
              {Esac5aParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Esac5aParameters::Ka, "p.u.", "K_A", "Voltage-regulator gain"},
              {Esac5aParameters::Ta, "s", "T_A", "Voltage-regulator time constant"},
              {Esac5aParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum voltage-regulator output"},
              {Esac5aParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum voltage-regulator output"},
              {Esac5aParameters::Ke, "p.u.", "K_E", "Exciter field resistance constant"},
              {Esac5aParameters::Te, "s", "T_E", "Exciter time constant"},
              {Esac5aParameters::Kf, "p.u.", "K_F", "Rate feedback gain"},
              {Esac5aParameters::Tf1, "s", "T_\\mathrm{F1}", "First rate feedback lag time constant"},
              {Esac5aParameters::Tf2, "s", "T_\\mathrm{F2}", "Second rate feedback lag time constant"},
              {Esac5aParameters::Tf3, "s", "T_\\mathrm{F3}", "Rate feedback lead time constant"},
              {Esac5aParameters::E1, "p.u.", "E_1", "First saturation voltage point"},
              {Esac5aParameters::SE1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
              {Esac5aParameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
              {Esac5aParameters::SE2, "p.u.", "S_E(E_2)", "Saturation coefficient at E2"},
              {Esac5aParameters::Spdmlt, "boolean", "s_\\mathrm{spd}", "Speed-multiplier flag"},
          }},
          .buses          = {{
              {Esac5aBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Esac5aSignalInputs::speed, "Machine speed deviation"},
              {Esac5aSignalInputs::vref, "Voltage-control reference"},
              {Esac5aSignalInputs::vs, "Stabilizer input signal"},
              {Esac5aSignalInputs::vuel, "Under-excitation limiter input"},
              {Esac5aSignalInputs::voel, "Over-excitation limiter input"},
          }},
          .outputs        = {{
              {Esac5aSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Esac5aMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Esac5aMonitorableVariables::ve, "p.u.", "Exciter output voltage"},
              {Esac5aMonitorableVariables::vr, "p.u.", "Voltage-regulator output"},
          }},
          .initial_values = {{
              {Esac5aInitialValues::efd, "p.u.", "Field-voltage output"},
              {Esac5aInitialValues::speed, "p.u.", "Machine speed deviation"},
              {Esac5aInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Esac5aInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {Esac5aInitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {Esac5aInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(ESAC5A_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
