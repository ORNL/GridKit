/**
 * @file Esac8bData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the ESAC8B exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the ESAC8B exciter model.
      enum class Esac8bParameters : size_t
      {
        Tr,    ///< \f$T_R\f$ Voltage transducer time constant
        Kpr,   ///< \f$K_\mathrm{PR}\f$ Regulator proportional gain
        Kir,   ///< \f$K_\mathrm{IR}\f$ Regulator integral gain
        Kdr,   ///< \f$K_\mathrm{DR}\f$ Regulator derivative gain
        Td,    ///< \f$T_D\f$ Regulator derivative time constant
        Ka,    ///< \f$K_A\f$ Amplifier gain
        Ta,    ///< \f$T_A\f$ Amplifier time constant
        Vrmax, ///< \f$V_R^{\max}\f$ Maximum amplifier output
        Vrmin, ///< \f$V_R^{\min}\f$ Minimum amplifier output
        Te,    ///< \f$T_E\f$ Exciter time constant
        Ke,    ///< \f$K_E\f$ Exciter field resistance constant
        E1,    ///< \f$E_1\f$ First saturation voltage point
        SE1,   ///< \f$S_E(E_1)\f$ Saturation coefficient at E1
        E2,    ///< \f$E_2\f$ Second saturation voltage point
        SE2,   ///< \f$S_E(E_2)\f$ Saturation coefficient at E2
      };

      /// Buses for the ESAC8B exciter model.
      enum class Esac8bBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the ESAC8B exciter model.
      enum class Esac8bSignalInputs : size_t
      {
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional stabilizer input signal signal ID
        vuel, ///< Optional under-excitation limiter input signal ID
        voel, ///< Optional over-excitation limiter input signal ID
      };

      /// Signal outputs for the ESAC8B exciter model.
      enum class Esac8bSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Esac8bMonitorableVariables : size_t
      {
        efd,  ///< Field-voltage output
        vr,   ///< Amplifier output
        vpid, ///< PID regulator output
      };

      /// Initial values for the ESAC8B exciter model.
      enum class Esac8bInitialValues : size_t
      {
        efd,  ///< Field-voltage output
        vs,   ///< Stabilizer input signal
        vuel, ///< Under-excitation limiter input
        voel, ///< Over-excitation limiter input
        vref, ///< Voltage-control reference
      };

      /**
       * @brief Model data for ESAC8B: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Esac8b
       */
      template <typename real_type, typename index_type>
      using Esac8bData =
          ComponentData<real_type,
                        index_type,
                        Esac8bParameters,
                        Esac8bBuses,
                        Esac8bSignalInputs,
                        Esac8bSignalOutputs,
                        Esac8bMonitorableVariables,
                        Esac8bInitialValues>;

      /// Type of the manifest of the ESAC8B data
      using Esac8bManifest = ComponentManifest<Esac8bParameters,
                                               Esac8bBuses,
                                               Esac8bSignalInputs,
                                               Esac8bSignalOutputs,
                                               Esac8bMonitorableVariables,
                                               Esac8bInitialValues>;

      /// Units, symbols and descriptions of the ESAC8B data
      inline constexpr Esac8bManifest ESAC8B_MANIFEST{
          .class_name     = "Esac8b",
          .description    = "Basler DECS excitation-system model with a PID voltage regulator",
          .parameters     = {{
              {Esac8bParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Esac8bParameters::Kpr, "p.u.", "K_\\mathrm{PR}", "Regulator proportional gain"},
              {Esac8bParameters::Kir, "p.u./s", "K_\\mathrm{IR}", "Regulator integral gain"},
              {Esac8bParameters::Kdr, "s", "K_\\mathrm{DR}", "Regulator derivative gain"},
              {Esac8bParameters::Td, "s", "T_D", "Regulator derivative time constant"},
              {Esac8bParameters::Ka, "p.u.", "K_A", "Amplifier gain"},
              {Esac8bParameters::Ta, "s", "T_A", "Amplifier time constant"},
              {Esac8bParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum amplifier output"},
              {Esac8bParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum amplifier output"},
              {Esac8bParameters::Te, "s", "T_E", "Exciter time constant"},
              {Esac8bParameters::Ke, "p.u.", "K_E", "Exciter field resistance constant"},
              {Esac8bParameters::E1, "p.u.", "E_1", "First saturation voltage point"},
              {Esac8bParameters::SE1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
              {Esac8bParameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
              {Esac8bParameters::SE2, "p.u.", "S_E(E_2)", "Saturation coefficient at E2"},
          }},
          .buses          = {{
              {Esac8bBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Esac8bSignalInputs::vref, "Voltage-control reference"},
              {Esac8bSignalInputs::vs, "Stabilizer input signal"},
              {Esac8bSignalInputs::vuel, "Under-excitation limiter input"},
              {Esac8bSignalInputs::voel, "Over-excitation limiter input"},
          }},
          .outputs        = {{
              {Esac8bSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Esac8bMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Esac8bMonitorableVariables::vr, "p.u.", "Amplifier output"},
              {Esac8bMonitorableVariables::vpid, "p.u.", "PID regulator output"},
          }},
          .initial_values = {{
              {Esac8bInitialValues::efd, "p.u.", "Field-voltage output"},
              {Esac8bInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Esac8bInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {Esac8bInitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {Esac8bInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(ESAC8B_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
