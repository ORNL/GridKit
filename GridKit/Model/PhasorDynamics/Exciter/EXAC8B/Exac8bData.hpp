/**
 * @file Exac8bData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the EXAC8B exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the EXAC8B exciter model.
      enum class Exac8bParameters : size_t
      {
        Tr,     ///< \f$T_R\f$ Voltage transducer time constant
        Kvp,    ///< \f$K_\mathrm{VP}\f$ Voltage-regulator proportional gain
        Kvi,    ///< \f$K_\mathrm{VI}\f$ Voltage-regulator integral gain
        Kvd,    ///< \f$K_\mathrm{VD}\f$ Voltage-regulator derivative gain
        Tvd,    ///< \f$T_\mathrm{VD}\f$ Voltage-regulator derivative time constant
        ViMax,  ///< \f$V_I^{\max}\f$ Voltage error limit
        Ta,     ///< \f$T_A\f$ Voltage-regulator time constant
        Vrmax,  ///< \f$V_R^{\max}\f$ Maximum voltage-regulator output
        Vrmin,  ///< \f$V_R^{\min}\f$ Minimum voltage-regulator output
        Ke,     ///< \f$K_E\f$ Exciter field resistance constant
        Te,     ///< \f$T_E\f$ Exciter time constant
        Kc,     ///< \f$K_C\f$ Rectifier loading factor
        Kd,     ///< \f$K_D\f$ Demagnetizing factor
        E1,     ///< \f$E_1\f$ First saturation voltage point
        SE1,    ///< \f$S_E(E_1)\f$ Saturation coefficient at E1
        E2,     ///< \f$E_2\f$ Second saturation voltage point
        SE2,    ///< \f$S_E(E_2)\f$ Saturation coefficient at E2
        Limflg, ///< \f$I_\mathrm{lim}\f$ Limit flag
      };

      /// Buses for the EXAC8B exciter model.
      enum class Exac8bBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the EXAC8B exciter model.
      enum class Exac8bSignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        ifd,   ///< Optional machine field current signal ID
        vref,  ///< Optional voltage-control reference signal ID
        vs,    ///< Optional stabilizer input signal signal ID
        vuel,  ///< Optional under-excitation limiter input signal ID
        voel,  ///< Optional over-excitation limiter input signal ID
      };

      /// Signal outputs for the EXAC8B exciter model.
      enum class Exac8bSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Exac8bMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        ve,  ///< Alternator voltage behind commutation
        vr,  ///< Voltage-regulator output
        vfe, ///< Exciter field-current feedback
      };

      /// Initial values for the EXAC8B exciter model.
      enum class Exac8bInitialValues : size_t
      {
        efd,   ///< Field-voltage output
        speed, ///< Machine speed deviation
        ifd,   ///< Machine field current
        vs,    ///< Stabilizer input signal
        vuel,  ///< Under-excitation limiter input
        voel,  ///< Over-excitation limiter input
        vref,  ///< Voltage-control reference
        ve,    ///< Alternator voltage behind commutation
      };

      /**
       * @brief Model data for EXAC8B: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Exac8b
       */
      template <typename real_type, typename index_type>
      using Exac8bData =
          ComponentData<real_type,
                        index_type,
                        Exac8bParameters,
                        Exac8bBuses,
                        Exac8bSignalInputs,
                        Exac8bSignalOutputs,
                        Exac8bMonitorableVariables,
                        Exac8bInitialValues>;

      /// Type of the manifest of the EXAC8B data
      using Exac8bManifest = ComponentManifest<Exac8bParameters,
                                               Exac8bBuses,
                                               Exac8bSignalInputs,
                                               Exac8bSignalOutputs,
                                               Exac8bMonitorableVariables,
                                               Exac8bInitialValues>;

      /// Units, symbols and descriptions of the EXAC8B data
      inline constexpr Exac8bManifest EXAC8B_MANIFEST{
          .class_name     = "Exac8b",
          .description    = "Brushless alternator-rectifier excitation-system model with a PID voltage regulator",
          .parameters     = {{
              {Exac8bParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Exac8bParameters::Kvp, "p.u.", "K_\\mathrm{VP}", "Voltage-regulator proportional gain"},
              {Exac8bParameters::Kvi, "p.u./s", "K_\\mathrm{VI}", "Voltage-regulator integral gain"},
              {Exac8bParameters::Kvd, "s", "K_\\mathrm{VD}", "Voltage-regulator derivative gain"},
              {Exac8bParameters::Tvd, "s", "T_\\mathrm{VD}", "Voltage-regulator derivative time constant"},
              {Exac8bParameters::ViMax, "p.u.", "V_I^{\\max}", "Voltage error limit"},
              {Exac8bParameters::Ta, "s", "T_A", "Voltage-regulator time constant"},
              {Exac8bParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum voltage-regulator output"},
              {Exac8bParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum voltage-regulator output"},
              {Exac8bParameters::Ke, "p.u.", "K_E", "Exciter field resistance constant"},
              {Exac8bParameters::Te, "s", "T_E", "Exciter time constant"},
              {Exac8bParameters::Kc, "p.u.", "K_C", "Rectifier loading factor"},
              {Exac8bParameters::Kd, "p.u.", "K_D", "Demagnetizing factor"},
              {Exac8bParameters::E1, "p.u.", "E_1", "First saturation voltage point"},
              {Exac8bParameters::SE1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
              {Exac8bParameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
              {Exac8bParameters::SE2, "p.u.", "S_E(E_2)", "Saturation coefficient at E2"},
              {Exac8bParameters::Limflg, "integer", "I_\\mathrm{lim}", "Limit flag"},
          }},
          .buses          = {{
              {Exac8bBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Exac8bSignalInputs::speed, "Machine speed deviation"},
              {Exac8bSignalInputs::ifd, "Machine field current"},
              {Exac8bSignalInputs::vref, "Voltage-control reference"},
              {Exac8bSignalInputs::vs, "Stabilizer input signal"},
              {Exac8bSignalInputs::vuel, "Under-excitation limiter input"},
              {Exac8bSignalInputs::voel, "Over-excitation limiter input"},
          }},
          .outputs        = {{
              {Exac8bSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Exac8bMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Exac8bMonitorableVariables::ve, "p.u.", "Alternator voltage behind commutation"},
              {Exac8bMonitorableVariables::vr, "p.u.", "Voltage-regulator output"},
              {Exac8bMonitorableVariables::vfe, "p.u.", "Exciter field-current feedback"},
          }},
          .initial_values = {{
              {Exac8bInitialValues::efd, "p.u.", "Field-voltage output"},
              {Exac8bInitialValues::speed, "p.u.", "Machine speed deviation"},
              {Exac8bInitialValues::ifd, "p.u.", "Machine field current"},
              {Exac8bInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Exac8bInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {Exac8bInitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {Exac8bInitialValues::vref, "p.u.", "Voltage-control reference"},
              {Exac8bInitialValues::ve, "p.u.", "Alternator voltage behind commutation"},
          }},
      };

      static_assert(EXAC8B_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
