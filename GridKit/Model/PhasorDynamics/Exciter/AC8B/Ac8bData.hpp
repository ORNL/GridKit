/**
 * @file Ac8bData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the AC8B exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the AC8B exciter model.
      enum class Ac8bParameters : size_t
      {
        Tr,      ///< \f$T_R\f$ Voltage transducer time constant
        Kpr,     ///< \f$K_\mathrm{PR}\f$ Voltage-regulator proportional gain
        Kir,     ///< \f$K_\mathrm{IR}\f$ Voltage-regulator integral gain
        Kdr,     ///< \f$K_\mathrm{DR}\f$ Voltage-regulator derivative gain
        Tdr,     ///< \f$T_\mathrm{DR}\f$ Voltage-regulator derivative time constant
        Vpidmax, ///< \f$V_\mathrm{PID}^{\max}\f$ Maximum PID regulator output
        Vpidmin, ///< \f$V_\mathrm{PID}^{\min}\f$ Minimum PID regulator output
        Ka,      ///< \f$K_A\f$ Amplifier gain
        Ta,      ///< \f$T_A\f$ Amplifier time constant
        Vrmax,   ///< \f$V_R^{\max}\f$ Maximum amplifier output
        Vrmin,   ///< \f$V_R^{\min}\f$ Minimum amplifier output
        Kc,      ///< \f$K_C\f$ Rectifier loading factor
        Kd,      ///< \f$K_D\f$ Demagnetizing factor
        Ke,      ///< \f$K_E\f$ Exciter field resistance constant
        Te,      ///< \f$T_E\f$ Exciter time constant
        Vfemax,  ///< \f$V_\mathrm{FE}^{\max}\f$ Maximum exciter field-current feedback
        Vemin,   ///< \f$V_E^{\min}\f$ Minimum alternator voltage
        E1,      ///< \f$E_1\f$ First saturation voltage point
        SE1,     ///< \f$S_E(E_1)\f$ Saturation coefficient at E1
        E2,      ///< \f$E_2\f$ Second saturation voltage point
        SE2,     ///< \f$S_E(E_2)\f$ Saturation coefficient at E2
      };

      /// Buses for the AC8B exciter model.
      enum class Ac8bBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the AC8B exciter model.
      enum class Ac8bSignalInputs : size_t
      {
        ifd,  ///< Optional machine field current signal ID
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional stabilizer input signal signal ID
        vuel, ///< Optional under-excitation limiter input signal ID
        voel, ///< Optional over-excitation limiter input signal ID
      };

      /// Signal outputs for the AC8B exciter model.
      enum class Ac8bSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Ac8bMonitorableVariables : size_t
      {
        efd,  ///< Field-voltage output
        ve,   ///< Alternator voltage behind commutation
        vpid, ///< PID regulator output
        vr,   ///< Amplifier output
        vfe,  ///< Exciter field-current feedback
      };

      /// Initial values for the AC8B exciter model.
      enum class Ac8bInitialValues : size_t
      {
        efd,  ///< Field-voltage output
        ifd,  ///< Machine field current
        vs,   ///< Stabilizer input signal
        vuel, ///< Under-excitation limiter input
        voel, ///< Over-excitation limiter input
        vref, ///< Voltage-control reference
        ve,   ///< Alternator voltage behind commutation
      };

      /**
       * @brief Model data for AC8B: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Ac8b
       */
      template <typename real_type, typename index_type>
      using Ac8bData =
          ComponentData<real_type,
                        index_type,
                        Ac8bParameters,
                        Ac8bBuses,
                        Ac8bSignalInputs,
                        Ac8bSignalOutputs,
                        Ac8bMonitorableVariables,
                        Ac8bInitialValues>;

      /// Type of the manifest of the AC8B data
      using Ac8bManifest = ComponentManifest<Ac8bParameters,
                                             Ac8bBuses,
                                             Ac8bSignalInputs,
                                             Ac8bSignalOutputs,
                                             Ac8bMonitorableVariables,
                                             Ac8bInitialValues>;

      /// Units, symbols and descriptions of the AC8B data
      inline constexpr Ac8bManifest AC8B_MANIFEST{
          .class_name     = "Ac8b",
          .description    = "IEEE AC8B alternator-rectifier excitation-system model with a PID voltage regulator",
          .parameters     = {{
              {Ac8bParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Ac8bParameters::Kpr, "p.u.", "K_\\mathrm{PR}", "Voltage-regulator proportional gain"},
              {Ac8bParameters::Kir, "p.u./s", "K_\\mathrm{IR}", "Voltage-regulator integral gain"},
              {Ac8bParameters::Kdr, "s", "K_\\mathrm{DR}", "Voltage-regulator derivative gain"},
              {Ac8bParameters::Tdr, "s", "T_\\mathrm{DR}", "Voltage-regulator derivative time constant"},
              {Ac8bParameters::Vpidmax, "p.u.", "V_\\mathrm{PID}^{\\max}", "Maximum PID regulator output"},
              {Ac8bParameters::Vpidmin, "p.u.", "V_\\mathrm{PID}^{\\min}", "Minimum PID regulator output"},
              {Ac8bParameters::Ka, "p.u.", "K_A", "Amplifier gain"},
              {Ac8bParameters::Ta, "s", "T_A", "Amplifier time constant"},
              {Ac8bParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum amplifier output"},
              {Ac8bParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum amplifier output"},
              {Ac8bParameters::Kc, "p.u.", "K_C", "Rectifier loading factor"},
              {Ac8bParameters::Kd, "p.u.", "K_D", "Demagnetizing factor"},
              {Ac8bParameters::Ke, "p.u.", "K_E", "Exciter field resistance constant"},
              {Ac8bParameters::Te, "s", "T_E", "Exciter time constant"},
              {Ac8bParameters::Vfemax, "p.u.", "V_\\mathrm{FE}^{\\max}", "Maximum exciter field-current feedback"},
              {Ac8bParameters::Vemin, "p.u.", "V_E^{\\min}", "Minimum alternator voltage"},
              {Ac8bParameters::E1, "p.u.", "E_1", "First saturation voltage point"},
              {Ac8bParameters::SE1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
              {Ac8bParameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
              {Ac8bParameters::SE2, "p.u.", "S_E(E_2)", "Saturation coefficient at E2"},
          }},
          .buses          = {{
              {Ac8bBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Ac8bSignalInputs::ifd, "Machine field current"},
              {Ac8bSignalInputs::vref, "Voltage-control reference"},
              {Ac8bSignalInputs::vs, "Stabilizer input signal"},
              {Ac8bSignalInputs::vuel, "Under-excitation limiter input"},
              {Ac8bSignalInputs::voel, "Over-excitation limiter input"},
          }},
          .outputs        = {{
              {Ac8bSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Ac8bMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Ac8bMonitorableVariables::ve, "p.u.", "Alternator voltage behind commutation"},
              {Ac8bMonitorableVariables::vpid, "p.u.", "PID regulator output"},
              {Ac8bMonitorableVariables::vr, "p.u.", "Amplifier output"},
              {Ac8bMonitorableVariables::vfe, "p.u.", "Exciter field-current feedback"},
          }},
          .initial_values = {{
              {Ac8bInitialValues::efd, "p.u.", "Field-voltage output"},
              {Ac8bInitialValues::ifd, "p.u.", "Machine field current"},
              {Ac8bInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Ac8bInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {Ac8bInitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {Ac8bInitialValues::vref, "p.u.", "Voltage-control reference"},
              {Ac8bInitialValues::ve, "p.u.", "Alternator voltage behind commutation"},
          }},
      };

      static_assert(AC8B_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
