/**
 * @file Esst6bData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the ESST6B exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the ESST6B exciter model.
      enum class Esst6bParameters : size_t
      {
        Tr,     ///< \f$T_R\f$ Voltage transducer time constant
        Kpa,    ///< \f$K_{PA}\f$ Regulator proportional gain
        Kia,    ///< \f$K_{IA}\f$ Regulator integral gain
        Kda,    ///< \f$K_{DA}\f$ Regulator derivative gain
        Tda,    ///< \f$T_{DA}\f$ Regulator derivative time constant
        VaMax,  ///< \f$V_A^{\max}\f$ Maximum voltage-regulator output
        VaMin,  ///< \f$V_A^{\min}\f$ Minimum voltage-regulator output
        Kff,    ///< \f$K_{FF}\f$ Inner regulator feedforward gain
        Km,     ///< \f$K_M\f$ Inner regulator gain
        Kg,     ///< \f$K_G\f$ Field-voltage feedback gain
        Tg,     ///< \f$T_G\f$ Field-voltage feedback time constant
        Vrmax,  ///< \f$V_R^{\max}\f$ Maximum inner regulator output
        Vrmin,  ///< \f$V_R^{\min}\f$ Minimum inner regulator output
        VRMult, ///< \f$s_\mathrm{vt}\f$ Terminal-voltage multiplier flag
        OEL,    ///< \f$I_\mathrm{oel}\f$ Over-excitation limiter input location
        Ilr,    ///< \f$I_\mathrm{LR}\f$ Field-current limiter setpoint
        Kcl,    ///< \f$K_\mathrm{CL}\f$ Field-current limiter conversion factor
        Klr,    ///< \f$K_\mathrm{LR}\f$ Field-current limiter gain
        Ts,     ///< \f$T_S\f$ Rectifier firing time constant
      };

      /// Buses for the ESST6B exciter model.
      enum class Esst6bBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the ESST6B exciter model.
      enum class Esst6bSignalInputs : size_t
      {
        ifd,  ///< Optional machine field current signal ID
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional stabilizer input signal signal ID
        vuel, ///< Optional under-excitation limiter input signal ID
        voel, ///< Optional over-excitation limiter input signal ID
      };

      /// Signal outputs for the ESST6B exciter model.
      enum class Esst6bSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Esst6bMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        va,  ///< Voltage-regulator output
        vr,  ///< Inner regulator output
        vg,  ///< Field-voltage feedback
      };

      /// Initial values for the ESST6B exciter model.
      enum class Esst6bInitialValues : size_t
      {
        efd,  ///< Field-voltage output
        ifd,  ///< Machine field current
        vs,   ///< Stabilizer input signal
        vuel, ///< Under-excitation limiter input
        voel, ///< Over-excitation limiter input
        vref, ///< Voltage-control reference
      };

      /**
       * @brief Model data for ESST6B: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Esst6b
       */
      template <typename real_type, typename index_type>
      using Esst6bData =
          ComponentData<real_type,
                        index_type,
                        Esst6bParameters,
                        Esst6bBuses,
                        Esst6bSignalInputs,
                        Esst6bSignalOutputs,
                        Esst6bMonitorableVariables,
                        Esst6bInitialValues>;

      /// Type of the manifest of the ESST6B data
      using Esst6bManifest = ComponentManifest<Esst6bParameters,
                                               Esst6bBuses,
                                               Esst6bSignalInputs,
                                               Esst6bSignalOutputs,
                                               Esst6bMonitorableVariables,
                                               Esst6bInitialValues>;

      /// Units, symbols and descriptions of the ESST6B data
      inline constexpr Esst6bManifest ESST6B_MANIFEST{
          .class_name     = "Esst6b",
          .description    = "IEEE ST6B static excitation-system model with a PID regulator and an inner field-voltage loop",
          .parameters     = {{
              {Esst6bParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Esst6bParameters::Kpa, "p.u.", "K_{PA}", "Regulator proportional gain"},
              {Esst6bParameters::Kia, "p.u./s", "K_{IA}", "Regulator integral gain"},
              {Esst6bParameters::Kda, "s", "K_{DA}", "Regulator derivative gain"},
              {Esst6bParameters::Tda, "s", "T_{DA}", "Regulator derivative time constant"},
              {Esst6bParameters::VaMax, "p.u.", "V_A^{\\max}", "Maximum voltage-regulator output"},
              {Esst6bParameters::VaMin, "p.u.", "V_A^{\\min}", "Minimum voltage-regulator output"},
              {Esst6bParameters::Kff, "p.u.", "K_{FF}", "Inner regulator feedforward gain"},
              {Esst6bParameters::Km, "p.u.", "K_M", "Inner regulator gain"},
              {Esst6bParameters::Kg, "p.u.", "K_G", "Field-voltage feedback gain"},
              {Esst6bParameters::Tg, "s", "T_G", "Field-voltage feedback time constant"},
              {Esst6bParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum inner regulator output"},
              {Esst6bParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum inner regulator output"},
              {Esst6bParameters::VRMult, "boolean", "s_\\mathrm{vt}", "Terminal-voltage multiplier flag"},
              {Esst6bParameters::OEL, "integer", "I_\\mathrm{oel}", "Over-excitation limiter input location"},
              {Esst6bParameters::Ilr, "p.u.", "I_\\mathrm{LR}", "Field-current limiter setpoint"},
              {Esst6bParameters::Kcl, "p.u.", "K_\\mathrm{CL}", "Field-current limiter conversion factor"},
              {Esst6bParameters::Klr, "p.u.", "K_\\mathrm{LR}", "Field-current limiter gain"},
              {Esst6bParameters::Ts, "s", "T_S", "Rectifier firing time constant"},
          }},
          .buses          = {{
              {Esst6bBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Esst6bSignalInputs::ifd, "Machine field current"},
              {Esst6bSignalInputs::vref, "Voltage-control reference"},
              {Esst6bSignalInputs::vs, "Stabilizer input signal"},
              {Esst6bSignalInputs::vuel, "Under-excitation limiter input"},
              {Esst6bSignalInputs::voel, "Over-excitation limiter input"},
          }},
          .outputs        = {{
              {Esst6bSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Esst6bMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Esst6bMonitorableVariables::va, "p.u.", "Voltage-regulator output"},
              {Esst6bMonitorableVariables::vr, "p.u.", "Inner regulator output"},
              {Esst6bMonitorableVariables::vg, "p.u.", "Field-voltage feedback"},
          }},
          .initial_values = {{
              {Esst6bInitialValues::efd, "p.u.", "Field-voltage output"},
              {Esst6bInitialValues::ifd, "p.u.", "Machine field current"},
              {Esst6bInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Esst6bInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {Esst6bInitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {Esst6bInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(ESST6B_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
