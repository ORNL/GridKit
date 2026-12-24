/**
 * @file CelinData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the CELIN exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the CELIN exciter model.
      enum class CelinParameters : size_t
      {
        mva,         ///< \f$S^\mathrm{rate}\f$ Machine power base
        TR1,         ///< \f$T_\mathrm{R1}\f$ Terminal-voltage filter time constant
        TR2,         ///< \f$T_\mathrm{R2}\f$ Active-power compensation filter time constant
        TR3,         ///< \f$T_\mathrm{R3}\f$ Reactive-power compensation filter time constant
        Alpha,       ///< \f$\alpha\f$ Active-power compensation gain
        Beta,        ///< \f$\beta\f$ Reactive-power compensation gain
        TE2,         ///< \f$T_\mathrm{E2}\f$ Exciter field time constant
        NomEFD,      ///< \f$E_\mathrm{fd}^\mathrm{nom}\f$ Nominal full-load field voltage
        KE2,         ///< \f$K_\mathrm{E2}\f$ Exciter field resistance constant
        TR4,         ///< \f$T_\mathrm{R4}\f$ Exciter field-current filter time constant
        K12,         ///< \f$K_{12}\f$ Stabilizer gain of the lagged path
        K2,          ///< \f$K_2\f$ Stabilizer gain of the direct path
        Psslim,      ///< \f$V_\mathrm{ss}^{\lim}\f$ Stabilizer output limit
        K1,          ///< \f$K_1\f$ Voltage-regulator gain
        KIEC,        ///< \f$K_\mathrm{IEC}\f$ Limit scale of the regulator input and the field-current limiters
        KD1,         ///< \f$K_\mathrm{D1}\f$ Derivative gain
        TB1,         ///< \f$T_\mathrm{B1}\f$ Derivative time constant
        T11,         ///< \f$T_{11}\f$ Voltage-regulator integrator time constant
        LIMMAX_PID1, ///< \f$I_\mathrm{PID}^{\max}\f$ Maximum voltage-regulator output
        LIMMIN_PID1, ///< \f$I_\mathrm{PID}^{\min}\f$ Minimum voltage-regulator output
        K21,         ///< \f$K_{21}\f$ Field-current regulator gain
        Upmax,       ///< \f$U_P^{\max}\f$ Maximum field-current regulator output
        Upmin,       ///< \f$U_P^{\min}\f$ Minimum field-current regulator output
        K3,          ///< \f$K_3\f$ Minimum field-current limiter gain
        T13,         ///< \f$T_{13}\f$ Minimum field-current limiter integrator time constant
        K4,          ///< \f$K_4\f$ Maximum field-current limiter gain
        T14,         ///< \f$T_{14}\f$ Maximum field-current limiter integrator time constant
        KETB,        ///< \f$K_\mathrm{ETB}\f$ Exciter supply gain
        TE,          ///< \f$T_E\f$ Exciter supply time constant
        Xp,          ///< \f$X_P\f$ Exciter supply reactance
        Iefmax1,     ///< \f$I_\mathrm{ef}^{\max}\f$ Maximum exciter field current
        Iefmax2,     ///< \f$I_{11}^{\max}\f$ Maximum voltage-regulator integrator output
        Iefmin,      ///< \f$I_\mathrm{ef}^{\min}\f$ Minimum exciter field current
        E1,          ///< \f$E_1\f$ First saturation voltage point
        SE1,         ///< \f$S_E(E_1)\f$ Saturation coefficient at E1
        E2,          ///< \f$E_2\f$ Second saturation voltage point
        SE2,         ///< \f$S_E(E_2)\f$ Saturation coefficient at E2
      };

      /// Buses for the CELIN exciter model.
      enum class CelinBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the CELIN exciter model.
      enum class CelinSignalInputs : size_t
      {
        ir,   ///< Optional machine terminal current, real component signal ID
        ii,   ///< Optional machine terminal current, imaginary component signal ID
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional stabilizer input signal signal ID
      };

      /// Signal outputs for the CELIN exciter model.
      enum class CelinSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class CelinMonitorableVariables : size_t
      {
        efd,   ///< Field-voltage output
        ie,    ///< Exciter field current
        ieref, ///< Exciter field-current reference
        vr,    ///< Limited field-current regulator output
      };

      /// Initial values for the CELIN exciter model.
      enum class CelinInitialValues : size_t
      {
        efd,  ///< Field-voltage output
        ir,   ///< Machine terminal current, real component
        ii,   ///< Machine terminal current, imaginary component
        vs,   ///< Stabilizer input signal
        vref, ///< Voltage-control reference
      };

      /**
       * @brief Model data for CELIN: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Celin
       */
      template <typename real_type, typename index_type>
      using CelinData =
          ComponentData<real_type,
                        index_type,
                        CelinParameters,
                        CelinBuses,
                        CelinSignalInputs,
                        CelinSignalOutputs,
                        CelinMonitorableVariables,
                        CelinInitialValues>;

      /// Type of the manifest of the CELIN data
      using CelinManifest = ComponentManifest<CelinParameters,
                                              CelinBuses,
                                              CelinSignalInputs,
                                              CelinSignalOutputs,
                                              CelinMonitorableVariables,
                                              CelinInitialValues>;

      /// Units, symbols and descriptions of the CELIN data
      inline constexpr CelinManifest CELIN_MANIFEST{
          .class_name     = "Celin",
          .description    = "ELIN excitation-system model with a field-current regulator and field-current limiters",
          .parameters     = {{
              {CelinParameters::mva, "MVA", "S^\\mathrm{rate}", "Machine power base"},
              {CelinParameters::TR1, "s", "T_\\mathrm{R1}", "Terminal-voltage filter time constant"},
              {CelinParameters::TR2, "s", "T_\\mathrm{R2}", "Active-power compensation filter time constant"},
              {CelinParameters::TR3, "s", "T_\\mathrm{R3}", "Reactive-power compensation filter time constant"},
              {CelinParameters::Alpha, "p.u.", "\\alpha", "Active-power compensation gain"},
              {CelinParameters::Beta, "p.u.", "\\beta", "Reactive-power compensation gain"},
              {CelinParameters::TE2, "s", "T_\\mathrm{E2}", "Exciter field time constant"},
              {CelinParameters::NomEFD, "p.u.", "E_\\mathrm{fd}^\\mathrm{nom}", "Nominal full-load field voltage"},
              {CelinParameters::KE2, "p.u.", "K_\\mathrm{E2}", "Exciter field resistance constant"},
              {CelinParameters::TR4, "s", "T_\\mathrm{R4}", "Exciter field-current filter time constant"},
              {CelinParameters::K12, "p.u.", "K_{12}", "Stabilizer gain of the lagged path"},
              {CelinParameters::K2, "p.u.", "K_2", "Stabilizer gain of the direct path"},
              {CelinParameters::Psslim, "p.u.", "V_\\mathrm{ss}^{\\lim}", "Stabilizer output limit"},
              {CelinParameters::K1, "p.u.", "K_1", "Voltage-regulator gain"},
              {CelinParameters::KIEC, "p.u.", "K_\\mathrm{IEC}", "Limit scale of the regulator input and the field-current limiters"},
              {CelinParameters::KD1, "p.u.", "K_\\mathrm{D1}", "Derivative gain"},
              {CelinParameters::TB1, "s", "T_\\mathrm{B1}", "Derivative time constant"},
              {CelinParameters::T11, "s", "T_{11}", "Voltage-regulator integrator time constant"},
              {CelinParameters::LIMMAX_PID1, "p.u.", "I_\\mathrm{PID}^{\\max}", "Maximum voltage-regulator output"},
              {CelinParameters::LIMMIN_PID1, "p.u.", "I_\\mathrm{PID}^{\\min}", "Minimum voltage-regulator output"},
              {CelinParameters::K21, "p.u.", "K_{21}", "Field-current regulator gain"},
              {CelinParameters::Upmax, "p.u.", "U_P^{\\max}", "Maximum field-current regulator output"},
              {CelinParameters::Upmin, "p.u.", "U_P^{\\min}", "Minimum field-current regulator output"},
              {CelinParameters::K3, "p.u.", "K_3", "Minimum field-current limiter gain"},
              {CelinParameters::T13, "s", "T_{13}", "Minimum field-current limiter integrator time constant"},
              {CelinParameters::K4, "p.u.", "K_4", "Maximum field-current limiter gain"},
              {CelinParameters::T14, "s", "T_{14}", "Maximum field-current limiter integrator time constant"},
              {CelinParameters::KETB, "p.u.", "K_\\mathrm{ETB}", "Exciter supply gain"},
              {CelinParameters::TE, "s", "T_E", "Exciter supply time constant"},
              {CelinParameters::Xp, "p.u.", "X_P", "Exciter supply reactance"},
              {CelinParameters::Iefmax1, "p.u.", "I_\\mathrm{ef}^{\\max}", "Maximum exciter field current"},
              {CelinParameters::Iefmax2, "p.u.", "I_{11}^{\\max}", "Maximum voltage-regulator integrator output"},
              {CelinParameters::Iefmin, "p.u.", "I_\\mathrm{ef}^{\\min}", "Minimum exciter field current"},
              {CelinParameters::E1, "p.u.", "E_1", "First saturation voltage point"},
              {CelinParameters::SE1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
              {CelinParameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
              {CelinParameters::SE2, "p.u.", "S_E(E_2)", "Saturation coefficient at E2"},
          }},
          .buses          = {{
              {CelinBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {CelinSignalInputs::ir, "Machine terminal current, real component, system base"},
              {CelinSignalInputs::ii, "Machine terminal current, imaginary component, system base"},
              {CelinSignalInputs::vref, "Voltage-control reference"},
              {CelinSignalInputs::vs, "Stabilizer input signal"},
          }},
          .outputs        = {{
              {CelinSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {CelinMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {CelinMonitorableVariables::ie, "p.u.", "Exciter field current"},
              {CelinMonitorableVariables::ieref, "p.u.", "Exciter field-current reference"},
              {CelinMonitorableVariables::vr, "p.u.", "Limited field-current regulator output"},
          }},
          .initial_values = {{
              {CelinInitialValues::efd, "p.u.", "Field-voltage output"},
              {CelinInitialValues::ir, "p.u.", "Machine terminal current, real component"},
              {CelinInitialValues::ii, "p.u.", "Machine terminal current, imaginary component"},
              {CelinInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {CelinInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(CELIN_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
