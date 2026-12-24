/**
 * @file Ieet1bData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the IEET1B exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the IEET1B exciter model.
      enum class Ieet1bParameters : size_t
      {
        mva,    ///< \f$S^\mathrm{rate}\f$ Machine power base
        Tr,     ///< \f$T_R\f$ Voltage transducer time constant
        Vsmax,  ///< \f$V_S^{\max}\f$ Maximum voltage error
        Vsmin,  ///< \f$V_S^{\min}\f$ Minimum voltage error
        Ka,     ///< \f$K_A\f$ Voltage-regulator gain
        Ta1,    ///< \f$T_\mathrm{A1}\f$ First voltage-regulator time constant
        Vrmax,  ///< \f$V_R^{\max}\f$ Maximum voltage-regulator output
        Vrmin,  ///< \f$V_R^{\min}\f$ Minimum voltage-regulator output
        Ta2,    ///< \f$T_\mathrm{A2}\f$ Second voltage-regulator time constant
        KF1,    ///< \f$K_\mathrm{F1}\f$ Rate feedback gain
        Tf1,    ///< \f$T_\mathrm{F1}\f$ Rate feedback time constant
        Ke,     ///< \f$K_E\f$ Exciter field resistance line slope margin
        Te,     ///< \f$T_E\f$ Exciter time constant
        E1,     ///< \f$E_1\f$ First saturation voltage point
        SE1,    ///< \f$S_E(E_1)\f$ Saturation coefficient at E1
        E2,     ///< \f$E_2\f$ Second saturation voltage point
        SE2,    ///< \f$S_E(E_2)\f$ Saturation coefficient at E2
        Switch, ///< \f$I_\mathrm{sw}\f$ Rate feedback source
        Xe,     ///< \f$X_E\f$ Compounding reactance of the terminal-current magnitude
      };

      /// Buses for the IEET1B exciter model.
      enum class Ieet1bBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the IEET1B exciter model.
      enum class Ieet1bSignalInputs : size_t
      {
        ir,   ///< Optional machine terminal current, real component signal ID
        ii,   ///< Optional machine terminal current, imaginary component signal ID
        vref, ///< Optional voltage-control reference signal ID
        bias, ///< Optional steady-state regulator input signal ID
        vs,   ///< Optional stabilizer input signal signal ID
      };

      /// Signal outputs for the IEET1B exciter model.
      enum class Ieet1bSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Ieet1bMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        vr,  ///< Voltage-regulator output
        ev,  ///< Limited voltage error
      };

      /// Initial values for the IEET1B exciter model.
      enum class Ieet1bInitialValues : size_t
      {
        efd,  ///< Field-voltage output
        ir,   ///< Machine terminal current, real component
        ii,   ///< Machine terminal current, imaginary component
        vs,   ///< Stabilizer input signal
        vref, ///< Voltage-control reference
        bias, ///< Steady-state regulator input
      };

      /**
       * @brief Model data for IEET1B: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Ieet1b
       */
      template <typename real_type, typename index_type>
      using Ieet1bData =
          ComponentData<real_type,
                        index_type,
                        Ieet1bParameters,
                        Ieet1bBuses,
                        Ieet1bSignalInputs,
                        Ieet1bSignalOutputs,
                        Ieet1bMonitorableVariables,
                        Ieet1bInitialValues>;

      /// Type of the manifest of the IEET1B data
      using Ieet1bManifest = ComponentManifest<Ieet1bParameters,
                                               Ieet1bBuses,
                                               Ieet1bSignalInputs,
                                               Ieet1bSignalOutputs,
                                               Ieet1bMonitorableVariables,
                                               Ieet1bInitialValues>;

      /// Units, symbols and descriptions of the IEET1B data
      inline constexpr Ieet1bManifest IEET1B_MANIFEST{
          .class_name     = "Ieet1b",
          .description    = "Modified IEEE type 1 excitation-system model with a limited voltage error",
          .parameters     = {{
              {Ieet1bParameters::mva, "MVA", "S^\\mathrm{rate}", "Machine power base"},
              {Ieet1bParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Ieet1bParameters::Vsmax, "p.u.", "V_S^{\\max}", "Maximum voltage error"},
              {Ieet1bParameters::Vsmin, "p.u.", "V_S^{\\min}", "Minimum voltage error"},
              {Ieet1bParameters::Ka, "p.u.", "K_A", "Voltage-regulator gain"},
              {Ieet1bParameters::Ta1, "s", "T_\\mathrm{A1}", "First voltage-regulator time constant"},
              {Ieet1bParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum voltage-regulator output"},
              {Ieet1bParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum voltage-regulator output"},
              {Ieet1bParameters::Ta2, "s", "T_\\mathrm{A2}", "Second voltage-regulator time constant"},
              {Ieet1bParameters::KF1, "p.u.", "K_\\mathrm{F1}", "Rate feedback gain"},
              {Ieet1bParameters::Tf1, "s", "T_\\mathrm{F1}", "Rate feedback time constant"},
              {Ieet1bParameters::Ke, "p.u.", "K_E", "Exciter field resistance line slope margin"},
              {Ieet1bParameters::Te, "s", "T_E", "Exciter time constant"},
              {Ieet1bParameters::E1, "p.u.", "E_1", "First saturation voltage point"},
              {Ieet1bParameters::SE1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
              {Ieet1bParameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
              {Ieet1bParameters::SE2, "p.u.", "S_E(E_2)", "Saturation coefficient at E2"},
              {Ieet1bParameters::Switch, "integer", "I_\\mathrm{sw}", "Rate feedback source"},
              {Ieet1bParameters::Xe, "p.u.", "X_E", "Compounding reactance of the terminal-current magnitude"},
          }},
          .buses          = {{
              {Ieet1bBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Ieet1bSignalInputs::ir, "Machine terminal current, real component, system base"},
              {Ieet1bSignalInputs::ii, "Machine terminal current, imaginary component, system base"},
              {Ieet1bSignalInputs::vref, "Voltage-control reference"},
              {Ieet1bSignalInputs::bias, "Steady-state regulator input"},
              {Ieet1bSignalInputs::vs, "Stabilizer input signal"},
          }},
          .outputs        = {{
              {Ieet1bSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Ieet1bMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Ieet1bMonitorableVariables::vr, "p.u.", "Voltage-regulator output"},
              {Ieet1bMonitorableVariables::ev, "p.u.", "Limited voltage error"},
          }},
          .initial_values = {{
              {Ieet1bInitialValues::efd, "p.u.", "Field-voltage output"},
              {Ieet1bInitialValues::ir, "p.u.", "Machine terminal current, real component"},
              {Ieet1bInitialValues::ii, "p.u.", "Machine terminal current, imaginary component"},
              {Ieet1bInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Ieet1bInitialValues::vref, "p.u.", "Voltage-control reference"},
              {Ieet1bInitialValues::bias, "p.u.", "Steady-state regulator input"},
          }},
      };

      static_assert(IEET1B_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
