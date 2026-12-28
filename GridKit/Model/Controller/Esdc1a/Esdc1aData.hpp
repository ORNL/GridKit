/**
 * @file Esdc1aData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enumerations and manifest of the ESDC1A exciter data.
 */

#pragma once

#include <cstddef>

#include <GridKit/Model/ComponentManifest.hpp>

namespace GridKit
{
  namespace Model
  {
    namespace Controller
    {
      /// Parameters of an `Esdc1a`
      enum class Esdc1aParameters : size_t
      {
        Tr,     ///< Voltage transducer time constant
        Ka,     ///< Voltage-regulator gain
        Ta,     ///< Voltage-regulator time constant
        Tb,     ///< Input lead-lag denominator time constant
        Tc,     ///< Input lead-lag numerator time constant
        Vrmax,  ///< Maximum voltage-regulator output
        Vrmin,  ///< Minimum voltage-regulator output
        Ke,     ///< Exciter field resistance line slope margin, 0 requests automatic calculation
        Te,     ///< Exciter time constant
        Kf,     ///< Stabilizing feedback gain
        Tf1,    ///< Stabilizing feedback time constant
        Spdmlt, ///< Field-voltage speed-multiplier flag
        E1,     ///< First saturation voltage point
        Se1,    ///< Saturation coefficient at E1
        E2,     ///< Second saturation voltage point
        Se2,    ///< Saturation coefficient at E2
        UEL,    ///< Under-excitation limiter input-routing selector
        exclim, ///< Exciter field-voltage-state lower-limit flag
      };

      /// Buses of an `Esdc1a`
      enum class Esdc1aBuses : size_t
      {
      };

      /// Signal inputs of an `Esdc1a`
      enum class Esdc1aSignalInputs : size_t
      {
        ec,    ///< Terminal-voltage magnitude
        speed, ///< Machine speed deviation
        vref,  ///< Voltage-control reference
        vs,    ///< Stabilizer signal
        vuel,  ///< Under-excitation limiter signal
      };

      /// Signal outputs of an `Esdc1a`
      enum class Esdc1aSignalOutputs : size_t
      {
        efd, ///< Field voltage
      };

      /// Monitorable variables of an `Esdc1a`
      enum class Esdc1aMonitorableVariables : size_t
      {
        efd, ///< Field voltage
        vc,  ///< Filtered terminal-voltage magnitude
        vr,  ///< Voltage-regulator output
        vf,  ///< Stabilizing feedback state
        se,  ///< Scaled-quadratic saturation contribution
        vfe, ///< Exciter feedback drive
      };

      /// Initial values of an `Esdc1a`
      enum class Esdc1aInitialValues : size_t
      {
        ec,    ///< Terminal-voltage magnitude
        speed, ///< Machine speed deviation
        vref,  ///< Voltage-control reference
        vs,    ///< Stabilizer signal
        vuel,  ///< Under-excitation limiter signal
        efd,   ///< Field voltage
      };

      /// Type of the manifest of an `Esdc1a`
      using Esdc1aManifest = ComponentManifest<Esdc1aParameters,
                                               Esdc1aBuses,
                                               Esdc1aSignalInputs,
                                               Esdc1aSignalOutputs,
                                               Esdc1aMonitorableVariables,
                                               Esdc1aInitialValues>;

      /// Units, symbols and descriptions of an `Esdc1a`
      inline constexpr Esdc1aManifest ESDC1A_MANIFEST{
          .class_name     = "Esdc1a",
          .description    = "IEEE DC1A excitation-system model",
          .parameters     = {{
              {Esdc1aParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Esdc1aParameters::Ka, "p.u.", "K_A", "Voltage-regulator gain"},
              {Esdc1aParameters::Ta, "s", "T_A", "Voltage-regulator time constant"},
              {Esdc1aParameters::Tb, "s", "T_B", "Input lead-lag denominator time constant"},
              {Esdc1aParameters::Tc, "s", "T_C", "Input lead-lag numerator time constant"},
              {Esdc1aParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum voltage-regulator output"},
              {Esdc1aParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum voltage-regulator output"},
              {Esdc1aParameters::Ke, "p.u.", "K_E", "Exciter field resistance line slope margin, 0 requests automatic calculation"},
              {Esdc1aParameters::Te, "s", "T_E", "Exciter time constant"},
              {Esdc1aParameters::Kf, "p.u.", "K_F", "Stabilizing feedback gain"},
              {Esdc1aParameters::Tf1, "s", "T_{F1}", "Stabilizing feedback time constant"},
              {Esdc1aParameters::Spdmlt, "boolean", "s_{\\mathrm{spd}}", "Field-voltage speed-multiplier flag"},
              {Esdc1aParameters::E1, "p.u.", "E_1", "First saturation voltage point"},
              {Esdc1aParameters::Se1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
              {Esdc1aParameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
              {Esdc1aParameters::Se2, "p.u.", "S_E(E_2)", "Saturation coefficient at E2"},
              {Esdc1aParameters::UEL, "integer", "I_{\\mathrm{uel}}", "Under-excitation limiter input-routing selector"},
              {Esdc1aParameters::exclim, "boolean", "s_{\\mathrm{lim}}", "Exciter field-voltage-state lower-limit flag"},
          }},
          .buses          = {},
          .inputs         = {{
              {Esdc1aSignalInputs::ec, "Terminal-voltage magnitude"},
              {Esdc1aSignalInputs::speed, "Machine speed deviation"},
              {Esdc1aSignalInputs::vref, "Voltage-control reference"},
              {Esdc1aSignalInputs::vs, "Stabilizer signal"},
              {Esdc1aSignalInputs::vuel, "Under-excitation limiter signal"},
          }},
          .outputs        = {{
              {Esdc1aSignalOutputs::efd, "Field voltage"},
          }},
          .monitors       = {{
              {Esdc1aMonitorableVariables::efd, "p.u.", "Field voltage"},
              {Esdc1aMonitorableVariables::vc, "p.u.", "Filtered terminal-voltage magnitude"},
              {Esdc1aMonitorableVariables::vr, "p.u.", "Voltage-regulator output"},
              {Esdc1aMonitorableVariables::vf, "p.u.", "Stabilizing feedback state"},
              {Esdc1aMonitorableVariables::se, "p.u.", "Scaled-quadratic saturation contribution"},
              {Esdc1aMonitorableVariables::vfe, "p.u.", "Exciter feedback drive"},
          }},
          .initial_values = {{
              {Esdc1aInitialValues::ec, "p.u.", "Terminal-voltage magnitude"},
              {Esdc1aInitialValues::speed, "p.u.", "Machine speed deviation"},
              {Esdc1aInitialValues::vref, "p.u.", "Voltage-control reference"},
              {Esdc1aInitialValues::vs, "p.u.", "Stabilizer signal"},
              {Esdc1aInitialValues::vuel, "p.u.", "Under-excitation limiter signal"},
              {Esdc1aInitialValues::efd, "p.u.", "Field voltage"},
          }},
      };

      static_assert(ESDC1A_MANIFEST.complete());
    } // namespace Controller
  } // namespace Model
} // namespace GridKit
