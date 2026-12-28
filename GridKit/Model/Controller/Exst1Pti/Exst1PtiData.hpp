/**
 * @file Exst1PtiData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enumerations and manifest of the EXST1-PTI exciter data.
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
      /// Parameters of an `Exst1Pti`
      enum class Exst1PtiParameters : size_t
      {
        Tr,    ///< Time constant for voltage sensing
        Vimax, ///< Maximum voltage error
        Vimin, ///< Minimum voltage error
        Tc,    ///< Numerator time constant of the lead-lag
        Tb,    ///< Denominator time constant of the lead-lag
        Ka,    ///< Voltage regulator gain
        Ta,    ///< Voltage regulator time constant
        Vrmax, ///< Maximum field voltage per unit of terminal voltage
        Vrmin, ///< Minimum field voltage per unit of terminal voltage
        Kc,    ///< Rectifier loading factor
        Kf,    ///< Coefficient for feedback
        Tf,    ///< Time constant for feedback
      };

      /// Buses of an `Exst1Pti`
      enum class Exst1PtiBuses : size_t
      {
      };

      /// Signal inputs of an `Exst1Pti`
      enum class Exst1PtiSignalInputs : size_t
      {
        ec,   ///< Terminal-voltage magnitude
        ifd,  ///< Field current on the exciter base
        vref, ///< Voltage-control reference
        vs,   ///< Stabilizer signal
        vuel, ///< Under-excitation limiter signal
        voel, ///< Over-excitation limiter signal
      };

      /// Signal outputs of an `Exst1Pti`
      enum class Exst1PtiSignalOutputs : size_t
      {
        efd, ///< Field voltage
      };

      /// Monitorable variables of an `Exst1Pti`
      enum class Exst1PtiMonitorableVariables : size_t
      {
        efd, ///< Field voltage
        vc,  ///< Sensed terminal voltage
        xll, ///< Lead-lag state
        va,  ///< Voltage regulator output
        xf,  ///< Stabilizing feedback state
        vi,  ///< Limited voltage error
      };

      /// Initial values of an `Exst1Pti`
      enum class Exst1PtiInitialValues : size_t
      {
        ec,   ///< Terminal-voltage magnitude
        ifd,  ///< Field current on the exciter base
        vref, ///< Voltage-control reference
        vs,   ///< Stabilizer signal
        vuel, ///< Under-excitation limiter signal
        voel, ///< Over-excitation limiter signal
        efd,  ///< Field voltage
      };

      /// Type of the manifest of an `Exst1Pti`
      using Exst1PtiManifest = ComponentManifest<Exst1PtiParameters,
                                                 Exst1PtiBuses,
                                                 Exst1PtiSignalInputs,
                                                 Exst1PtiSignalOutputs,
                                                 Exst1PtiMonitorableVariables,
                                                 Exst1PtiInitialValues>;

      /// Units, symbols and descriptions of an `Exst1Pti`
      inline constexpr Exst1PtiManifest EXST1PTI_MANIFEST{
          .class_name     = "Exst1Pti",
          .description    = "Static excitation-system model",
          .parameters     = {{
              {Exst1PtiParameters::Tr, "s", "T_R", "Time constant for voltage sensing"},
              {Exst1PtiParameters::Vimax, "p.u.", "V_I^{\\max}", "Maximum voltage error"},
              {Exst1PtiParameters::Vimin, "p.u.", "V_I^{\\min}", "Minimum voltage error"},
              {Exst1PtiParameters::Tc, "s", "T_C", "Numerator time constant of the lead-lag"},
              {Exst1PtiParameters::Tb, "s", "T_B", "Denominator time constant of the lead-lag"},
              {Exst1PtiParameters::Ka, "p.u.", "K_A", "Voltage regulator gain"},
              {Exst1PtiParameters::Ta, "s", "T_A", "Voltage regulator time constant"},
              {Exst1PtiParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum field voltage per unit of terminal voltage"},
              {Exst1PtiParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum field voltage per unit of terminal voltage"},
              {Exst1PtiParameters::Kc, "p.u.", "K_C", "Rectifier loading factor"},
              {Exst1PtiParameters::Kf, "p.u.", "K_F", "Coefficient for feedback"},
              {Exst1PtiParameters::Tf, "s", "T_F", "Time constant for feedback"},
          }},
          .buses          = {},
          .inputs         = {{
              {Exst1PtiSignalInputs::ec, "Terminal-voltage magnitude"},
              {Exst1PtiSignalInputs::ifd, "Field current on the exciter base"},
              {Exst1PtiSignalInputs::vref, "Voltage-control reference"},
              {Exst1PtiSignalInputs::vs, "Stabilizer signal"},
              {Exst1PtiSignalInputs::vuel, "Under-excitation limiter signal"},
              {Exst1PtiSignalInputs::voel, "Over-excitation limiter signal"},
          }},
          .outputs        = {{
              {Exst1PtiSignalOutputs::efd, "Field voltage"},
          }},
          .monitors       = {{
              {Exst1PtiMonitorableVariables::efd, "p.u.", "Field voltage"},
              {Exst1PtiMonitorableVariables::vc, "p.u.", "Sensed terminal voltage"},
              {Exst1PtiMonitorableVariables::xll, "p.u.", "Lead-lag state"},
              {Exst1PtiMonitorableVariables::va, "p.u.", "Voltage regulator output"},
              {Exst1PtiMonitorableVariables::xf, "p.u.", "Stabilizing feedback state"},
              {Exst1PtiMonitorableVariables::vi, "p.u.", "Limited voltage error"},
          }},
          .initial_values = {{
              {Exst1PtiInitialValues::ec, "p.u.", "Terminal-voltage magnitude"},
              {Exst1PtiInitialValues::ifd, "p.u.", "Field current on the exciter base"},
              {Exst1PtiInitialValues::vref, "p.u.", "Voltage-control reference"},
              {Exst1PtiInitialValues::vs, "p.u.", "Stabilizer signal"},
              {Exst1PtiInitialValues::vuel, "p.u.", "Under-excitation limiter signal"},
              {Exst1PtiInitialValues::voel, "p.u.", "Over-excitation limiter signal"},
              {Exst1PtiInitialValues::efd, "p.u.", "Field voltage"},
          }},
      };

      static_assert(EXST1PTI_MANIFEST.complete());
    } // namespace Controller
  } // namespace Model
} // namespace GridKit
