/**
 * @file Esst1aData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enumerations and manifest of the ESST1A exciter data.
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
      /// Parameters of an `Esst1a`
      enum class Esst1aParameters : size_t
      {
        UEL,   ///< Under-excitation limiter input: 1 summing, 2 input gate, 3 output gate, 0 none
        VOS,   ///< Stabilizer input: 1 voltage error, 2 regulator output
        Tr,    ///< Time constant for voltage sensing
        Vimax, ///< Maximum voltage error
        Vimin, ///< Minimum voltage error
        Tc,    ///< Numerator time constant of the first lead-lag
        Tb,    ///< Denominator time constant of the first lead-lag
        Tc1,   ///< Numerator time constant of the second lead-lag
        Tb1,   ///< Denominator time constant of the second lead-lag
        Ka,    ///< Voltage regulator gain
        Ta,    ///< Voltage regulator time constant
        Vamax, ///< Maximum voltage regulator output
        Vamin, ///< Minimum voltage regulator output
        Vrmax, ///< Maximum field voltage per unit of terminal voltage
        Vrmin, ///< Minimum field voltage per unit of terminal voltage
        Kc,    ///< Rectifier loading factor
        Kf,    ///< Coefficient for feedback
        Tf,    ///< Time constant for feedback
        Klr,   ///< Field current limiter gain
        Ilr,   ///< Field current limit
      };

      /// Buses of an `Esst1a`
      enum class Esst1aBuses : size_t
      {
      };

      /// Signal inputs of an `Esst1a`
      enum class Esst1aSignalInputs : size_t
      {
        ec,   ///< Terminal-voltage magnitude
        ifd,  ///< Field current on the exciter base
        vref, ///< Voltage-control reference
        vs,   ///< Stabilizer signal
        vuel, ///< Under-excitation limiter signal
        voel, ///< Over-excitation limiter signal
      };

      /// Signal outputs of an `Esst1a`
      enum class Esst1aSignalOutputs : size_t
      {
        efd, ///< Field voltage
      };

      /// Monitorable variables of an `Esst1a`
      enum class Esst1aMonitorableVariables : size_t
      {
        efd,  ///< Field voltage
        vc,   ///< Sensed terminal voltage
        xll,  ///< First lead-lag state
        xll1, ///< Second lead-lag state
        va,   ///< Voltage regulator output
        xf,   ///< Stabilizing feedback state
        vi,   ///< Limited voltage error
        vg,   ///< Regulator output after the limiters
      };

      /// Initial values of an `Esst1a`
      enum class Esst1aInitialValues : size_t
      {
        ec,   ///< Terminal-voltage magnitude
        ifd,  ///< Field current on the exciter base
        vref, ///< Voltage-control reference
        vs,   ///< Stabilizer signal
        vuel, ///< Under-excitation limiter signal
        voel, ///< Over-excitation limiter signal
        efd,  ///< Field voltage
      };

      /// Type of the manifest of an `Esst1a`
      using Esst1aManifest = ComponentManifest<Esst1aParameters,
                                               Esst1aBuses,
                                               Esst1aSignalInputs,
                                               Esst1aSignalOutputs,
                                               Esst1aMonitorableVariables,
                                               Esst1aInitialValues>;

      /// Units, symbols and descriptions of an `Esst1a`
      inline constexpr Esst1aManifest ESST1A_MANIFEST{
          .class_name     = "Esst1a",
          .description    = "IEEE type ST1A excitation-system model",
          .parameters     = {{
              {Esst1aParameters::UEL, "integer", "I_{\\mathrm{uel}}", "Under-excitation limiter input: 1 summing, 2 input gate, 3 output gate, 0 none"},
              {Esst1aParameters::VOS, "integer", "I_{\\mathrm{vos}}", "Stabilizer input: 1 voltage error, 2 regulator output"},
              {Esst1aParameters::Tr, "s", "T_R", "Time constant for voltage sensing"},
              {Esst1aParameters::Vimax, "p.u.", "V_I^{\\max}", "Maximum voltage error"},
              {Esst1aParameters::Vimin, "p.u.", "V_I^{\\min}", "Minimum voltage error"},
              {Esst1aParameters::Tc, "s", "T_C", "Numerator time constant of the first lead-lag"},
              {Esst1aParameters::Tb, "s", "T_B", "Denominator time constant of the first lead-lag"},
              {Esst1aParameters::Tc1, "s", "T_{C1}", "Numerator time constant of the second lead-lag"},
              {Esst1aParameters::Tb1, "s", "T_{B1}", "Denominator time constant of the second lead-lag"},
              {Esst1aParameters::Ka, "p.u.", "K_A", "Voltage regulator gain"},
              {Esst1aParameters::Ta, "s", "T_A", "Voltage regulator time constant"},
              {Esst1aParameters::Vamax, "p.u.", "V_A^{\\max}", "Maximum voltage regulator output"},
              {Esst1aParameters::Vamin, "p.u.", "V_A^{\\min}", "Minimum voltage regulator output"},
              {Esst1aParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum field voltage per unit of terminal voltage"},
              {Esst1aParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum field voltage per unit of terminal voltage"},
              {Esst1aParameters::Kc, "p.u.", "K_C", "Rectifier loading factor"},
              {Esst1aParameters::Kf, "p.u.", "K_F", "Coefficient for feedback"},
              {Esst1aParameters::Tf, "s", "T_F", "Time constant for feedback"},
              {Esst1aParameters::Klr, "p.u.", "K_{\\mathrm{LR}}", "Field current limiter gain"},
              {Esst1aParameters::Ilr, "p.u.", "I_{\\mathrm{LR}}", "Field current limit"},
          }},
          .buses          = {},
          .inputs         = {{
              {Esst1aSignalInputs::ec, "Terminal-voltage magnitude"},
              {Esst1aSignalInputs::ifd, "Field current on the exciter base"},
              {Esst1aSignalInputs::vref, "Voltage-control reference"},
              {Esst1aSignalInputs::vs, "Stabilizer signal"},
              {Esst1aSignalInputs::vuel, "Under-excitation limiter signal"},
              {Esst1aSignalInputs::voel, "Over-excitation limiter signal"},
          }},
          .outputs        = {{
              {Esst1aSignalOutputs::efd, "Field voltage"},
          }},
          .monitors       = {{
              {Esst1aMonitorableVariables::efd, "p.u.", "Field voltage"},
              {Esst1aMonitorableVariables::vc, "p.u.", "Sensed terminal voltage"},
              {Esst1aMonitorableVariables::xll, "p.u.", "First lead-lag state"},
              {Esst1aMonitorableVariables::xll1, "p.u.", "Second lead-lag state"},
              {Esst1aMonitorableVariables::va, "p.u.", "Voltage regulator output"},
              {Esst1aMonitorableVariables::xf, "p.u.", "Stabilizing feedback state"},
              {Esst1aMonitorableVariables::vi, "p.u.", "Limited voltage error"},
              {Esst1aMonitorableVariables::vg, "p.u.", "Regulator output after the limiters"},
          }},
          .initial_values = {{
              {Esst1aInitialValues::ec, "p.u.", "Terminal-voltage magnitude"},
              {Esst1aInitialValues::ifd, "p.u.", "Field current on the exciter base"},
              {Esst1aInitialValues::vref, "p.u.", "Voltage-control reference"},
              {Esst1aInitialValues::vs, "p.u.", "Stabilizer signal"},
              {Esst1aInitialValues::vuel, "p.u.", "Under-excitation limiter signal"},
              {Esst1aInitialValues::voel, "p.u.", "Over-excitation limiter signal"},
              {Esst1aInitialValues::efd, "p.u.", "Field voltage"},
          }},
      };

      static_assert(ESST1A_MANIFEST.complete());
    } // namespace Controller
  } // namespace Model
} // namespace GridKit
