/**
 * @file IeeestData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enumerations and manifest of the IEEEST stabilizer data.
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
      /// Parameters of an `Ieeest`
      enum class IeeestParameters : size_t
      {
        A1,     ///< Notch denominator coefficient
        A2,     ///< Notch denominator coefficient
        A3,     ///< Notch denominator coefficient
        A4,     ///< Notch denominator coefficient
        A5,     ///< Notch numerator coefficient
        A6,     ///< Notch numerator coefficient
        T1,     ///< Lead-lag 1 numerator time constant
        T2,     ///< Lead-lag 1 denominator time constant
        T3,     ///< Lead-lag 2 numerator time constant
        T4,     ///< Lead-lag 2 denominator time constant
        T5,     ///< Washout numerator time constant
        T6,     ///< Washout denominator time constant
        Ks,     ///< Stabilizer gain
        Lsmin,  ///< Minimum stabilizer output limit
        Lsmax,  ///< Maximum stabilizer output limit
        Vcl,    ///< Lower input-cutout threshold, which is not supported
        Vcu,    ///< Upper input-cutout threshold, which is not supported
        Tdelay, ///< Input delay, which is not supported
      };

      /// Buses of an `Ieeest`
      enum class IeeestBuses : size_t
      {
      };

      /// Signal inputs of an `Ieeest`
      enum class IeeestSignalInputs : size_t
      {
        input, ///< Stabilizer input signal
      };

      /// Signal outputs of an `Ieeest`
      enum class IeeestSignalOutputs : size_t
      {
        output, ///< Limited stabilizer signal
      };

      /// Monitorable variables of an `Ieeest`
      enum class IeeestMonitorableVariables : size_t
      {
        vss, ///< Limited stabilizer signal
      };

      /// Initial values of an `Ieeest`
      enum class IeeestInitialValues : size_t
      {
        input,  ///< Stabilizer input signal
        output, ///< Limited stabilizer signal
      };

      /// Type of the manifest of an `Ieeest`
      using IeeestManifest = ComponentManifest<IeeestParameters,
                                               IeeestBuses,
                                               IeeestSignalInputs,
                                               IeeestSignalOutputs,
                                               IeeestMonitorableVariables,
                                               IeeestInitialValues>;

      /// Units, symbols and descriptions of an `Ieeest`
      inline constexpr IeeestManifest IEEEST_MANIFEST{
          .class_name     = "Ieeest",
          .description    = "IEEE power system stabilizer with a notch filter, lead-lag compensation, and washout",
          .parameters     = {{
              {IeeestParameters::A1, "s", "A_1", "Notch denominator coefficient"},
              {IeeestParameters::A2, "s^2", "A_2", "Notch denominator coefficient"},
              {IeeestParameters::A3, "s", "A_3", "Notch denominator coefficient"},
              {IeeestParameters::A4, "s^2", "A_4", "Notch denominator coefficient"},
              {IeeestParameters::A5, "s", "A_5", "Notch numerator coefficient"},
              {IeeestParameters::A6, "s^2", "A_6", "Notch numerator coefficient"},
              {IeeestParameters::T1, "s", "T_1", "Lead-lag 1 numerator time constant"},
              {IeeestParameters::T2, "s", "T_2", "Lead-lag 1 denominator time constant"},
              {IeeestParameters::T3, "s", "T_3", "Lead-lag 2 numerator time constant"},
              {IeeestParameters::T4, "s", "T_4", "Lead-lag 2 denominator time constant"},
              {IeeestParameters::T5, "s", "T_5", "Washout numerator time constant"},
              {IeeestParameters::T6, "s", "T_6", "Washout denominator time constant"},
              {IeeestParameters::Ks, "p.u.", "K_\\mathrm{s}", "Stabilizer gain"},
              {IeeestParameters::Lsmin, "p.u.", "L_\\mathrm{s}^{\\min}", "Minimum stabilizer output limit"},
              {IeeestParameters::Lsmax, "p.u.", "L_\\mathrm{s}^{\\max}", "Maximum stabilizer output limit"},
              {IeeestParameters::Vcl, "p.u.", "V_{\\mathrm{cl}}", "Lower input-cutout threshold, which is not supported"},
              {IeeestParameters::Vcu, "p.u.", "V_{\\mathrm{cu}}", "Upper input-cutout threshold, which is not supported"},
              {IeeestParameters::Tdelay, "s", "T_{\\mathrm{delay}}", "Input delay, which is not supported"},
          }},
          .buses          = {},
          .inputs         = {{
              {IeeestSignalInputs::input, "Stabilizer input signal"},
          }},
          .outputs        = {{
              {IeeestSignalOutputs::output, "Limited stabilizer signal"},
          }},
          .monitors       = {{
              {IeeestMonitorableVariables::vss, "p.u.", "Limited stabilizer signal"},
          }},
          .initial_values = {{
              {IeeestInitialValues::input, "p.u.", "Stabilizer input signal"},
              {IeeestInitialValues::output, "p.u.", "Limited stabilizer signal"},
          }},
      };

      static_assert(IEEEST_MANIFEST.complete());
    } // namespace Controller
  } // namespace Model
} // namespace GridKit
