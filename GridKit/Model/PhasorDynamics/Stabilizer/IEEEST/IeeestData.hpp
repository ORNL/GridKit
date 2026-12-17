/**
 * @file IeeestData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for IEEEST Stabilizer
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      /**
       * @brief Parameter keys for IEEEST Stabilizer model.
       */
      enum class IeeestParameters : size_t
      {
        A1,     ///< \f$A_1\f$ Notch-filter denominator coefficient
        A2,     ///< \f$A_2\f$ Notch-filter denominator coefficient
        A3,     ///< \f$A_3\f$ Notch-filter denominator coefficient
        A4,     ///< \f$A_4\f$ Notch-filter denominator coefficient
        A5,     ///< \f$A_5\f$ Notch-filter numerator coefficient
        A6,     ///< \f$A_6\f$ Notch-filter numerator coefficient
        T1,     ///< \f$T_1\f$ Lead-lag 1 numerator time constant
        T2,     ///< \f$T_2\f$ Lead-lag 1 denominator time constant
        T3,     ///< \f$T_3\f$ Lead-lag 2 numerator time constant
        T4,     ///< \f$T_4\f$ Lead-lag 2 denominator time constant
        T5,     ///< \f$T_5\f$ Washout numerator time constant
        T6,     ///< \f$T_6\f$ Washout denominator time constant
        Ks,     ///< \f$K_s\f$ Stabilizer gain
        Lsmin,  ///< \f$L_s^{\min}\f$ Minimum stabilizer output limit
        Lsmax,  ///< \f$L_s^{\max}\f$ Maximum stabilizer output limit
        Vcl,    ///< \f$V_{\mathrm{cl}}\f$ Unsupported lower input-cutout threshold
        Vcu,    ///< \f$V_{\mathrm{cu}}\f$ Unsupported upper input-cutout threshold
        Tdelay, ///< \f$T_{\mathrm{delay}}\f$ Unsupported input delay
      };

      /**
       * @brief Bus keys for IEEEST Stabilizer model.
       */
      enum class IeeestBuses : size_t
      {
      };

      /**
       * @brief Signal input keys for IEEEST Stabilizer model.
       */
      enum class IeeestSignalInputs : size_t
      {
        input, ///< Unique ID of the stabilizer input signal
      };

      /**
       * @brief Signal output keys for IEEEST Stabilizer model.
       */
      enum class IeeestSignalOutputs : size_t
      {
        output, ///< Unique ID of the stabilizer output signal
      };

      /**
       * @brief Monitorable variables for IEEEST Stabilizer model.
       */
      enum class IeeestMonitorableVariables : size_t
      {
        vss, ///< \f$V_{\mathrm{ss}}\f$ Limited stabilizer signal and model output
      };

      /**
       * @brief Initial value keys for IEEEST Stabilizer model.
       */
      enum class IeeestInitialValues : size_t
      {
        input,
        output,
      };

      /**
       * @brief Contains modeling data for a IEEEST Stabilizer model.
       *
       * @tparam real_type  Real parameter data type
       * @tparam index_type Integer parameter data type
       */
      template <typename real_type, typename index_type>
      using IeeestData =
          ComponentData<real_type,
                        index_type,
                        IeeestParameters,
                        IeeestBuses,
                        IeeestSignalInputs,
                        IeeestSignalOutputs,
                        IeeestMonitorableVariables,
                        IeeestInitialValues>;

      /// Type of the manifest of the IEEEST data
      using IeeestManifest = ComponentManifest<IeeestParameters,
                                               IeeestBuses,
                                               IeeestSignalInputs,
                                               IeeestSignalOutputs,
                                               IeeestMonitorableVariables,
                                               IeeestInitialValues>;

      /// Units, symbols and descriptions of the IEEEST data
      inline constexpr IeeestManifest IEEEST_MANIFEST{
          .class_name     = "Ieeest",
          .description    = "IEEE power system stabilizer with a notch filter, lead-lag compensation, and washout",
          .parameters     = {{
              {IeeestParameters::A1, "s", "A_1", "Notch denominator coefficient"},
              {IeeestParameters::A2, "s²", "A_2", "Notch denominator coefficient"},
              {IeeestParameters::A3, "s", "A_3", "Notch denominator coefficient"},
              {IeeestParameters::A4, "s²", "A_4", "Notch denominator coefficient"},
              {IeeestParameters::A5, "s", "A_5", "Notch numerator coefficient"},
              {IeeestParameters::A6, "s²", "A_6", "Notch numerator coefficient"},
              {IeeestParameters::T1, "s", "T_1", "Lead-lag 1 numerator time constant"},
              {IeeestParameters::T2, "s", "T_2", "Lead-lag 1 denominator time constant"},
              {IeeestParameters::T3, "s", "T_3", "Lead-lag 2 numerator time constant"},
              {IeeestParameters::T4, "s", "T_4", "Lead-lag 2 denominator time constant"},
              {IeeestParameters::T5, "s", "T_5", "Washout numerator time constant"},
              {IeeestParameters::T6, "s", "T_6", "Washout denominator time constant"},
              {IeeestParameters::Ks, "p.u.", "K_\\mathrm{s}", "Stabilizer gain"},
              {IeeestParameters::Lsmin, "p.u.", "L_\\mathrm{s}^{\\min}", "Minimum stabilizer output limit"},
              {IeeestParameters::Lsmax, "p.u.", "L_\\mathrm{s}^{\\max}", "Maximum stabilizer output limit"},
              {IeeestParameters::Vcl, "p.u.", "V_{\\mathrm{cl}}", "Unsupported lower input-cutout threshold"},
              {IeeestParameters::Vcu, "p.u.", "V_{\\mathrm{cu}}", "Unsupported upper input-cutout threshold"},
              {IeeestParameters::Tdelay, "s", "T_{\\mathrm{delay}}", "Unsupported input delay"},
          }},
          .buses          = {},
          .inputs         = {{
              {IeeestSignalInputs::input, "Required stabilizer input signal"},
          }},
          .outputs        = {{
              {IeeestSignalOutputs::output, "Limited stabilizer output signal"},
          }},
          .monitors       = {{
              {IeeestMonitorableVariables::vss, "p.u.", "Limited stabilizer signal"},
          }},
          .initial_values = {{
              {IeeestInitialValues::input, "p.u.", "Stabilizer input"},
              {IeeestInitialValues::output, "p.u.", "Stabilizer output"},
          }},
      };

      static_assert(IEEEST_MANIFEST.complete());
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
