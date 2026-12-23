/**
 * @file StbsvcData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the STBSVC stabilizer model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      /// Parameter keys for the STBSVC stabilizer model.
      enum class StbsvcParameters : size_t
      {
        Ks1,  ///< \f$K_\mathrm{S1}\f$ First input gain
        Ts7,  ///< \f$T_\mathrm{S7}\f$ First input time constant
        Ts8,  ///< \f$T_\mathrm{S8}\f$ First lead-lag numerator time constant
        Ts9,  ///< \f$T_\mathrm{S9}\f$ First lead-lag denominator time constant
        Ts13, ///< \f$T_\mathrm{S13}\f$ Washout numerator time constant
        Ts14, ///< \f$T_\mathrm{S14}\f$ Washout denominator time constant
        Ks3,  ///< \f$K_\mathrm{S3}\f$ Output gain
        Vscs, ///< \f$V_\mathrm{SCS}\f$ Output limit
        Ks2,  ///< \f$K_\mathrm{S2}\f$ Second input gain
        Ts10, ///< \f$T_\mathrm{S10}\f$ Second input time constant
        Ts11, ///< \f$T_\mathrm{S11}\f$ Second lead-lag numerator time constant
        Ts12, ///< \f$T_\mathrm{S12}\f$ Second lead-lag denominator time constant
      };

      /// Buses for the STBSVC stabilizer model.
      enum class StbsvcBuses : size_t
      {
      };

      /// Signal inputs for the STBSVC stabilizer model.
      enum class StbsvcSignalInputs : size_t
      {
        input1, ///< Required first stabilizer input signal ID
        input2, ///< Optional second stabilizer input signal ID
      };

      /// Signal outputs for the STBSVC stabilizer model.
      enum class StbsvcSignalOutputs : size_t
      {
        output, ///< Optional limited stabilizer signal signal ID
      };

      /// Variables available through the monitor interface.
      enum class StbsvcMonitorableVariables : size_t
      {
        vss, ///< Limited stabilizer signal
      };

      /// Initial values for the STBSVC stabilizer model.
      enum class StbsvcInitialValues : size_t
      {
        output, ///< Limited stabilizer signal
        input1, ///< First stabilizer input
        input2, ///< Second stabilizer input
      };

      /**
       * @brief Model data for STBSVC: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Stbsvc
       */
      template <typename real_type, typename index_type>
      using StbsvcData =
          ComponentData<real_type,
                        index_type,
                        StbsvcParameters,
                        StbsvcBuses,
                        StbsvcSignalInputs,
                        StbsvcSignalOutputs,
                        StbsvcMonitorableVariables,
                        StbsvcInitialValues>;

      /// Type of the manifest of the STBSVC data
      using StbsvcManifest = ComponentManifest<StbsvcParameters,
                                               StbsvcBuses,
                                               StbsvcSignalInputs,
                                               StbsvcSignalOutputs,
                                               StbsvcMonitorableVariables,
                                               StbsvcInitialValues>;

      /// Units, symbols and descriptions of the STBSVC data
      inline constexpr StbsvcManifest STBSVC_MANIFEST{
          .class_name     = "Stbsvc",
          .description    = "Supplementary dual-input stabilizer model for a static var compensator",
          .parameters     = {{
              {StbsvcParameters::Ks1, "p.u.", "K_\\mathrm{S1}", "First input gain"},
              {StbsvcParameters::Ts7, "s", "T_\\mathrm{S7}", "First input time constant"},
              {StbsvcParameters::Ts8, "s", "T_\\mathrm{S8}", "First lead-lag numerator time constant"},
              {StbsvcParameters::Ts9, "s", "T_\\mathrm{S9}", "First lead-lag denominator time constant"},
              {StbsvcParameters::Ts13, "s", "T_\\mathrm{S13}", "Washout numerator time constant"},
              {StbsvcParameters::Ts14, "s", "T_\\mathrm{S14}", "Washout denominator time constant"},
              {StbsvcParameters::Ks3, "p.u.", "K_\\mathrm{S3}", "Output gain"},
              {StbsvcParameters::Vscs, "p.u.", "V_\\mathrm{SCS}", "Output limit"},
              {StbsvcParameters::Ks2, "p.u.", "K_\\mathrm{S2}", "Second input gain"},
              {StbsvcParameters::Ts10, "s", "T_\\mathrm{S10}", "Second input time constant"},
              {StbsvcParameters::Ts11, "s", "T_\\mathrm{S11}", "Second lead-lag numerator time constant"},
              {StbsvcParameters::Ts12, "s", "T_\\mathrm{S12}", "Second lead-lag denominator time constant"},
          }},
          .buses          = {},
          .inputs         = {{
              {StbsvcSignalInputs::input1, "First stabilizer input"},
              {StbsvcSignalInputs::input2, "Second stabilizer input"},
          }},
          .outputs        = {{
              {StbsvcSignalOutputs::output, "Limited stabilizer signal"},
          }},
          .monitors       = {{
              {StbsvcMonitorableVariables::vss, "p.u.", "Limited stabilizer signal"},
          }},
          .initial_values = {{
              {StbsvcInitialValues::output, "p.u.", "Limited stabilizer signal"},
              {StbsvcInitialValues::input1, "p.u.", "First stabilizer input"},
              {StbsvcInitialValues::input2, "p.u.", "Second stabilizer input"},
          }},
      };

      static_assert(STBSVC_MANIFEST.complete());
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
