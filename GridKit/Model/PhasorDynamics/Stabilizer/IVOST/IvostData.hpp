/**
 * @file IvostData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the IVOST stabilizer model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      /// Parameter keys for the IVOST stabilizer model.
      enum class IvostParameters : size_t
      {
        mva,   ///< \f$S^\mathrm{mach}\f$ Machine power base
        K1,    ///< \f$K_1\f$ First stage gain
        A1,    ///< \f$A_1\f$ First stage numerator constant
        A2,    ///< \f$A_2\f$ First stage denominator constant
        T1,    ///< \f$T_1\f$ First stage numerator time constant
        T2,    ///< \f$T_2\f$ First stage denominator time constant
        VMax1, ///< \f$V_1^{\max}\f$ First stage maximum output
        VMin1, ///< \f$V_1^{\min}\f$ First stage minimum output
        K3,    ///< \f$K_3\f$ Second stage gain
        A3,    ///< \f$A_3\f$ Second stage numerator constant
        A4,    ///< \f$A_4\f$ Second stage denominator constant
        T3,    ///< \f$T_3\f$ Second stage numerator time constant
        T4,    ///< \f$T_4\f$ Second stage denominator time constant
        VMax3, ///< \f$V_3^{\max}\f$ Second stage maximum output
        VMin3, ///< \f$V_3^{\min}\f$ Second stage minimum output
        K5,    ///< \f$K_5\f$ Third stage gain
        A5,    ///< \f$A_5\f$ Third stage numerator constant
        A6,    ///< \f$A_6\f$ Third stage denominator constant
        T5,    ///< \f$T_5\f$ Third stage numerator time constant
        T6,    ///< \f$T_6\f$ Third stage denominator time constant
        VMax5, ///< \f$V_5^{\max}\f$ Third stage maximum output
        VMin5, ///< \f$V_5^{\min}\f$ Third stage minimum output
      };

      /// Buses for the IVOST stabilizer model.
      enum class IvostBuses : size_t
      {
      };

      /// Signal inputs for the IVOST stabilizer model.
      enum class IvostSignalInputs : size_t
      {
        pelec, ///< Required machine electrical power signal ID
      };

      /// Signal outputs for the IVOST stabilizer model.
      enum class IvostSignalOutputs : size_t
      {
        output, ///< Optional limited stabilizer signal signal ID
      };

      /// Variables available through the monitor interface.
      enum class IvostMonitorableVariables : size_t
      {
        vss, ///< Limited stabilizer signal
      };

      /// Initial values for the IVOST stabilizer model.
      enum class IvostInitialValues : size_t
      {
        output, ///< Limited stabilizer signal
        pelec,  ///< Machine electrical power
      };

      /**
       * @brief Model data for IVOST: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Ivost
       */
      template <typename real_type, typename index_type>
      using IvostData =
          ComponentData<real_type,
                        index_type,
                        IvostParameters,
                        IvostBuses,
                        IvostSignalInputs,
                        IvostSignalOutputs,
                        IvostMonitorableVariables,
                        IvostInitialValues>;

      /// Type of the manifest of the IVOST data
      using IvostManifest = ComponentManifest<IvostParameters,
                                              IvostBuses,
                                              IvostSignalInputs,
                                              IvostSignalOutputs,
                                              IvostMonitorableVariables,
                                              IvostInitialValues>;

      /// Units, symbols and descriptions of the IVOST data
      inline constexpr IvostManifest IVOST_MANIFEST{
          .class_name     = "Ivost",
          .description    = "IVO power-sensitive stabilizer model with three gain and lead-lag stages",
          .parameters     = {{
              {IvostParameters::mva, "MVA", "S^\\mathrm{mach}", "Machine power base"},
              {IvostParameters::K1, "p.u.", "K_1", "First stage gain"},
              {IvostParameters::A1, "p.u.", "A_1", "First stage numerator constant"},
              {IvostParameters::A2, "p.u.", "A_2", "First stage denominator constant"},
              {IvostParameters::T1, "s", "T_1", "First stage numerator time constant"},
              {IvostParameters::T2, "s", "T_2", "First stage denominator time constant"},
              {IvostParameters::VMax1, "p.u.", "V_1^{\\max}", "First stage maximum output"},
              {IvostParameters::VMin1, "p.u.", "V_1^{\\min}", "First stage minimum output"},
              {IvostParameters::K3, "p.u.", "K_3", "Second stage gain"},
              {IvostParameters::A3, "p.u.", "A_3", "Second stage numerator constant"},
              {IvostParameters::A4, "p.u.", "A_4", "Second stage denominator constant"},
              {IvostParameters::T3, "s", "T_3", "Second stage numerator time constant"},
              {IvostParameters::T4, "s", "T_4", "Second stage denominator time constant"},
              {IvostParameters::VMax3, "p.u.", "V_3^{\\max}", "Second stage maximum output"},
              {IvostParameters::VMin3, "p.u.", "V_3^{\\min}", "Second stage minimum output"},
              {IvostParameters::K5, "p.u.", "K_5", "Third stage gain"},
              {IvostParameters::A5, "p.u.", "A_5", "Third stage numerator constant"},
              {IvostParameters::A6, "p.u.", "A_6", "Third stage denominator constant"},
              {IvostParameters::T5, "s", "T_5", "Third stage numerator time constant"},
              {IvostParameters::T6, "s", "T_6", "Third stage denominator time constant"},
              {IvostParameters::VMax5, "p.u.", "V_5^{\\max}", "Third stage maximum output"},
              {IvostParameters::VMin5, "p.u.", "V_5^{\\min}", "Third stage minimum output"},
          }},
          .buses          = {},
          .inputs         = {{
              {IvostSignalInputs::pelec, "Machine electrical power, system base"},
          }},
          .outputs        = {{
              {IvostSignalOutputs::output, "Limited stabilizer signal"},
          }},
          .monitors       = {{
              {IvostMonitorableVariables::vss, "p.u.", "Limited stabilizer signal"},
          }},
          .initial_values = {{
              {IvostInitialValues::output, "p.u.", "Limited stabilizer signal"},
              {IvostInitialValues::pelec, "p.u.", "Machine electrical power"},
          }},
      };

      static_assert(IVOST_MANIFEST.complete());
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
