/**
 * @file St2cutData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the ST2CUT stabilizer model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      /// Parameter keys for the ST2CUT stabilizer model.
      enum class St2cutParameters : size_t
      {
        K1,    ///< \f$K_1\f$ First input gain
        K2,    ///< \f$K_2\f$ Second input gain
        T1,    ///< \f$T_1\f$ First input time constant
        T2,    ///< \f$T_2\f$ Second input time constant
        T3,    ///< \f$T_3\f$ Washout numerator time constant
        T4,    ///< \f$T_4\f$ Washout denominator time constant
        T5,    ///< \f$T_5\f$ First lead-lag numerator time constant
        T6,    ///< \f$T_6\f$ First lead-lag denominator time constant
        T7,    ///< \f$T_7\f$ Second lead-lag numerator time constant
        T8,    ///< \f$T_8\f$ Second lead-lag denominator time constant
        T9,    ///< \f$T_9\f$ Third lead-lag numerator time constant
        T10,   ///< \f$T_{10}\f$ Third lead-lag denominator time constant
        Lsmax, ///< \f$L_S^{\max}\f$ Maximum stabilizer output
        Lsmin, ///< \f$L_S^{\min}\f$ Minimum stabilizer output
        Vcu,   ///< \f$V_\mathrm{CU}\f$ Upper cutout threshold
        Vcl,   ///< \f$V_\mathrm{CL}\f$ Lower cutout threshold
      };

      /// Buses for the ST2CUT stabilizer model.
      enum class St2cutBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the ST2CUT stabilizer model.
      enum class St2cutSignalInputs : size_t
      {
        input1, ///< Required first stabilizer input signal ID
        input2, ///< Optional second stabilizer input signal ID
      };

      /// Signal outputs for the ST2CUT stabilizer model.
      enum class St2cutSignalOutputs : size_t
      {
        output, ///< Optional limited stabilizer signal signal ID
      };

      /// Variables available through the monitor interface.
      enum class St2cutMonitorableVariables : size_t
      {
        vss, ///< Limited stabilizer signal
      };

      /// Initial values for the ST2CUT stabilizer model.
      enum class St2cutInitialValues : size_t
      {
        output, ///< Limited stabilizer signal
        input1, ///< First stabilizer input
        input2, ///< Second stabilizer input
      };

      /**
       * @brief Model data for ST2CUT: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see St2cut
       */
      template <typename real_type, typename index_type>
      using St2cutData =
          ComponentData<real_type,
                        index_type,
                        St2cutParameters,
                        St2cutBuses,
                        St2cutSignalInputs,
                        St2cutSignalOutputs,
                        St2cutMonitorableVariables,
                        St2cutInitialValues>;

      /// Type of the manifest of the ST2CUT data
      using St2cutManifest = ComponentManifest<St2cutParameters,
                                               St2cutBuses,
                                               St2cutSignalInputs,
                                               St2cutSignalOutputs,
                                               St2cutMonitorableVariables,
                                               St2cutInitialValues>;

      /// Units, symbols and descriptions of the ST2CUT data
      inline constexpr St2cutManifest ST2CUT_MANIFEST{
          .class_name     = "St2cut",
          .description    = "Dual-input stabilizer model with a terminal-voltage cutout",
          .parameters     = {{
              {St2cutParameters::K1, "p.u.", "K_1", "First input gain"},
              {St2cutParameters::K2, "p.u.", "K_2", "Second input gain"},
              {St2cutParameters::T1, "s", "T_1", "First input time constant"},
              {St2cutParameters::T2, "s", "T_2", "Second input time constant"},
              {St2cutParameters::T3, "s", "T_3", "Washout numerator time constant"},
              {St2cutParameters::T4, "s", "T_4", "Washout denominator time constant"},
              {St2cutParameters::T5, "s", "T_5", "First lead-lag numerator time constant"},
              {St2cutParameters::T6, "s", "T_6", "First lead-lag denominator time constant"},
              {St2cutParameters::T7, "s", "T_7", "Second lead-lag numerator time constant"},
              {St2cutParameters::T8, "s", "T_8", "Second lead-lag denominator time constant"},
              {St2cutParameters::T9, "s", "T_9", "Third lead-lag numerator time constant"},
              {St2cutParameters::T10, "s", "T_{10}", "Third lead-lag denominator time constant"},
              {St2cutParameters::Lsmax, "p.u.", "L_S^{\\max}", "Maximum stabilizer output"},
              {St2cutParameters::Lsmin, "p.u.", "L_S^{\\min}", "Minimum stabilizer output"},
              {St2cutParameters::Vcu, "p.u.", "V_\\mathrm{CU}", "Upper cutout threshold"},
              {St2cutParameters::Vcl, "p.u.", "V_\\mathrm{CL}", "Lower cutout threshold"},
          }},
          .buses          = {{
              {St2cutBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {St2cutSignalInputs::input1, "First stabilizer input"},
              {St2cutSignalInputs::input2, "Second stabilizer input"},
          }},
          .outputs        = {{
              {St2cutSignalOutputs::output, "Limited stabilizer signal"},
          }},
          .monitors       = {{
              {St2cutMonitorableVariables::vss, "p.u.", "Limited stabilizer signal"},
          }},
          .initial_values = {{
              {St2cutInitialValues::output, "p.u.", "Limited stabilizer signal"},
              {St2cutInitialValues::input1, "p.u.", "First stabilizer input"},
              {St2cutInitialValues::input2, "p.u.", "Second stabilizer input"},
          }},
      };

      static_assert(ST2CUT_MANIFEST.complete());
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
