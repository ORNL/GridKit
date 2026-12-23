/**
 * @file Iee2stData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the IEE2ST stabilizer model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      /// Parameter keys for the IEE2ST stabilizer model.
      enum class Iee2stParameters : size_t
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
        Vcu,   ///< \f$V_\mathrm{CU}\f$ Upper cutoff voltage
        Vcl,   ///< \f$V_\mathrm{CL}\f$ Lower cutoff voltage
      };

      /// Buses for the IEE2ST stabilizer model.
      enum class Iee2stBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the IEE2ST stabilizer model.
      enum class Iee2stSignalInputs : size_t
      {
        input1, ///< Required first stabilizer input signal ID
        input2, ///< Optional second stabilizer input signal ID
      };

      /// Signal outputs for the IEE2ST stabilizer model.
      enum class Iee2stSignalOutputs : size_t
      {
        output, ///< Optional limited stabilizer signal signal ID
      };

      /// Variables available through the monitor interface.
      enum class Iee2stMonitorableVariables : size_t
      {
        vss, ///< Limited stabilizer signal
      };

      /// Initial values for the IEE2ST stabilizer model.
      enum class Iee2stInitialValues : size_t
      {
        output, ///< Limited stabilizer signal
        input1, ///< First stabilizer input
        input2, ///< Second stabilizer input
      };

      /**
       * @brief Model data for IEE2ST: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Iee2st
       */
      template <typename real_type, typename index_type>
      using Iee2stData =
          ComponentData<real_type,
                        index_type,
                        Iee2stParameters,
                        Iee2stBuses,
                        Iee2stSignalInputs,
                        Iee2stSignalOutputs,
                        Iee2stMonitorableVariables,
                        Iee2stInitialValues>;

      /// Type of the manifest of the IEE2ST data
      using Iee2stManifest = ComponentManifest<Iee2stParameters,
                                               Iee2stBuses,
                                               Iee2stSignalInputs,
                                               Iee2stSignalOutputs,
                                               Iee2stMonitorableVariables,
                                               Iee2stInitialValues>;

      /// Units, symbols and descriptions of the IEE2ST data
      inline constexpr Iee2stManifest IEE2ST_MANIFEST{
          .class_name     = "Iee2st",
          .description    = "Dual-input stabilizer model with a terminal-voltage window",
          .parameters     = {{
              {Iee2stParameters::K1, "p.u.", "K_1", "First input gain"},
              {Iee2stParameters::K2, "p.u.", "K_2", "Second input gain"},
              {Iee2stParameters::T1, "s", "T_1", "First input time constant"},
              {Iee2stParameters::T2, "s", "T_2", "Second input time constant"},
              {Iee2stParameters::T3, "s", "T_3", "Washout numerator time constant"},
              {Iee2stParameters::T4, "s", "T_4", "Washout denominator time constant"},
              {Iee2stParameters::T5, "s", "T_5", "First lead-lag numerator time constant"},
              {Iee2stParameters::T6, "s", "T_6", "First lead-lag denominator time constant"},
              {Iee2stParameters::T7, "s", "T_7", "Second lead-lag numerator time constant"},
              {Iee2stParameters::T8, "s", "T_8", "Second lead-lag denominator time constant"},
              {Iee2stParameters::T9, "s", "T_9", "Third lead-lag numerator time constant"},
              {Iee2stParameters::T10, "s", "T_{10}", "Third lead-lag denominator time constant"},
              {Iee2stParameters::Lsmax, "p.u.", "L_S^{\\max}", "Maximum stabilizer output"},
              {Iee2stParameters::Lsmin, "p.u.", "L_S^{\\min}", "Minimum stabilizer output"},
              {Iee2stParameters::Vcu, "p.u.", "V_\\mathrm{CU}", "Upper cutoff voltage"},
              {Iee2stParameters::Vcl, "p.u.", "V_\\mathrm{CL}", "Lower cutoff voltage"},
          }},
          .buses          = {{
              {Iee2stBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Iee2stSignalInputs::input1, "First stabilizer input"},
              {Iee2stSignalInputs::input2, "Second stabilizer input"},
          }},
          .outputs        = {{
              {Iee2stSignalOutputs::output, "Limited stabilizer signal"},
          }},
          .monitors       = {{
              {Iee2stMonitorableVariables::vss, "p.u.", "Limited stabilizer signal"},
          }},
          .initial_values = {{
              {Iee2stInitialValues::output, "p.u.", "Limited stabilizer signal"},
              {Iee2stInitialValues::input1, "p.u.", "First stabilizer input"},
              {Iee2stInitialValues::input2, "p.u.", "Second stabilizer input"},
          }},
      };

      static_assert(IEE2ST_MANIFEST.complete());
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
