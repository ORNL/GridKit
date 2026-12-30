/**
 * @file LhfrtData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the LHFRT relay model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Relay
    {
      /// Parameter keys for the LHFRT relay model.
      enum class LhfrtParameters : size_t
      {
        Fref,    ///< \f$F_\mathrm{ref}\f$ Frequency reference
        dftrp1,  ///< \f$\Delta F_1\f$ Trip level of stage 1
        dftrp2,  ///< \f$\Delta F_2\f$ Trip level of stage 2
        dftrp3,  ///< \f$\Delta F_3\f$ Trip level of stage 3
        dftrp4,  ///< \f$\Delta F_4\f$ Trip level of stage 4
        dftrp5,  ///< \f$\Delta F_5\f$ Trip level of stage 5
        dftrp6,  ///< \f$\Delta F_6\f$ Trip level of stage 6
        dftrp7,  ///< \f$\Delta F_7\f$ Trip level of stage 7
        dftrp8,  ///< \f$\Delta F_8\f$ Trip level of stage 8
        dftrp9,  ///< \f$\Delta F_9\f$ Trip level of stage 9
        dftrp10, ///< \f$\Delta F_{10}\f$ Trip level of stage 10
        dttrp1,  ///< \f$T_1\f$ Trip time of stage 1
        dttrp2,  ///< \f$T_2\f$ Trip time of stage 2
        dttrp3,  ///< \f$T_3\f$ Trip time of stage 3
        dttrp4,  ///< \f$T_4\f$ Trip time of stage 4
        dttrp5,  ///< \f$T_5\f$ Trip time of stage 5
        dttrp6,  ///< \f$T_6\f$ Trip time of stage 6
        dttrp7,  ///< \f$T_7\f$ Trip time of stage 7
        dttrp8,  ///< \f$T_8\f$ Trip time of stage 8
        dttrp9,  ///< \f$T_9\f$ Trip time of stage 9
        dttrp10, ///< \f$T_{10}\f$ Trip time of stage 10
        Alarm,   ///< \f$n_\mathrm{alarm}\f$ Alarm code
      };

      /// Buses for the LHFRT relay model.
      enum class LhfrtBuses : size_t
      {
      };

      /// Signal inputs for the LHFRT relay model.
      enum class LhfrtSignalInputs : size_t
      {
        freq, ///< Required bus frequency, absolute per unit signal ID
      };

      /// Signal outputs for the LHFRT relay model.
      enum class LhfrtSignalOutputs : size_t
      {
        trip, ///< Required trip command signal ID
      };

      /// Variables available through the monitor interface.
      enum class LhfrtMonitorableVariables : size_t
      {
        trip,  ///< Trip command
        alarm, ///< Trip command before the alarm code
        freq,  ///< Bus frequency
        x1,    ///< Normalized timer 1
        x2,    ///< Normalized timer 2
        x3,    ///< Normalized timer 3
        x4,    ///< Normalized timer 4
        x5,    ///< Normalized timer 5
        x6,    ///< Normalized timer 6
        x7,    ///< Normalized timer 7
        x8,    ///< Normalized timer 8
        x9,    ///< Normalized timer 9
        x10,   ///< Normalized timer 10
      };

      /// Initial values for the LHFRT relay model.
      enum class LhfrtInitialValues : size_t
      {
        trip, ///< Trip command
        freq, ///< Bus frequency, absolute per unit
      };

      /**
       * @brief Model data for LHFRT: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Lhfrt
       */
      template <typename real_type, typename index_type>
      using LhfrtData =
          ComponentData<real_type,
                        index_type,
                        LhfrtParameters,
                        LhfrtBuses,
                        LhfrtSignalInputs,
                        LhfrtSignalOutputs,
                        LhfrtMonitorableVariables,
                        LhfrtInitialValues>;

      /// Type of the manifest of the LHFRT data
      using LhfrtManifest = ComponentManifest<LhfrtParameters,
                                              LhfrtBuses,
                                              LhfrtSignalInputs,
                                              LhfrtSignalOutputs,
                                              LhfrtMonitorableVariables,
                                              LhfrtInitialValues>;

      /// Units, symbols and descriptions of the LHFRT data
      inline constexpr LhfrtManifest LHFRT_MANIFEST{
          .class_name     = "Lhfrt",
          .description    = "LHFRT is a low and high frequency ride-through relay of a generator",
          .parameters     = {{
              {LhfrtParameters::Fref, "Hz", "F_\\mathrm{ref}", "Frequency reference"},
              {LhfrtParameters::dftrp1, "Hz", "\\Delta F_1", "Trip level of stage 1"},
              {LhfrtParameters::dftrp2, "Hz", "\\Delta F_2", "Trip level of stage 2"},
              {LhfrtParameters::dftrp3, "Hz", "\\Delta F_3", "Trip level of stage 3"},
              {LhfrtParameters::dftrp4, "Hz", "\\Delta F_4", "Trip level of stage 4"},
              {LhfrtParameters::dftrp5, "Hz", "\\Delta F_5", "Trip level of stage 5"},
              {LhfrtParameters::dftrp6, "Hz", "\\Delta F_6", "Trip level of stage 6"},
              {LhfrtParameters::dftrp7, "Hz", "\\Delta F_7", "Trip level of stage 7"},
              {LhfrtParameters::dftrp8, "Hz", "\\Delta F_8", "Trip level of stage 8"},
              {LhfrtParameters::dftrp9, "Hz", "\\Delta F_9", "Trip level of stage 9"},
              {LhfrtParameters::dftrp10, "Hz", "\\Delta F_{10}", "Trip level of stage 10"},
              {LhfrtParameters::dttrp1, "s", "T_1", "Trip time of stage 1"},
              {LhfrtParameters::dttrp2, "s", "T_2", "Trip time of stage 2"},
              {LhfrtParameters::dttrp3, "s", "T_3", "Trip time of stage 3"},
              {LhfrtParameters::dttrp4, "s", "T_4", "Trip time of stage 4"},
              {LhfrtParameters::dttrp5, "s", "T_5", "Trip time of stage 5"},
              {LhfrtParameters::dttrp6, "s", "T_6", "Trip time of stage 6"},
              {LhfrtParameters::dttrp7, "s", "T_7", "Trip time of stage 7"},
              {LhfrtParameters::dttrp8, "s", "T_8", "Trip time of stage 8"},
              {LhfrtParameters::dttrp9, "s", "T_9", "Trip time of stage 9"},
              {LhfrtParameters::dttrp10, "s", "T_{10}", "Trip time of stage 10"},
              {LhfrtParameters::Alarm, "integer", "n_\\mathrm{alarm}", "Alarm code"},
          }},
          .buses          = {},
          .inputs         = {{
              {LhfrtSignalInputs::freq, "Bus frequency, absolute per unit"},
          }},
          .outputs        = {{
              {LhfrtSignalOutputs::trip, "Trip command"},
          }},
          .monitors       = {{
              {LhfrtMonitorableVariables::trip, "-", "Trip command"},
              {LhfrtMonitorableVariables::alarm, "-", "Trip command before the alarm code"},
              {LhfrtMonitorableVariables::freq, "p.u.", "Bus frequency"},
              {LhfrtMonitorableVariables::x1, "-", "Normalized timer 1"},
              {LhfrtMonitorableVariables::x2, "-", "Normalized timer 2"},
              {LhfrtMonitorableVariables::x3, "-", "Normalized timer 3"},
              {LhfrtMonitorableVariables::x4, "-", "Normalized timer 4"},
              {LhfrtMonitorableVariables::x5, "-", "Normalized timer 5"},
              {LhfrtMonitorableVariables::x6, "-", "Normalized timer 6"},
              {LhfrtMonitorableVariables::x7, "-", "Normalized timer 7"},
              {LhfrtMonitorableVariables::x8, "-", "Normalized timer 8"},
              {LhfrtMonitorableVariables::x9, "-", "Normalized timer 9"},
              {LhfrtMonitorableVariables::x10, "-", "Normalized timer 10"},
          }},
          .initial_values = {{
              {LhfrtInitialValues::trip, "-", "Trip command"},
              {LhfrtInitialValues::freq, "p.u.", "Bus frequency, absolute per unit"},
          }},
      };

      static_assert(LHFRT_MANIFEST.complete());
    } // namespace Relay
  } // namespace PhasorDynamics
} // namespace GridKit
