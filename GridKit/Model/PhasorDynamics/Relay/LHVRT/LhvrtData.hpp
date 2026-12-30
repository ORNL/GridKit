/**
 * @file LhvrtData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the LHVRT relay model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Relay
    {
      /// Parameter keys for the LHVRT relay model.
      enum class LhvrtParameters : size_t
      {
        Vref,    ///< \f$V_\mathrm{ref}\f$ Voltage reference
        dvtrp1,  ///< \f$\Delta V_1\f$ Trip level of stage 1
        dvtrp2,  ///< \f$\Delta V_2\f$ Trip level of stage 2
        dvtrp3,  ///< \f$\Delta V_3\f$ Trip level of stage 3
        dvtrp4,  ///< \f$\Delta V_4\f$ Trip level of stage 4
        dvtrp5,  ///< \f$\Delta V_5\f$ Trip level of stage 5
        dvtrp6,  ///< \f$\Delta V_6\f$ Trip level of stage 6
        dvtrp7,  ///< \f$\Delta V_7\f$ Trip level of stage 7
        dvtrp8,  ///< \f$\Delta V_8\f$ Trip level of stage 8
        dvtrp9,  ///< \f$\Delta V_9\f$ Trip level of stage 9
        dvtrp10, ///< \f$\Delta V_{10}\f$ Trip level of stage 10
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

      /// Buses for the LHVRT relay model.
      enum class LhvrtBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the LHVRT relay model.
      enum class LhvrtSignalInputs : size_t
      {
      };

      /// Signal outputs for the LHVRT relay model.
      enum class LhvrtSignalOutputs : size_t
      {
        trip, ///< Required trip command signal ID
      };

      /// Variables available through the monitor interface.
      enum class LhvrtMonitorableVariables : size_t
      {
        trip,  ///< Trip command
        alarm, ///< Trip command before the alarm code
        vt,    ///< Terminal voltage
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

      /// Initial values for the LHVRT relay model.
      enum class LhvrtInitialValues : size_t
      {
        trip, ///< Trip command
      };

      /**
       * @brief Model data for LHVRT: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Lhvrt
       */
      template <typename real_type, typename index_type>
      using LhvrtData =
          ComponentData<real_type,
                        index_type,
                        LhvrtParameters,
                        LhvrtBuses,
                        LhvrtSignalInputs,
                        LhvrtSignalOutputs,
                        LhvrtMonitorableVariables,
                        LhvrtInitialValues>;

      /// Type of the manifest of the LHVRT data
      using LhvrtManifest = ComponentManifest<LhvrtParameters,
                                              LhvrtBuses,
                                              LhvrtSignalInputs,
                                              LhvrtSignalOutputs,
                                              LhvrtMonitorableVariables,
                                              LhvrtInitialValues>;

      /// Units, symbols and descriptions of the LHVRT data
      inline constexpr LhvrtManifest LHVRT_MANIFEST{
          .class_name     = "Lhvrt",
          .description    = "LHVRT is a low and high voltage ride-through relay of a generator",
          .parameters     = {{
              {LhvrtParameters::Vref, "p.u.", "V_\\mathrm{ref}", "Voltage reference"},
              {LhvrtParameters::dvtrp1, "p.u.", "\\Delta V_1", "Trip level of stage 1"},
              {LhvrtParameters::dvtrp2, "p.u.", "\\Delta V_2", "Trip level of stage 2"},
              {LhvrtParameters::dvtrp3, "p.u.", "\\Delta V_3", "Trip level of stage 3"},
              {LhvrtParameters::dvtrp4, "p.u.", "\\Delta V_4", "Trip level of stage 4"},
              {LhvrtParameters::dvtrp5, "p.u.", "\\Delta V_5", "Trip level of stage 5"},
              {LhvrtParameters::dvtrp6, "p.u.", "\\Delta V_6", "Trip level of stage 6"},
              {LhvrtParameters::dvtrp7, "p.u.", "\\Delta V_7", "Trip level of stage 7"},
              {LhvrtParameters::dvtrp8, "p.u.", "\\Delta V_8", "Trip level of stage 8"},
              {LhvrtParameters::dvtrp9, "p.u.", "\\Delta V_9", "Trip level of stage 9"},
              {LhvrtParameters::dvtrp10, "p.u.", "\\Delta V_{10}", "Trip level of stage 10"},
              {LhvrtParameters::dttrp1, "s", "T_1", "Trip time of stage 1"},
              {LhvrtParameters::dttrp2, "s", "T_2", "Trip time of stage 2"},
              {LhvrtParameters::dttrp3, "s", "T_3", "Trip time of stage 3"},
              {LhvrtParameters::dttrp4, "s", "T_4", "Trip time of stage 4"},
              {LhvrtParameters::dttrp5, "s", "T_5", "Trip time of stage 5"},
              {LhvrtParameters::dttrp6, "s", "T_6", "Trip time of stage 6"},
              {LhvrtParameters::dttrp7, "s", "T_7", "Trip time of stage 7"},
              {LhvrtParameters::dttrp8, "s", "T_8", "Trip time of stage 8"},
              {LhvrtParameters::dttrp9, "s", "T_9", "Trip time of stage 9"},
              {LhvrtParameters::dttrp10, "s", "T_{10}", "Trip time of stage 10"},
              {LhvrtParameters::Alarm, "integer", "n_\\mathrm{alarm}", "Alarm code"},
          }},
          .buses          = {{
              {LhvrtBuses::bus, "Terminal bus"},
          }},
          .inputs         = {},
          .outputs        = {{
              {LhvrtSignalOutputs::trip, "Trip command"},
          }},
          .monitors       = {{
              {LhvrtMonitorableVariables::trip, "-", "Trip command"},
              {LhvrtMonitorableVariables::alarm, "-", "Trip command before the alarm code"},
              {LhvrtMonitorableVariables::vt, "p.u.", "Terminal voltage"},
              {LhvrtMonitorableVariables::x1, "-", "Normalized timer 1"},
              {LhvrtMonitorableVariables::x2, "-", "Normalized timer 2"},
              {LhvrtMonitorableVariables::x3, "-", "Normalized timer 3"},
              {LhvrtMonitorableVariables::x4, "-", "Normalized timer 4"},
              {LhvrtMonitorableVariables::x5, "-", "Normalized timer 5"},
              {LhvrtMonitorableVariables::x6, "-", "Normalized timer 6"},
              {LhvrtMonitorableVariables::x7, "-", "Normalized timer 7"},
              {LhvrtMonitorableVariables::x8, "-", "Normalized timer 8"},
              {LhvrtMonitorableVariables::x9, "-", "Normalized timer 9"},
              {LhvrtMonitorableVariables::x10, "-", "Normalized timer 10"},
          }},
          .initial_values = {{
              {LhvrtInitialValues::trip, "-", "Trip command"},
          }},
      };

      static_assert(LHVRT_MANIFEST.complete());
    } // namespace Relay
  } // namespace PhasorDynamics
} // namespace GridKit
