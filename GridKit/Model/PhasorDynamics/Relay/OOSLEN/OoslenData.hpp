/**
 * @file OoslenData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the OOSLEN relay model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Relay
    {
      /// Parameter keys for the OOSLEN relay model.
      enum class OoslenParameters : size_t
      {
        NoTrip, ///< \f$n_\mathrm{mon}\f$ No-trip flag
        Type,   ///< \f$n_\mathrm{typ}\f$ Sequence type
        Tcb,    ///< \f$T_\mathrm{B}\f$ Breaker time
        Ang1,   ///< \f$\theta_1\f$ Angle of zone 1
        Rf1,    ///< \f$Z_{\mathrm{f}1}\f$ Forward reach of zone 1
        Rr1,    ///< \f$Z_{\mathrm{r}1}\f$ Reverse reach of zone 1
        Wt1,    ///< \f$Z_{\mathrm{w}1}\f$ Total width of zone 1
        T1,     ///< \f$T_1\f$ Pickup time of zone 1
        Ang2,   ///< \f$\theta_2\f$ Angle of zone 2
        Rf2,    ///< \f$Z_{\mathrm{f}2}\f$ Forward reach of zone 2
        Rr2,    ///< \f$Z_{\mathrm{r}2}\f$ Reverse reach of zone 2
        Wt2,    ///< \f$Z_{\mathrm{w}2}\f$ Total width of zone 2
        T2,     ///< \f$T_2\f$ Pickup time of zone 2
        Ang3,   ///< \f$\theta_3\f$ Angle of zone 3
        Rf3,    ///< \f$Z_{\mathrm{f}3}\f$ Forward reach of zone 3
        Rr3,    ///< \f$Z_{\mathrm{r}3}\f$ Reverse reach of zone 3
        Wt3,    ///< \f$Z_{\mathrm{w}3}\f$ Total width of zone 3
        T3,     ///< \f$T_3\f$ Pickup time of zone 3
      };

      /// Buses for the OOSLEN relay model.
      enum class OoslenBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the OOSLEN relay model.
      enum class OoslenSignalInputs : size_t
      {
        ir, ///< Required measured current, real component signal ID
        ii, ///< Required measured current, imaginary component signal ID
      };

      /// Signal outputs for the OOSLEN relay model.
      enum class OoslenSignalOutputs : size_t
      {
        trip, ///< Required trip command signal ID
      };

      /// Variables available through the monitor interface.
      enum class OoslenMonitorableVariables : size_t
      {
        trip,  ///< Trip command
        alarm, ///< Trip command before the no-trip flag
        x1,    ///< Normalized timer 1
        x2,    ///< Normalized timer 2
        x3,    ///< Normalized timer 3
      };

      /// Initial values for the OOSLEN relay model.
      enum class OoslenInitialValues : size_t
      {
        trip, ///< Trip command
        ir,   ///< Measured current, real component
        ii,   ///< Measured current, imaginary component
      };

      /**
       * @brief Model data for OOSLEN: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Ooslen
       */
      template <typename real_type, typename index_type>
      using OoslenData =
          ComponentData<real_type,
                        index_type,
                        OoslenParameters,
                        OoslenBuses,
                        OoslenSignalInputs,
                        OoslenSignalOutputs,
                        OoslenMonitorableVariables,
                        OoslenInitialValues>;

      /// Type of the manifest of the OOSLEN data
      using OoslenManifest = ComponentManifest<OoslenParameters,
                                               OoslenBuses,
                                               OoslenSignalInputs,
                                               OoslenSignalOutputs,
                                               OoslenMonitorableVariables,
                                               OoslenInitialValues>;

      /// Units, symbols and descriptions of the OOSLEN data
      inline constexpr OoslenManifest OOSLEN_MANIFEST{
          .class_name     = "Ooslen",
          .description    = "OOSLEN is an out-of-step relay that trips a line",
          .parameters     = {{
              {OoslenParameters::NoTrip, "integer", "n_\\mathrm{mon}", "No-trip flag"},
              {OoslenParameters::Type, "integer", "n_\\mathrm{typ}", "Sequence type"},
              {OoslenParameters::Tcb, "s", "T_\\mathrm{B}", "Breaker time"},
              {OoslenParameters::Ang1, "deg", "\\theta_1", "Angle of zone 1"},
              {OoslenParameters::Rf1, "p.u.", "Z_{\\mathrm{f}1}", "Forward reach of zone 1"},
              {OoslenParameters::Rr1, "p.u.", "Z_{\\mathrm{r}1}", "Reverse reach of zone 1"},
              {OoslenParameters::Wt1, "p.u.", "Z_{\\mathrm{w}1}", "Total width of zone 1"},
              {OoslenParameters::T1, "s", "T_1", "Pickup time of zone 1"},
              {OoslenParameters::Ang2, "deg", "\\theta_2", "Angle of zone 2"},
              {OoslenParameters::Rf2, "p.u.", "Z_{\\mathrm{f}2}", "Forward reach of zone 2"},
              {OoslenParameters::Rr2, "p.u.", "Z_{\\mathrm{r}2}", "Reverse reach of zone 2"},
              {OoslenParameters::Wt2, "p.u.", "Z_{\\mathrm{w}2}", "Total width of zone 2"},
              {OoslenParameters::T2, "s", "T_2", "Pickup time of zone 2"},
              {OoslenParameters::Ang3, "deg", "\\theta_3", "Angle of zone 3"},
              {OoslenParameters::Rf3, "p.u.", "Z_{\\mathrm{f}3}", "Forward reach of zone 3"},
              {OoslenParameters::Rr3, "p.u.", "Z_{\\mathrm{r}3}", "Reverse reach of zone 3"},
              {OoslenParameters::Wt3, "p.u.", "Z_{\\mathrm{w}3}", "Total width of zone 3"},
              {OoslenParameters::T3, "s", "T_3", "Pickup time of zone 3"},
          }},
          .buses          = {{
              {OoslenBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {OoslenSignalInputs::ir, "Measured current, real component"},
              {OoslenSignalInputs::ii, "Measured current, imaginary component"},
          }},
          .outputs        = {{
              {OoslenSignalOutputs::trip, "Trip command"},
          }},
          .monitors       = {{
              {OoslenMonitorableVariables::trip, "-", "Trip command"},
              {OoslenMonitorableVariables::alarm, "-", "Trip command before the no-trip flag"},
              {OoslenMonitorableVariables::x1, "-", "Normalized timer 1"},
              {OoslenMonitorableVariables::x2, "-", "Normalized timer 2"},
              {OoslenMonitorableVariables::x3, "-", "Normalized timer 3"},
          }},
          .initial_values = {{
              {OoslenInitialValues::trip, "-", "Trip command"},
              {OoslenInitialValues::ir, "p.u.", "Measured current, real component"},
              {OoslenInitialValues::ii, "p.u.", "Measured current, imaginary component"},
          }},
      };

      static_assert(OOSLEN_MANIFEST.complete());
    } // namespace Relay
  } // namespace PhasorDynamics
} // namespace GridKit
