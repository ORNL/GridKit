/**
 * @file Wt4tData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the WT4T power-control model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the WT4T power-control model.
      enum class Wt4tParameters : size_t
      {
        MWCap, ///< \f$S^\mathrm{base}\f$ Component power base
        Tpw,   ///< \f$T_\mathrm{pw}\f$ Electrical-power filter time constant
        Kpp,   ///< \f$K_\mathrm{pp}\f$ Proportional gain
        Kip,   ///< \f$K_\mathrm{ip}\f$ Integral gain
        Tf,    ///< \f$T_f\f$ Washout time constant
        Kf,    ///< \f$K_f\f$ Washout gain
        dPmx,  ///< \f$\Delta P^{\max}\f$ Maximum regulator output
        dPmn,  ///< \f$\Delta P^{\min}\f$ Minimum regulator output
      };

      /// Buses for the WT4T power-control model.
      enum class Wt4tBuses : size_t
      {
      };

      /// Signal inputs for the WT4T power-control model.
      enum class Wt4tSignalInputs : size_t
      {
        pelec, ///< Required electrical power signal ID
        pref,  ///< Optional active-power reference signal ID
        paux,  ///< Optional auxiliary power input signal ID
      };

      /// Signal outputs for the WT4T power-control model.
      enum class Wt4tSignalOutputs : size_t
      {
        pord, ///< Required active-power order output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Wt4tMonitorableVariables : size_t
      {
        pord, ///< Active-power order (system base)
        dp,   ///< Regulator output (component base)
      };

      /// Initial values for the WT4T power-control model.
      enum class Wt4tInitialValues : size_t
      {
        pord,  ///< Active-power order output
        pelec, ///< Electrical power
        paux,  ///< Auxiliary power input
        pref,  ///< Active-power reference
      };

      /**
       * @brief Model data for WT4T: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Wt4t
       */
      template <typename real_type, typename index_type>
      using Wt4tData =
          ComponentData<real_type,
                        index_type,
                        Wt4tParameters,
                        Wt4tBuses,
                        Wt4tSignalInputs,
                        Wt4tSignalOutputs,
                        Wt4tMonitorableVariables,
                        Wt4tInitialValues>;

      /// Type of the manifest of the WT4T data
      using Wt4tManifest = ComponentManifest<Wt4tParameters,
                                             Wt4tBuses,
                                             Wt4tSignalInputs,
                                             Wt4tSignalOutputs,
                                             Wt4tMonitorableVariables,
                                             Wt4tInitialValues>;

      /// Units, symbols and descriptions of the WT4T data
      inline constexpr Wt4tManifest WT4T_MANIFEST{
          .class_name     = "Wt4t",
          .description    = "Simplified type 4 wind-turbine power controller",
          .parameters     = {{
              {Wt4tParameters::MWCap, "MW", "S^\\mathrm{base}", "Component power base"},
              {Wt4tParameters::Tpw, "s", "T_\\mathrm{pw}", "Electrical-power filter time constant"},
              {Wt4tParameters::Kpp, "p.u.", "K_\\mathrm{pp}", "Proportional gain"},
              {Wt4tParameters::Kip, "p.u./s", "K_\\mathrm{ip}", "Integral gain"},
              {Wt4tParameters::Tf, "s", "T_f", "Washout time constant"},
              {Wt4tParameters::Kf, "s", "K_f", "Washout gain"},
              {Wt4tParameters::dPmx, "p.u.", "\\Delta P^{\\max}", "Maximum regulator output"},
              {Wt4tParameters::dPmn, "p.u.", "\\Delta P^{\\min}", "Minimum regulator output"},
          }},
          .buses          = {},
          .inputs         = {{
              {Wt4tSignalInputs::pelec, "Electrical power, system base"},
              {Wt4tSignalInputs::pref, "Active-power reference, system base"},
              {Wt4tSignalInputs::paux, "Auxiliary power input, system base"},
          }},
          .outputs        = {{
              {Wt4tSignalOutputs::pord, "Active-power order output"},
          }},
          .monitors       = {{
              {Wt4tMonitorableVariables::pord, "p.u.", "Active-power order, system base"},
              {Wt4tMonitorableVariables::dp, "p.u.", "Regulator output, component base"},
          }},
          .initial_values = {{
              {Wt4tInitialValues::pord, "p.u.", "Active-power order output"},
              {Wt4tInitialValues::pelec, "p.u.", "Electrical power"},
              {Wt4tInitialValues::paux, "p.u.", "Auxiliary power input"},
              {Wt4tInitialValues::pref, "p.u.", "Active-power reference"},
          }},
      };

      static_assert(WT4T_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
