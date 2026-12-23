/**
 * @file Stab2aData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the STAB2A stabilizer model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      /// Parameter keys for the STAB2A stabilizer model.
      enum class Stab2aParameters : size_t
      {
        mva,  ///< \f$S^\mathrm{mach}\f$ Machine power base
        K2,   ///< \f$K_2\f$ Washout gain
        T2,   ///< \f$T_2\f$ Washout time constant
        K3,   ///< \f$K_3\f$ Lag path gain
        T3,   ///< \f$T_3\f$ Lag path time constant
        K4,   ///< \f$K_4\f$ Direct path gain
        K5,   ///< \f$K_5\f$ Output lag gain
        T5,   ///< \f$T_5\f$ Output lag time constant
        Hlim, ///< \f$H^\mathrm{lim}\f$ Stabilizer output limit
      };

      /// Buses for the STAB2A stabilizer model.
      enum class Stab2aBuses : size_t
      {
      };

      /// Signal inputs for the STAB2A stabilizer model.
      enum class Stab2aSignalInputs : size_t
      {
        pelec, ///< Required machine electrical power signal ID
      };

      /// Signal outputs for the STAB2A stabilizer model.
      enum class Stab2aSignalOutputs : size_t
      {
        output, ///< Optional limited stabilizer signal signal ID
      };

      /// Variables available through the monitor interface.
      enum class Stab2aMonitorableVariables : size_t
      {
        vss, ///< Limited stabilizer signal
      };

      /// Initial values for the STAB2A stabilizer model.
      enum class Stab2aInitialValues : size_t
      {
        output, ///< Limited stabilizer signal
        pelec,  ///< Machine electrical power
      };

      /**
       * @brief Model data for STAB2A: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Stab2a
       */
      template <typename real_type, typename index_type>
      using Stab2aData =
          ComponentData<real_type,
                        index_type,
                        Stab2aParameters,
                        Stab2aBuses,
                        Stab2aSignalInputs,
                        Stab2aSignalOutputs,
                        Stab2aMonitorableVariables,
                        Stab2aInitialValues>;

      /// Type of the manifest of the STAB2A data
      using Stab2aManifest = ComponentManifest<Stab2aParameters,
                                               Stab2aBuses,
                                               Stab2aSignalInputs,
                                               Stab2aSignalOutputs,
                                               Stab2aMonitorableVariables,
                                               Stab2aInitialValues>;

      /// Units, symbols and descriptions of the STAB2A data
      inline constexpr Stab2aManifest STAB2A_MANIFEST{
          .class_name     = "Stab2a",
          .description    = "Power-sensitive stabilizer model with three washouts and a double output lag",
          .parameters     = {{
              {Stab2aParameters::mva, "MVA", "S^\\mathrm{mach}", "Machine power base"},
              {Stab2aParameters::K2, "p.u.", "K_2", "Washout gain"},
              {Stab2aParameters::T2, "s", "T_2", "Washout time constant"},
              {Stab2aParameters::K3, "p.u.", "K_3", "Lag path gain"},
              {Stab2aParameters::T3, "s", "T_3", "Lag path time constant"},
              {Stab2aParameters::K4, "p.u.", "K_4", "Direct path gain"},
              {Stab2aParameters::K5, "p.u.", "K_5", "Output lag gain"},
              {Stab2aParameters::T5, "s", "T_5", "Output lag time constant"},
              {Stab2aParameters::Hlim, "p.u.", "H^\\mathrm{lim}", "Stabilizer output limit"},
          }},
          .buses          = {},
          .inputs         = {{
              {Stab2aSignalInputs::pelec, "Machine electrical power, system base"},
          }},
          .outputs        = {{
              {Stab2aSignalOutputs::output, "Limited stabilizer signal"},
          }},
          .monitors       = {{
              {Stab2aMonitorableVariables::vss, "p.u.", "Limited stabilizer signal"},
          }},
          .initial_values = {{
              {Stab2aInitialValues::output, "p.u.", "Limited stabilizer signal"},
              {Stab2aInitialValues::pelec, "p.u.", "Machine electrical power"},
          }},
      };

      static_assert(STAB2A_MANIFEST.complete());
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
