/**
 * @file Pauxss1aData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the PAUXSS1A auxiliary power controller model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Parameter keys for the PAUXSS1A auxiliary power controller model.
      enum class Pauxss1aParameters : size_t
      {
        mva,     ///< \f$S^\mathrm{rate}\f$ Power base
        FlowDir, ///< \f$D_\mathrm{flow}\f$ Direction of the branch flow
        Ics,     ///< \f$I_\mathrm{cs}\f$ Input signal code
        A1,      ///< \f$A_1\f$ First filter coefficient
        A2,      ///< \f$A_2\f$ Second filter coefficient
        T1,      ///< \f$T_1\f$ First lead time constant
        T2,      ///< \f$T_2\f$ First lag time constant
        T3,      ///< \f$T_3\f$ Second lead time constant
        T4,      ///< \f$T_4\f$ Second lag time constant
        T5,      ///< \f$T_5\f$ Washout time constant
        T6,      ///< \f$T_6\f$ Transducer time constant
        Ks,      ///< \f$K_S\f$ Stabilizer gain
        Lsmax,   ///< \f$L_S^{\max}\f$ Maximum output
        Lsmin,   ///< \f$L_S^{\min}\f$ Minimum output
      };

      /// Buses for the PAUXSS1A auxiliary power controller model.
      enum class Pauxss1aBuses : size_t
      {
      };

      /// Signal inputs for the PAUXSS1A auxiliary power controller model.
      enum class Pauxss1aSignalInputs : size_t
      {
        freq,    ///< Optional bus frequency, absolute per unit signal ID
        pelec,   ///< Optional generator electrical power signal ID
        pbranch, ///< Optional branch active power signal ID
      };

      /// Signal outputs for the PAUXSS1A auxiliary power controller model.
      enum class Pauxss1aSignalOutputs : size_t
      {
        paux, ///< Required auxiliary power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Pauxss1aMonitorableVariables : size_t
      {
        paux, ///< Auxiliary power output (system base)
      };

      /// Initial values for the PAUXSS1A auxiliary power controller model.
      enum class Pauxss1aInitialValues : size_t
      {
        paux,    ///< Auxiliary power output
        freq,    ///< Bus frequency, absolute per unit
        pelec,   ///< Generator electrical power
        pbranch, ///< Branch active power
      };

      /**
       * @brief Model data for PAUXSS1A: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Pauxss1a
       */
      template <typename real_type, typename index_type>
      using Pauxss1aData =
          ComponentData<real_type,
                        index_type,
                        Pauxss1aParameters,
                        Pauxss1aBuses,
                        Pauxss1aSignalInputs,
                        Pauxss1aSignalOutputs,
                        Pauxss1aMonitorableVariables,
                        Pauxss1aInitialValues>;

      /// Type of the manifest of the PAUXSS1A data
      using Pauxss1aManifest = ComponentManifest<Pauxss1aParameters,
                                                 Pauxss1aBuses,
                                                 Pauxss1aSignalInputs,
                                                 Pauxss1aSignalOutputs,
                                                 Pauxss1aMonitorableVariables,
                                                 Pauxss1aInitialValues>;

      /// Units, symbols and descriptions of the PAUXSS1A data
      inline constexpr Pauxss1aManifest PAUXSS1A_MANIFEST{
          .class_name     = "Pauxss1a",
          .description    = "Single-input auxiliary power controller model with a washout and a notch filter",
          .parameters     = {{
              {Pauxss1aParameters::mva, "MVA", "S^\\mathrm{rate}", "Power base"},
              {Pauxss1aParameters::FlowDir, "integer", "D_\\mathrm{flow}", "Direction of the branch flow"},
              {Pauxss1aParameters::Ics, "integer", "I_\\mathrm{cs}", "Input signal code"},
              {Pauxss1aParameters::A1, "s", "A_1", "First filter coefficient"},
              {Pauxss1aParameters::A2, "s^2", "A_2", "Second filter coefficient"},
              {Pauxss1aParameters::T1, "s", "T_1", "First lead time constant"},
              {Pauxss1aParameters::T2, "s", "T_2", "First lag time constant"},
              {Pauxss1aParameters::T3, "s", "T_3", "Second lead time constant"},
              {Pauxss1aParameters::T4, "s", "T_4", "Second lag time constant"},
              {Pauxss1aParameters::T5, "s", "T_5", "Washout time constant"},
              {Pauxss1aParameters::T6, "s", "T_6", "Transducer time constant"},
              {Pauxss1aParameters::Ks, "p.u.", "K_S", "Stabilizer gain"},
              {Pauxss1aParameters::Lsmax, "p.u.", "L_S^{\\max}", "Maximum output"},
              {Pauxss1aParameters::Lsmin, "p.u.", "L_S^{\\min}", "Minimum output"},
          }},
          .buses          = {},
          .inputs         = {{
              {Pauxss1aSignalInputs::freq, "Bus frequency, absolute per unit"},
              {Pauxss1aSignalInputs::pelec, "Generator electrical power, system base"},
              {Pauxss1aSignalInputs::pbranch, "Branch active power, system base"},
          }},
          .outputs        = {{
              {Pauxss1aSignalOutputs::paux, "Auxiliary power output"},
          }},
          .monitors       = {{
              {Pauxss1aMonitorableVariables::paux, "p.u.", "Auxiliary power output, system base"},
          }},
          .initial_values = {{
              {Pauxss1aInitialValues::paux, "p.u.", "Auxiliary power output"},
              {Pauxss1aInitialValues::freq, "p.u.", "Bus frequency, absolute per unit"},
              {Pauxss1aInitialValues::pelec, "p.u.", "Generator electrical power"},
              {Pauxss1aInitialValues::pbranch, "p.u.", "Branch active power"},
          }},
      };

      static_assert(PAUXSS1A_MANIFEST.complete());
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
