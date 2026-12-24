/**
 * @file Stab3Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the STAB3 stabilizer model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      /// Parameter keys for the STAB3 stabilizer model.
      enum class Stab3Parameters : size_t
      {
        mva,  ///< \f$S^\mathrm{mach}\f$ Machine power base
        Tt,   ///< \f$T_T\f$ Watt transducer time constant
        Tx1,  ///< \f$T_{X1}\f$ Lag time constant
        Tx2,  ///< \f$T_{X2}\f$ Reset block time constant
        Kx,   ///< \f$K_X\f$ Reset block gain
        Vlim, ///< \f$V^\mathrm{lim}\f$ Stabilizer output limit
      };

      /// Buses for the STAB3 stabilizer model.
      enum class Stab3Buses : size_t
      {
      };

      /// Signal inputs for the STAB3 stabilizer model.
      enum class Stab3SignalInputs : size_t
      {
        pelec, ///< Required machine electrical power signal ID
      };

      /// Signal outputs for the STAB3 stabilizer model.
      enum class Stab3SignalOutputs : size_t
      {
        output, ///< Optional limited stabilizer signal signal ID
      };

      /// Variables available through the monitor interface.
      enum class Stab3MonitorableVariables : size_t
      {
        vss, ///< Limited stabilizer signal
      };

      /// Initial values for the STAB3 stabilizer model.
      enum class Stab3InitialValues : size_t
      {
        output, ///< Limited stabilizer signal
        pelec,  ///< Machine electrical power
      };

      /**
       * @brief Model data for STAB3: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Stab3
       */
      template <typename real_type, typename index_type>
      using Stab3Data =
          ComponentData<real_type,
                        index_type,
                        Stab3Parameters,
                        Stab3Buses,
                        Stab3SignalInputs,
                        Stab3SignalOutputs,
                        Stab3MonitorableVariables,
                        Stab3InitialValues>;

      /// Type of the manifest of the STAB3 data
      using Stab3Manifest = ComponentManifest<Stab3Parameters,
                                              Stab3Buses,
                                              Stab3SignalInputs,
                                              Stab3SignalOutputs,
                                              Stab3MonitorableVariables,
                                              Stab3InitialValues>;

      /// Units, symbols and descriptions of the STAB3 data
      inline constexpr Stab3Manifest STAB3_MANIFEST{
          .class_name     = "Stab3",
          .description    = "Power-sensitive stabilizer model with two lags and a reset block",
          .parameters     = {{
              {Stab3Parameters::mva, "MVA", "S^\\mathrm{mach}", "Machine power base"},
              {Stab3Parameters::Tt, "s", "T_T", "Watt transducer time constant"},
              {Stab3Parameters::Tx1, "s", "T_{X1}", "Lag time constant"},
              {Stab3Parameters::Tx2, "s", "T_{X2}", "Reset block time constant"},
              {Stab3Parameters::Kx, "s", "K_X", "Reset block gain"},
              {Stab3Parameters::Vlim, "p.u.", "V^\\mathrm{lim}", "Stabilizer output limit"},
          }},
          .buses          = {},
          .inputs         = {{
              {Stab3SignalInputs::pelec, "Machine electrical power, system base"},
          }},
          .outputs        = {{
              {Stab3SignalOutputs::output, "Limited stabilizer signal"},
          }},
          .monitors       = {{
              {Stab3MonitorableVariables::vss, "p.u.", "Limited stabilizer signal"},
          }},
          .initial_values = {{
              {Stab3InitialValues::output, "p.u.", "Limited stabilizer signal"},
              {Stab3InitialValues::pelec, "p.u.", "Machine electrical power"},
          }},
      };

      static_assert(STAB3_MANIFEST.complete());
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
