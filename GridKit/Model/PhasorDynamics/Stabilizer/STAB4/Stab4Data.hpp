/**
 * @file Stab4Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the STAB4 stabilizer model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      /// Parameter keys for the STAB4 stabilizer model.
      enum class Stab4Parameters : size_t
      {
        mva, ///< \f$S^\mathrm{mach}\f$ Machine power base
        Kx,  ///< \f$K_X\f$ Reset block gain
        Tt,  ///< \f$T_T\f$ Watt transducer time constant
        Tx1, ///< \f$T_{X1}\f$ First lead-lag denominator time constant
        Tx2, ///< \f$T_{X2}\f$ Reset block time constant
        Ta,  ///< \f$T_A\f$ First lead-lag numerator time constant
        Tb,  ///< \f$T_B\f$ Second lead-lag numerator time constant
        Tc,  ///< \f$T_C\f$ Second lead-lag denominator time constant
        Td,  ///< \f$T_D\f$ First output lag time constant
        Te,  ///< \f$T_E\f$ Second output lag time constant
        L1,  ///< \f$L_1\f$ Minimum stabilizer output
        L2,  ///< \f$L_2\f$ Maximum stabilizer output
      };

      /// Buses for the STAB4 stabilizer model.
      enum class Stab4Buses : size_t
      {
      };

      /// Signal inputs for the STAB4 stabilizer model.
      enum class Stab4SignalInputs : size_t
      {
        pelec, ///< Required machine electrical power signal ID
      };

      /// Signal outputs for the STAB4 stabilizer model.
      enum class Stab4SignalOutputs : size_t
      {
        output, ///< Optional limited stabilizer signal signal ID
      };

      /// Variables available through the monitor interface.
      enum class Stab4MonitorableVariables : size_t
      {
        vss, ///< Limited stabilizer signal
      };

      /// Initial values for the STAB4 stabilizer model.
      enum class Stab4InitialValues : size_t
      {
        output, ///< Limited stabilizer signal
        pelec,  ///< Machine electrical power
      };

      /**
       * @brief Model data for STAB4: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Stab4
       */
      template <typename real_type, typename index_type>
      using Stab4Data =
          ComponentData<real_type,
                        index_type,
                        Stab4Parameters,
                        Stab4Buses,
                        Stab4SignalInputs,
                        Stab4SignalOutputs,
                        Stab4MonitorableVariables,
                        Stab4InitialValues>;

      /// Type of the manifest of the STAB4 data
      using Stab4Manifest = ComponentManifest<Stab4Parameters,
                                              Stab4Buses,
                                              Stab4SignalInputs,
                                              Stab4SignalOutputs,
                                              Stab4MonitorableVariables,
                                              Stab4InitialValues>;

      /// Units, symbols and descriptions of the STAB4 data
      inline constexpr Stab4Manifest STAB4_MANIFEST{
          .class_name     = "Stab4",
          .description    = "Power-sensitive stabilizer model with a reset block, two lead-lags and two lags",
          .parameters     = {{
              {Stab4Parameters::mva, "MVA", "S^\\mathrm{mach}", "Machine power base"},
              {Stab4Parameters::Kx, "s", "K_X", "Reset block gain"},
              {Stab4Parameters::Tt, "s", "T_T", "Watt transducer time constant"},
              {Stab4Parameters::Tx1, "s", "T_{X1}", "First lead-lag denominator time constant"},
              {Stab4Parameters::Tx2, "s", "T_{X2}", "Reset block time constant"},
              {Stab4Parameters::Ta, "s", "T_A", "First lead-lag numerator time constant"},
              {Stab4Parameters::Tb, "s", "T_B", "Second lead-lag numerator time constant"},
              {Stab4Parameters::Tc, "s", "T_C", "Second lead-lag denominator time constant"},
              {Stab4Parameters::Td, "s", "T_D", "First output lag time constant"},
              {Stab4Parameters::Te, "s", "T_E", "Second output lag time constant"},
              {Stab4Parameters::L1, "p.u.", "L_1", "Minimum stabilizer output"},
              {Stab4Parameters::L2, "p.u.", "L_2", "Maximum stabilizer output"},
          }},
          .buses          = {},
          .inputs         = {{
              {Stab4SignalInputs::pelec, "Machine electrical power, system base"},
          }},
          .outputs        = {{
              {Stab4SignalOutputs::output, "Limited stabilizer signal"},
          }},
          .monitors       = {{
              {Stab4MonitorableVariables::vss, "p.u.", "Limited stabilizer signal"},
          }},
          .initial_values = {{
              {Stab4InitialValues::output, "p.u.", "Limited stabilizer signal"},
              {Stab4InitialValues::pelec, "p.u.", "Machine electrical power"},
          }},
      };

      static_assert(STAB4_MANIFEST.complete());
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
