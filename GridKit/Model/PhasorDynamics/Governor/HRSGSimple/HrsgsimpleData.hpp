/**
 * @file HrsgsimpleData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the HRSGSimple governor model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the HRSGSimple governor model.
      enum class HrsgsimpleParameters : size_t
      {
        mva,  ///< \f$S^\mathrm{base}\f$ Component power base
        K1,   ///< \f$K_1\f$ Gain of source 1
        K2,   ///< \f$K_2\f$ Gain of source 2
        K3,   ///< \f$K_3\f$ Gain of source 3
        K4,   ///< \f$K_4\f$ Gain of source 4
        K5,   ///< \f$K_5\f$ Gain of source 5
        K6,   ///< \f$K_6\f$ Gain of source 6
        T,    ///< \f$T\f$ Steam generation time constant
        Pmax, ///< \f$P^{\max}\f$ Maximum turbine power
      };

      /// Buses for the HRSGSimple governor model.
      enum class HrsgsimpleBuses : size_t
      {
      };

      /// Signal inputs for the HRSGSimple governor model.
      enum class HrsgsimpleSignalInputs : size_t
      {
        psource1, ///< Optional mechanical power of source generator 1 signal ID
        psource2, ///< Optional mechanical power of source generator 2 signal ID
        psource3, ///< Optional mechanical power of source generator 3 signal ID
        psource4, ///< Optional mechanical power of source generator 4 signal ID
        psource5, ///< Optional mechanical power of source generator 5 signal ID
        psource6, ///< Optional mechanical power of source generator 6 signal ID
      };

      /// Signal outputs for the HRSGSimple governor model.
      enum class HrsgsimpleSignalOutputs : size_t
      {
        pmech, ///< Required mechanical power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class HrsgsimpleMonitorableVariables : size_t
      {
        pmech,      ///< Mechanical power output (system base)
        multiplier, ///< Initialization multiplier
      };

      /// Initial values for the HRSGSimple governor model.
      enum class HrsgsimpleInitialValues : size_t
      {
        pmech,    ///< Mechanical power output
        psource1, ///< Mechanical power of source generator 1
        psource2, ///< Mechanical power of source generator 2
        psource3, ///< Mechanical power of source generator 3
        psource4, ///< Mechanical power of source generator 4
        psource5, ///< Mechanical power of source generator 5
        psource6, ///< Mechanical power of source generator 6
      };

      /**
       * @brief Model data for HRSGSimple: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Hrsgsimple
       */
      template <typename real_type, typename index_type>
      using HrsgsimpleData =
          ComponentData<real_type,
                        index_type,
                        HrsgsimpleParameters,
                        HrsgsimpleBuses,
                        HrsgsimpleSignalInputs,
                        HrsgsimpleSignalOutputs,
                        HrsgsimpleMonitorableVariables,
                        HrsgsimpleInitialValues>;

      /// Type of the manifest of the HRSGSimple data
      using HrsgsimpleManifest = ComponentManifest<HrsgsimpleParameters,
                                                   HrsgsimpleBuses,
                                                   HrsgsimpleSignalInputs,
                                                   HrsgsimpleSignalOutputs,
                                                   HrsgsimpleMonitorableVariables,
                                                   HrsgsimpleInitialValues>;

      /// Units, symbols and descriptions of the HRSGSimple data
      inline constexpr HrsgsimpleManifest HRSGSIMPLE_MANIFEST{
          .class_name     = "Hrsgsimple",
          .description    = "Simplified heat recovery steam generator model driven by up to six gas turbines",
          .parameters     = {{
              {HrsgsimpleParameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {HrsgsimpleParameters::K1, "p.u.", "K_1", "Gain of source 1"},
              {HrsgsimpleParameters::K2, "p.u.", "K_2", "Gain of source 2"},
              {HrsgsimpleParameters::K3, "p.u.", "K_3", "Gain of source 3"},
              {HrsgsimpleParameters::K4, "p.u.", "K_4", "Gain of source 4"},
              {HrsgsimpleParameters::K5, "p.u.", "K_5", "Gain of source 5"},
              {HrsgsimpleParameters::K6, "p.u.", "K_6", "Gain of source 6"},
              {HrsgsimpleParameters::T, "s", "T", "Steam generation time constant"},
              {HrsgsimpleParameters::Pmax, "p.u.", "P^{\\max}", "Maximum turbine power"},
          }},
          .buses          = {},
          .inputs         = {{
              {HrsgsimpleSignalInputs::psource1, "Mechanical power of source generator 1, system base"},
              {HrsgsimpleSignalInputs::psource2, "Mechanical power of source generator 2, system base"},
              {HrsgsimpleSignalInputs::psource3, "Mechanical power of source generator 3, system base"},
              {HrsgsimpleSignalInputs::psource4, "Mechanical power of source generator 4, system base"},
              {HrsgsimpleSignalInputs::psource5, "Mechanical power of source generator 5, system base"},
              {HrsgsimpleSignalInputs::psource6, "Mechanical power of source generator 6, system base"},
          }},
          .outputs        = {{
              {HrsgsimpleSignalOutputs::pmech, "Mechanical power output"},
          }},
          .monitors       = {{
              {HrsgsimpleMonitorableVariables::pmech, "p.u.", "Mechanical power output, system base"},
              {HrsgsimpleMonitorableVariables::multiplier, "p.u.", "Initialization multiplier"},
          }},
          .initial_values = {{
              {HrsgsimpleInitialValues::pmech, "p.u.", "Mechanical power output"},
              {HrsgsimpleInitialValues::psource1, "p.u.", "Mechanical power of source generator 1"},
              {HrsgsimpleInitialValues::psource2, "p.u.", "Mechanical power of source generator 2"},
              {HrsgsimpleInitialValues::psource3, "p.u.", "Mechanical power of source generator 3"},
              {HrsgsimpleInitialValues::psource4, "p.u.", "Mechanical power of source generator 4"},
              {HrsgsimpleInitialValues::psource5, "p.u.", "Mechanical power of source generator 5"},
              {HrsgsimpleInitialValues::psource6, "p.u.", "Mechanical power of source generator 6"},
          }},
      };

      static_assert(HRSGSIMPLE_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
