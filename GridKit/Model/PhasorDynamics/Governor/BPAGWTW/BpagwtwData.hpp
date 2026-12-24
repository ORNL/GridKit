/**
 * @file BpagwtwData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the BPAGWTW governor model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the BPAGWTW governor model.
      enum class BpagwtwParameters : size_t
      {
        mva,  ///< \f$S^\mathrm{base}\f$ Component power base
        K,    ///< \f$K\f$ Governor gain
        T1,   ///< \f$T_1\f$ First governor lag time constant
        T2,   ///< \f$T_2\f$ Governor lead time constant
        T3,   ///< \f$T_3\f$ Second governor lag time constant
        Pmax, ///< \f$P^{\max}\f$ Maximum gate power
        Pmin, ///< \f$P^{\min}\f$ Minimum gate power
        Tw,   ///< \f$T_W\f$ Water starting time
      };

      /// Buses for the BPAGWTW governor model.
      enum class BpagwtwBuses : size_t
      {
      };

      /// Signal inputs for the BPAGWTW governor model.
      enum class BpagwtwSignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        pref,  ///< Optional active-power reference signal ID
        paux,  ///< Optional auxiliary power input signal ID
      };

      /// Signal outputs for the BPAGWTW governor model.
      enum class BpagwtwSignalOutputs : size_t
      {
        pmech, ///< Required mechanical power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class BpagwtwMonitorableVariables : size_t
      {
        pmech,     ///< Mechanical power output (system base)
        gatepower, ///< Limited gate power (component base)
      };

      /// Initial values for the BPAGWTW governor model.
      enum class BpagwtwInitialValues : size_t
      {
        pmech, ///< Mechanical power output
        speed, ///< Machine speed deviation
        paux,  ///< Auxiliary power input
        pref,  ///< Active-power reference
      };

      /**
       * @brief Model data for BPAGWTW: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Bpagwtw
       */
      template <typename real_type, typename index_type>
      using BpagwtwData =
          ComponentData<real_type,
                        index_type,
                        BpagwtwParameters,
                        BpagwtwBuses,
                        BpagwtwSignalInputs,
                        BpagwtwSignalOutputs,
                        BpagwtwMonitorableVariables,
                        BpagwtwInitialValues>;

      /// Type of the manifest of the BPAGWTW data
      using BpagwtwManifest = ComponentManifest<BpagwtwParameters,
                                                BpagwtwBuses,
                                                BpagwtwSignalInputs,
                                                BpagwtwSignalOutputs,
                                                BpagwtwMonitorableVariables,
                                                BpagwtwInitialValues>;

      /// Units, symbols and descriptions of the BPAGWTW data
      inline constexpr BpagwtwManifest BPAGWTW_MANIFEST{
          .class_name     = "Bpagwtw",
          .description    = "BPA type W hydro governor with a type W linear penstock turbine",
          .parameters     = {{
              {BpagwtwParameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {BpagwtwParameters::K, "p.u.", "K", "Governor gain"},
              {BpagwtwParameters::T1, "s", "T_1", "First governor lag time constant"},
              {BpagwtwParameters::T2, "s", "T_2", "Governor lead time constant"},
              {BpagwtwParameters::T3, "s", "T_3", "Second governor lag time constant"},
              {BpagwtwParameters::Pmax, "p.u.", "P^{\\max}", "Maximum gate power"},
              {BpagwtwParameters::Pmin, "p.u.", "P^{\\min}", "Minimum gate power"},
              {BpagwtwParameters::Tw, "s", "T_W", "Water starting time"},
          }},
          .buses          = {},
          .inputs         = {{
              {BpagwtwSignalInputs::speed, "Machine speed deviation"},
              {BpagwtwSignalInputs::pref, "Active-power reference, system base"},
              {BpagwtwSignalInputs::paux, "Auxiliary power input, system base"},
          }},
          .outputs        = {{
              {BpagwtwSignalOutputs::pmech, "Mechanical power output"},
          }},
          .monitors       = {{
              {BpagwtwMonitorableVariables::pmech, "p.u.", "Mechanical power output, system base"},
              {BpagwtwMonitorableVariables::gatepower, "p.u.", "Limited gate power, component base"},
          }},
          .initial_values = {{
              {BpagwtwInitialValues::pmech, "p.u.", "Mechanical power output"},
              {BpagwtwInitialValues::speed, "p.u.", "Machine speed deviation"},
              {BpagwtwInitialValues::paux, "p.u.", "Auxiliary power input"},
              {BpagwtwInitialValues::pref, "p.u.", "Active-power reference"},
          }},
      };

      static_assert(BPAGWTW_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
