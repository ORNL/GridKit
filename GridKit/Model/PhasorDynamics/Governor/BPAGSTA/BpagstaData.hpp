/**
 * @file BpagstaData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the BPAGSTA governor model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the BPAGSTA governor model.
      enum class BpagstaParameters : size_t
      {
        mva,   ///< \f$S^\mathrm{base}\f$ Component power base
        K1,    ///< \f$K_1\f$ Governor gain
        T1,    ///< \f$T_1\f$ Governor lag time constant
        T2,    ///< \f$T_2\f$ Governor lead time constant
        T3,    ///< \f$T_3\f$ Servo time constant
        Pup,   ///< \f$\dot{P}^\mathrm{up}\f$ Maximum valve opening rate
        Pdown, ///< \f$\dot{P}^\mathrm{down}\f$ Maximum valve closing rate
        Pmax,  ///< \f$P^{\max}\f$ Maximum valve power
        Pmin,  ///< \f$P^{\min}\f$ Minimum valve power
        Tch,   ///< \f$T_\mathrm{CH}\f$ Steam chest time constant
      };

      /// Buses for the BPAGSTA governor model.
      enum class BpagstaBuses : size_t
      {
      };

      /// Signal inputs for the BPAGSTA governor model.
      enum class BpagstaSignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        pref,  ///< Optional active-power reference signal ID
        paux,  ///< Optional auxiliary power input signal ID
      };

      /// Signal outputs for the BPAGSTA governor model.
      enum class BpagstaSignalOutputs : size_t
      {
        pmech, ///< Required mechanical power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class BpagstaMonitorableVariables : size_t
      {
        pmech, ///< Mechanical power output (system base)
        valve, ///< Valve power (component base)
      };

      /// Initial values for the BPAGSTA governor model.
      enum class BpagstaInitialValues : size_t
      {
        pmech, ///< Mechanical power output
        speed, ///< Machine speed deviation
        paux,  ///< Auxiliary power input
        pref,  ///< Active-power reference
      };

      /**
       * @brief Model data for BPAGSTA: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Bpagsta
       */
      template <typename real_type, typename index_type>
      using BpagstaData =
          ComponentData<real_type,
                        index_type,
                        BpagstaParameters,
                        BpagstaBuses,
                        BpagstaSignalInputs,
                        BpagstaSignalOutputs,
                        BpagstaMonitorableVariables,
                        BpagstaInitialValues>;

      /// Type of the manifest of the BPAGSTA data
      using BpagstaManifest = ComponentManifest<BpagstaParameters,
                                                BpagstaBuses,
                                                BpagstaSignalInputs,
                                                BpagstaSignalOutputs,
                                                BpagstaMonitorableVariables,
                                                BpagstaInitialValues>;

      /// Units, symbols and descriptions of the BPAGSTA data
      inline constexpr BpagstaManifest BPAGSTA_MANIFEST{
          .class_name     = "Bpagsta",
          .description    = "BPA type S steam governor with a nonreheat turbine",
          .parameters     = {{
              {BpagstaParameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {BpagstaParameters::K1, "p.u.", "K_1", "Governor gain"},
              {BpagstaParameters::T1, "s", "T_1", "Governor lag time constant"},
              {BpagstaParameters::T2, "s", "T_2", "Governor lead time constant"},
              {BpagstaParameters::T3, "s", "T_3", "Servo time constant"},
              {BpagstaParameters::Pup, "p.u./s", "\\dot{P}^\\mathrm{up}", "Maximum valve opening rate"},
              {BpagstaParameters::Pdown, "p.u./s", "\\dot{P}^\\mathrm{down}", "Maximum valve closing rate"},
              {BpagstaParameters::Pmax, "p.u.", "P^{\\max}", "Maximum valve power"},
              {BpagstaParameters::Pmin, "p.u.", "P^{\\min}", "Minimum valve power"},
              {BpagstaParameters::Tch, "s", "T_\\mathrm{CH}", "Steam chest time constant"},
          }},
          .buses          = {},
          .inputs         = {{
              {BpagstaSignalInputs::speed, "Machine speed deviation"},
              {BpagstaSignalInputs::pref, "Active-power reference, system base"},
              {BpagstaSignalInputs::paux, "Auxiliary power input, system base"},
          }},
          .outputs        = {{
              {BpagstaSignalOutputs::pmech, "Mechanical power output"},
          }},
          .monitors       = {{
              {BpagstaMonitorableVariables::pmech, "p.u.", "Mechanical power output, system base"},
              {BpagstaMonitorableVariables::valve, "p.u.", "Valve power, component base"},
          }},
          .initial_values = {{
              {BpagstaInitialValues::pmech, "p.u.", "Mechanical power output"},
              {BpagstaInitialValues::speed, "p.u.", "Machine speed deviation"},
              {BpagstaInitialValues::paux, "p.u.", "Auxiliary power input"},
              {BpagstaInitialValues::pref, "p.u.", "Active-power reference"},
          }},
      };

      static_assert(BPAGSTA_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
