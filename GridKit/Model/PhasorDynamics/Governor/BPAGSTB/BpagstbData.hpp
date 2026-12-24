/**
 * @file BpagstbData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the BPAGSTB governor model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the BPAGSTB governor model.
      enum class BpagstbParameters : size_t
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
        Fhp,   ///< \f$F_\mathrm{HP}\f$ High-pressure power fraction
        Trh,   ///< \f$T_\mathrm{RH}\f$ Reheater time constant
        Fip,   ///< \f$F_\mathrm{IP}\f$ Intermediate-pressure power fraction
        Tco,   ///< \f$T_\mathrm{CO}\f$ Crossover time constant
        Flp,   ///< \f$F_\mathrm{LP}\f$ Low-pressure power fraction
      };

      /// Buses for the BPAGSTB governor model.
      enum class BpagstbBuses : size_t
      {
      };

      /// Signal inputs for the BPAGSTB governor model.
      enum class BpagstbSignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        pref,  ///< Optional active-power reference signal ID
        paux,  ///< Optional auxiliary power input signal ID
      };

      /// Signal outputs for the BPAGSTB governor model.
      enum class BpagstbSignalOutputs : size_t
      {
        pmech, ///< Required mechanical power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class BpagstbMonitorableVariables : size_t
      {
        pmech, ///< Mechanical power output (system base)
        valve, ///< Valve power (component base)
      };

      /// Initial values for the BPAGSTB governor model.
      enum class BpagstbInitialValues : size_t
      {
        pmech, ///< Mechanical power output
        speed, ///< Machine speed deviation
        paux,  ///< Auxiliary power input
        pref,  ///< Active-power reference
      };

      /**
       * @brief Model data for BPAGSTB: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Bpagstb
       */
      template <typename real_type, typename index_type>
      using BpagstbData =
          ComponentData<real_type,
                        index_type,
                        BpagstbParameters,
                        BpagstbBuses,
                        BpagstbSignalInputs,
                        BpagstbSignalOutputs,
                        BpagstbMonitorableVariables,
                        BpagstbInitialValues>;

      /// Type of the manifest of the BPAGSTB data
      using BpagstbManifest = ComponentManifest<BpagstbParameters,
                                                BpagstbBuses,
                                                BpagstbSignalInputs,
                                                BpagstbSignalOutputs,
                                                BpagstbMonitorableVariables,
                                                BpagstbInitialValues>;

      /// Units, symbols and descriptions of the BPAGSTB data
      inline constexpr BpagstbManifest BPAGSTB_MANIFEST{
          .class_name     = "Bpagstb",
          .description    = "BPA type S steam governor with a tandem-compound single-reheat turbine",
          .parameters     = {{
              {BpagstbParameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {BpagstbParameters::K1, "p.u.", "K_1", "Governor gain"},
              {BpagstbParameters::T1, "s", "T_1", "Governor lag time constant"},
              {BpagstbParameters::T2, "s", "T_2", "Governor lead time constant"},
              {BpagstbParameters::T3, "s", "T_3", "Servo time constant"},
              {BpagstbParameters::Pup, "p.u./s", "\\dot{P}^\\mathrm{up}", "Maximum valve opening rate"},
              {BpagstbParameters::Pdown, "p.u./s", "\\dot{P}^\\mathrm{down}", "Maximum valve closing rate"},
              {BpagstbParameters::Pmax, "p.u.", "P^{\\max}", "Maximum valve power"},
              {BpagstbParameters::Pmin, "p.u.", "P^{\\min}", "Minimum valve power"},
              {BpagstbParameters::Tch, "s", "T_\\mathrm{CH}", "Steam chest time constant"},
              {BpagstbParameters::Fhp, "p.u.", "F_\\mathrm{HP}", "High-pressure power fraction"},
              {BpagstbParameters::Trh, "s", "T_\\mathrm{RH}", "Reheater time constant"},
              {BpagstbParameters::Fip, "p.u.", "F_\\mathrm{IP}", "Intermediate-pressure power fraction"},
              {BpagstbParameters::Tco, "s", "T_\\mathrm{CO}", "Crossover time constant"},
              {BpagstbParameters::Flp, "p.u.", "F_\\mathrm{LP}", "Low-pressure power fraction"},
          }},
          .buses          = {},
          .inputs         = {{
              {BpagstbSignalInputs::speed, "Machine speed deviation"},
              {BpagstbSignalInputs::pref, "Active-power reference, system base"},
              {BpagstbSignalInputs::paux, "Auxiliary power input, system base"},
          }},
          .outputs        = {{
              {BpagstbSignalOutputs::pmech, "Mechanical power output"},
          }},
          .monitors       = {{
              {BpagstbMonitorableVariables::pmech, "p.u.", "Mechanical power output, system base"},
              {BpagstbMonitorableVariables::valve, "p.u.", "Valve power, component base"},
          }},
          .initial_values = {{
              {BpagstbInitialValues::pmech, "p.u.", "Mechanical power output"},
              {BpagstbInitialValues::speed, "p.u.", "Machine speed deviation"},
              {BpagstbInitialValues::paux, "p.u.", "Auxiliary power input"},
              {BpagstbInitialValues::pref, "p.u.", "Active-power reference"},
          }},
      };

      static_assert(BPAGSTB_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
