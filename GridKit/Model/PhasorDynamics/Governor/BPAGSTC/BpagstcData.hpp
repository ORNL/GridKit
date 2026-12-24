/**
 * @file BpagstcData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the BPAGSTC governor model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the BPAGSTC governor model.
      enum class BpagstcParameters : size_t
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
        Fvhp,  ///< \f$F_\mathrm{VHP}\f$ Very-high-pressure power fraction
        Trh1,  ///< \f$T_\mathrm{RH1}\f$ First reheater time constant
        Fhp,   ///< \f$F_\mathrm{HP}\f$ High-pressure power fraction
        Trh2,  ///< \f$T_\mathrm{RH2}\f$ Second reheater time constant
        Fip,   ///< \f$F_\mathrm{IP}\f$ Intermediate-pressure power fraction
        Tco,   ///< \f$T_\mathrm{CO}\f$ Crossover time constant
        Flp,   ///< \f$F_\mathrm{LP}\f$ Low-pressure power fraction
      };

      /// Buses for the BPAGSTC governor model.
      enum class BpagstcBuses : size_t
      {
      };

      /// Signal inputs for the BPAGSTC governor model.
      enum class BpagstcSignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        pref,  ///< Optional active-power reference signal ID
        paux,  ///< Optional auxiliary power input signal ID
      };

      /// Signal outputs for the BPAGSTC governor model.
      enum class BpagstcSignalOutputs : size_t
      {
        pmech, ///< Required mechanical power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class BpagstcMonitorableVariables : size_t
      {
        pmech, ///< Mechanical power output (system base)
        valve, ///< Valve power (component base)
      };

      /// Initial values for the BPAGSTC governor model.
      enum class BpagstcInitialValues : size_t
      {
        pmech, ///< Mechanical power output
        speed, ///< Machine speed deviation
        paux,  ///< Auxiliary power input
        pref,  ///< Active-power reference
      };

      /**
       * @brief Model data for BPAGSTC: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Bpagstc
       */
      template <typename real_type, typename index_type>
      using BpagstcData =
          ComponentData<real_type,
                        index_type,
                        BpagstcParameters,
                        BpagstcBuses,
                        BpagstcSignalInputs,
                        BpagstcSignalOutputs,
                        BpagstcMonitorableVariables,
                        BpagstcInitialValues>;

      /// Type of the manifest of the BPAGSTC data
      using BpagstcManifest = ComponentManifest<BpagstcParameters,
                                                BpagstcBuses,
                                                BpagstcSignalInputs,
                                                BpagstcSignalOutputs,
                                                BpagstcMonitorableVariables,
                                                BpagstcInitialValues>;

      /// Units, symbols and descriptions of the BPAGSTC data
      inline constexpr BpagstcManifest BPAGSTC_MANIFEST{
          .class_name     = "Bpagstc",
          .description    = "BPA type S steam governor with a tandem-compound double-reheat turbine",
          .parameters     = {{
              {BpagstcParameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {BpagstcParameters::K1, "p.u.", "K_1", "Governor gain"},
              {BpagstcParameters::T1, "s", "T_1", "Governor lag time constant"},
              {BpagstcParameters::T2, "s", "T_2", "Governor lead time constant"},
              {BpagstcParameters::T3, "s", "T_3", "Servo time constant"},
              {BpagstcParameters::Pup, "p.u./s", "\\dot{P}^\\mathrm{up}", "Maximum valve opening rate"},
              {BpagstcParameters::Pdown, "p.u./s", "\\dot{P}^\\mathrm{down}", "Maximum valve closing rate"},
              {BpagstcParameters::Pmax, "p.u.", "P^{\\max}", "Maximum valve power"},
              {BpagstcParameters::Pmin, "p.u.", "P^{\\min}", "Minimum valve power"},
              {BpagstcParameters::Tch, "s", "T_\\mathrm{CH}", "Steam chest time constant"},
              {BpagstcParameters::Fvhp, "p.u.", "F_\\mathrm{VHP}", "Very-high-pressure power fraction"},
              {BpagstcParameters::Trh1, "s", "T_\\mathrm{RH1}", "First reheater time constant"},
              {BpagstcParameters::Fhp, "p.u.", "F_\\mathrm{HP}", "High-pressure power fraction"},
              {BpagstcParameters::Trh2, "s", "T_\\mathrm{RH2}", "Second reheater time constant"},
              {BpagstcParameters::Fip, "p.u.", "F_\\mathrm{IP}", "Intermediate-pressure power fraction"},
              {BpagstcParameters::Tco, "s", "T_\\mathrm{CO}", "Crossover time constant"},
              {BpagstcParameters::Flp, "p.u.", "F_\\mathrm{LP}", "Low-pressure power fraction"},
          }},
          .buses          = {},
          .inputs         = {{
              {BpagstcSignalInputs::speed, "Machine speed deviation"},
              {BpagstcSignalInputs::pref, "Active-power reference, system base"},
              {BpagstcSignalInputs::paux, "Auxiliary power input, system base"},
          }},
          .outputs        = {{
              {BpagstcSignalOutputs::pmech, "Mechanical power output"},
          }},
          .monitors       = {{
              {BpagstcMonitorableVariables::pmech, "p.u.", "Mechanical power output, system base"},
              {BpagstcMonitorableVariables::valve, "p.u.", "Valve power, component base"},
          }},
          .initial_values = {{
              {BpagstcInitialValues::pmech, "p.u.", "Mechanical power output"},
              {BpagstcInitialValues::speed, "p.u.", "Machine speed deviation"},
              {BpagstcInitialValues::paux, "p.u.", "Auxiliary power input"},
              {BpagstcInitialValues::pref, "p.u.", "Active-power reference"},
          }},
      };

      static_assert(BPAGSTC_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
