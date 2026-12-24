/**
 * @file BpaghData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the BPAGH governor model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the BPAGH governor model.
      enum class BpaghParameters : size_t
      {
        mva,   ///< \f$S^\mathrm{base}\f$ Component power base
        K1,    ///< \f$K_1\f$ Speed gain
        R,     ///< \f$R\f$ Permanent droop
        Tg,    ///< \f$T_G\f$ Gate servo time constant
        Tp,    ///< \f$T_P\f$ Pilot valve time constant
        Pup,   ///< \f$\dot{P}^\mathrm{up}\f$ Maximum gate opening rate
        Pdown, ///< \f$\dot{P}^\mathrm{down}\f$ Maximum gate closing rate
        Pmax,  ///< \f$P^{\max}\f$ Maximum gate power
        Dd,    ///< \f$D_d\f$ Dashpot droop
        Td,    ///< \f$T_d\f$ Dashpot time constant
        Tw,    ///< \f$T_W\f$ Water starting time
      };

      /// Buses for the BPAGH governor model.
      enum class BpaghBuses : size_t
      {
      };

      /// Signal inputs for the BPAGH governor model.
      enum class BpaghSignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        pref,  ///< Optional active-power reference signal ID
        paux,  ///< Optional auxiliary power input signal ID
      };

      /// Signal outputs for the BPAGH governor model.
      enum class BpaghSignalOutputs : size_t
      {
        pmech, ///< Required mechanical power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class BpaghMonitorableVariables : size_t
      {
        pmech,    ///< Mechanical power output (system base)
        gate,     ///< Gate power (component base)
        velocity, ///< Gate velocity
      };

      /// Initial values for the BPAGH governor model.
      enum class BpaghInitialValues : size_t
      {
        pmech, ///< Mechanical power output
        speed, ///< Machine speed deviation
        paux,  ///< Auxiliary power input
        pref,  ///< Active-power reference
      };

      /**
       * @brief Model data for BPAGH: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Bpagh
       */
      template <typename real_type, typename index_type>
      using BpaghData =
          ComponentData<real_type,
                        index_type,
                        BpaghParameters,
                        BpaghBuses,
                        BpaghSignalInputs,
                        BpaghSignalOutputs,
                        BpaghMonitorableVariables,
                        BpaghInitialValues>;

      /// Type of the manifest of the BPAGH data
      using BpaghManifest = ComponentManifest<BpaghParameters,
                                              BpaghBuses,
                                              BpaghSignalInputs,
                                              BpaghSignalOutputs,
                                              BpaghMonitorableVariables,
                                              BpaghInitialValues>;

      /// Units, symbols and descriptions of the BPAGH data
      inline constexpr BpaghManifest BPAGH_MANIFEST{
          .class_name     = "Bpagh",
          .description    = "BPA type H hydro-mechanical governor with a dashpot and a linear penstock turbine",
          .parameters     = {{
              {BpaghParameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {BpaghParameters::K1, "p.u.", "K_1", "Speed gain"},
              {BpaghParameters::R, "p.u.", "R", "Permanent droop"},
              {BpaghParameters::Tg, "s", "T_G", "Gate servo time constant"},
              {BpaghParameters::Tp, "s", "T_P", "Pilot valve time constant"},
              {BpaghParameters::Pup, "p.u./s", "\\dot{P}^\\mathrm{up}", "Maximum gate opening rate"},
              {BpaghParameters::Pdown, "p.u./s", "\\dot{P}^\\mathrm{down}", "Maximum gate closing rate"},
              {BpaghParameters::Pmax, "p.u.", "P^{\\max}", "Maximum gate power"},
              {BpaghParameters::Dd, "p.u.", "D_d", "Dashpot droop"},
              {BpaghParameters::Td, "s", "T_d", "Dashpot time constant"},
              {BpaghParameters::Tw, "s", "T_W", "Water starting time"},
          }},
          .buses          = {},
          .inputs         = {{
              {BpaghSignalInputs::speed, "Machine speed deviation"},
              {BpaghSignalInputs::pref, "Active-power reference, system base"},
              {BpaghSignalInputs::paux, "Auxiliary power input, system base"},
          }},
          .outputs        = {{
              {BpaghSignalOutputs::pmech, "Mechanical power output"},
          }},
          .monitors       = {{
              {BpaghMonitorableVariables::pmech, "p.u.", "Mechanical power output, system base"},
              {BpaghMonitorableVariables::gate, "p.u.", "Gate power, component base"},
              {BpaghMonitorableVariables::velocity, "p.u./s", "Gate velocity"},
          }},
          .initial_values = {{
              {BpaghInitialValues::pmech, "p.u.", "Mechanical power output"},
              {BpaghInitialValues::speed, "p.u.", "Machine speed deviation"},
              {BpaghInitialValues::paux, "p.u.", "Auxiliary power input"},
              {BpaghInitialValues::pref, "p.u.", "Active-power reference"},
          }},
      };

      static_assert(BPAGH_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
