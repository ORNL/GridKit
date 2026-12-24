/**
 * @file BpaggData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the BPAGG governor model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the BPAGG governor model.
      enum class BpaggParameters : size_t
      {
        mva,  ///< \f$S^\mathrm{base}\f$ Component power base
        K1,   ///< \f$K_1\f$ Governor gain
        T1,   ///< \f$T_1\f$ Governor lag time constant
        T2,   ///< \f$T_2\f$ Governor lead time constant
        Pmax, ///< \f$P^{\max}\f$ Maximum power demand
        T3,   ///< \f$T_3\f$ Servo time constant
        T4,   ///< \f$T_4\f$ Steam chest time constant
        T5,   ///< \f$T_5\f$ Turbine lag time constant
        F,    ///< \f$F\f$ Turbine lead-lag ratio
      };

      /// Buses for the BPAGG governor model.
      enum class BpaggBuses : size_t
      {
      };

      /// Signal inputs for the BPAGG governor model.
      enum class BpaggSignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        pref,  ///< Optional active-power reference signal ID
        paux,  ///< Optional auxiliary power input signal ID
      };

      /// Signal outputs for the BPAGG governor model.
      enum class BpaggSignalOutputs : size_t
      {
        pmech, ///< Required mechanical power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class BpaggMonitorableVariables : size_t
      {
        pmech, ///< Mechanical power output (system base)
        valve, ///< Limited power demand (component base)
      };

      /// Initial values for the BPAGG governor model.
      enum class BpaggInitialValues : size_t
      {
        pmech, ///< Mechanical power output
        speed, ///< Machine speed deviation
        paux,  ///< Auxiliary power input
        pref,  ///< Active-power reference
      };

      /**
       * @brief Model data for BPAGG: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Bpagg
       */
      template <typename real_type, typename index_type>
      using BpaggData =
          ComponentData<real_type,
                        index_type,
                        BpaggParameters,
                        BpaggBuses,
                        BpaggSignalInputs,
                        BpaggSignalOutputs,
                        BpaggMonitorableVariables,
                        BpaggInitialValues>;

      /// Type of the manifest of the BPAGG data
      using BpaggManifest = ComponentManifest<BpaggParameters,
                                              BpaggBuses,
                                              BpaggSignalInputs,
                                              BpaggSignalOutputs,
                                              BpaggMonitorableVariables,
                                              BpaggInitialValues>;

      /// Units, symbols and descriptions of the BPAGG data
      inline constexpr BpaggManifest BPAGG_MANIFEST{
          .class_name     = "Bpagg",
          .description    = "BPA type G general turbine-governor model",
          .parameters     = {{
              {BpaggParameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {BpaggParameters::K1, "p.u.", "K_1", "Governor gain"},
              {BpaggParameters::T1, "s", "T_1", "Governor lag time constant"},
              {BpaggParameters::T2, "s", "T_2", "Governor lead time constant"},
              {BpaggParameters::Pmax, "p.u.", "P^{\\max}", "Maximum power demand"},
              {BpaggParameters::T3, "s", "T_3", "Servo time constant"},
              {BpaggParameters::T4, "s", "T_4", "Steam chest time constant"},
              {BpaggParameters::T5, "s", "T_5", "Turbine lag time constant"},
              {BpaggParameters::F, "p.u.", "F", "Turbine lead-lag ratio"},
          }},
          .buses          = {},
          .inputs         = {{
              {BpaggSignalInputs::speed, "Machine speed deviation"},
              {BpaggSignalInputs::pref, "Active-power reference, system base"},
              {BpaggSignalInputs::paux, "Auxiliary power input, system base"},
          }},
          .outputs        = {{
              {BpaggSignalOutputs::pmech, "Mechanical power output"},
          }},
          .monitors       = {{
              {BpaggMonitorableVariables::pmech, "p.u.", "Mechanical power output, system base"},
              {BpaggMonitorableVariables::valve, "p.u.", "Limited power demand, component base"},
          }},
          .initial_values = {{
              {BpaggInitialValues::pmech, "p.u.", "Mechanical power output"},
              {BpaggInitialValues::speed, "p.u.", "Machine speed deviation"},
              {BpaggInitialValues::paux, "p.u.", "Auxiliary power input"},
              {BpaggInitialValues::pref, "p.u.", "Active-power reference"},
          }},
      };

      static_assert(BPAGG_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
