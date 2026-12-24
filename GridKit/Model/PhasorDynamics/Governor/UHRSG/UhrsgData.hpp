/**
 * @file UhrsgData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the UHRSG governor model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the UHRSG governor model.
      enum class UhrsgParameters : size_t
      {
        Pgt1,    ///< \f$P_\mathrm{gt}^{(1)}\f$ Gas turbine power at point 1 of the heat curve
        Qgt1,    ///< \f$Q_\mathrm{gt}^{(1)}\f$ Heat at point 1 of the heat curve
        Pgt2,    ///< \f$P_\mathrm{gt}^{(2)}\f$ Gas turbine power at point 2 of the heat curve
        Qgt2,    ///< \f$Q_\mathrm{gt}^{(2)}\f$ Heat at point 2 of the heat curve
        Pgt3,    ///< \f$P_\mathrm{gt}^{(3)}\f$ Gas turbine power at point 3 of the heat curve
        Qgt3,    ///< \f$Q_\mathrm{gt}^{(3)}\f$ Heat at point 3 of the heat curve
        Pgt4,    ///< \f$P_\mathrm{gt}^{(4)}\f$ Gas turbine power at point 4 of the heat curve
        Qgt4,    ///< \f$Q_\mathrm{gt}^{(4)}\f$ Heat at point 4 of the heat curve
        Pgt5,    ///< \f$P_\mathrm{gt}^{(5)}\f$ Gas turbine power at point 5 of the heat curve
        Qgt5,    ///< \f$Q_\mathrm{gt}^{(5)}\f$ Heat at point 5 of the heat curve
        Pgt6,    ///< \f$P_\mathrm{gt}^{(6)}\f$ Gas turbine power at point 6 of the heat curve
        Qgt6,    ///< \f$Q_\mathrm{gt}^{(6)}\f$ Heat at point 6 of the heat curve
        Pgt7,    ///< \f$P_\mathrm{gt}^{(7)}\f$ Gas turbine power at point 7 of the heat curve
        Qgt7,    ///< \f$Q_\mathrm{gt}^{(7)}\f$ Heat at point 7 of the heat curve
        Tdrum,   ///< \f$T_\mathrm{drum}\f$ Drum time constant
        Km,      ///< \f$K_m\f$ Pressure loss coefficient of the boiler tubes
        Tv,      ///< \f$T_v\f$ Steam valve time constant
        Kp,      ///< \f$K_p\f$ Pressure controller proportional gain
        Ki,      ///< \f$K_i\f$ Pressure controller integral gain
        Tn,      ///< \f$T_n\f$ Steam turbine lead time constant
        Td,      ///< \f$T_d\f$ Steam turbine lag time constant
        Qs,      ///< \f$Q_s\f$ Supplemental firing
        Bv,      ///< \f$B_v\f$ Bypass valve position
        Pref,    ///< \f$P^{\min}\f$ Minimum steam pressure reference
        Trate,   ///< \f$T^\mathrm{rate}\f$ Steam turbine-rating power base
        MVABase, ///< \f$S_\Sigma\f$ Sum of the source generator bases
      };

      /// Buses for the UHRSG governor model.
      enum class UhrsgBuses : size_t
      {
      };

      /// Signal inputs for the UHRSG governor model.
      enum class UhrsgSignalInputs : size_t
      {
        psource1, ///< Optional mechanical power of source generator 1 signal ID
        psource2, ///< Optional mechanical power of source generator 2 signal ID
        psource3, ///< Optional mechanical power of source generator 3 signal ID
        psource4, ///< Optional mechanical power of source generator 4 signal ID
        psource5, ///< Optional mechanical power of source generator 5 signal ID
        psource6, ///< Optional mechanical power of source generator 6 signal ID
        paux,     ///< Optional auxiliary pressure signal signal ID
      };

      /// Signal outputs for the UHRSG governor model.
      enum class UhrsgSignalOutputs : size_t
      {
        pmech, ///< Required mechanical power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class UhrsgMonitorableVariables : size_t
      {
        pmech,     ///< Mechanical power output (system base)
        pressure,  ///< Throttle pressure
        drum,      ///< Drum pressure
        valve,     ///< Steam valve position
        imbalance, ///< Heat imbalance (component base)
      };

      /// Initial values for the UHRSG governor model.
      enum class UhrsgInitialValues : size_t
      {
        pmech,    ///< Mechanical power output
        psource1, ///< Mechanical power of source generator 1
        psource2, ///< Mechanical power of source generator 2
        psource3, ///< Mechanical power of source generator 3
        psource4, ///< Mechanical power of source generator 4
        psource5, ///< Mechanical power of source generator 5
        psource6, ///< Mechanical power of source generator 6
        paux,     ///< Auxiliary pressure signal
      };

      /**
       * @brief Model data for UHRSG: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Uhrsg
       */
      template <typename real_type, typename index_type>
      using UhrsgData =
          ComponentData<real_type,
                        index_type,
                        UhrsgParameters,
                        UhrsgBuses,
                        UhrsgSignalInputs,
                        UhrsgSignalOutputs,
                        UhrsgMonitorableVariables,
                        UhrsgInitialValues>;

      /// Type of the manifest of the UHRSG data
      using UhrsgManifest = ComponentManifest<UhrsgParameters,
                                              UhrsgBuses,
                                              UhrsgSignalInputs,
                                              UhrsgSignalOutputs,
                                              UhrsgMonitorableVariables,
                                              UhrsgInitialValues>;

      /// Units, symbols and descriptions of the UHRSG data
      inline constexpr UhrsgManifest UHRSG_MANIFEST{
          .class_name     = "Uhrsg",
          .description    = "CIGRE 238 heat recovery steam generator and steam turbine model",
          .parameters     = {{
              {UhrsgParameters::Pgt1, "p.u.", "P_\\mathrm{gt}^{(1)}", "Gas turbine power at point 1 of the heat curve"},
              {UhrsgParameters::Qgt1, "p.u.", "Q_\\mathrm{gt}^{(1)}", "Heat at point 1 of the heat curve"},
              {UhrsgParameters::Pgt2, "p.u.", "P_\\mathrm{gt}^{(2)}", "Gas turbine power at point 2 of the heat curve"},
              {UhrsgParameters::Qgt2, "p.u.", "Q_\\mathrm{gt}^{(2)}", "Heat at point 2 of the heat curve"},
              {UhrsgParameters::Pgt3, "p.u.", "P_\\mathrm{gt}^{(3)}", "Gas turbine power at point 3 of the heat curve"},
              {UhrsgParameters::Qgt3, "p.u.", "Q_\\mathrm{gt}^{(3)}", "Heat at point 3 of the heat curve"},
              {UhrsgParameters::Pgt4, "p.u.", "P_\\mathrm{gt}^{(4)}", "Gas turbine power at point 4 of the heat curve"},
              {UhrsgParameters::Qgt4, "p.u.", "Q_\\mathrm{gt}^{(4)}", "Heat at point 4 of the heat curve"},
              {UhrsgParameters::Pgt5, "p.u.", "P_\\mathrm{gt}^{(5)}", "Gas turbine power at point 5 of the heat curve"},
              {UhrsgParameters::Qgt5, "p.u.", "Q_\\mathrm{gt}^{(5)}", "Heat at point 5 of the heat curve"},
              {UhrsgParameters::Pgt6, "p.u.", "P_\\mathrm{gt}^{(6)}", "Gas turbine power at point 6 of the heat curve"},
              {UhrsgParameters::Qgt6, "p.u.", "Q_\\mathrm{gt}^{(6)}", "Heat at point 6 of the heat curve"},
              {UhrsgParameters::Pgt7, "p.u.", "P_\\mathrm{gt}^{(7)}", "Gas turbine power at point 7 of the heat curve"},
              {UhrsgParameters::Qgt7, "p.u.", "Q_\\mathrm{gt}^{(7)}", "Heat at point 7 of the heat curve"},
              {UhrsgParameters::Tdrum, "s", "T_\\mathrm{drum}", "Drum time constant"},
              {UhrsgParameters::Km, "p.u.", "K_m", "Pressure loss coefficient of the boiler tubes"},
              {UhrsgParameters::Tv, "s", "T_v", "Steam valve time constant"},
              {UhrsgParameters::Kp, "p.u.", "K_p", "Pressure controller proportional gain"},
              {UhrsgParameters::Ki, "p.u./s", "K_i", "Pressure controller integral gain"},
              {UhrsgParameters::Tn, "s", "T_n", "Steam turbine lead time constant"},
              {UhrsgParameters::Td, "s", "T_d", "Steam turbine lag time constant"},
              {UhrsgParameters::Qs, "p.u.", "Q_s", "Supplemental firing"},
              {UhrsgParameters::Bv, "p.u.", "B_v", "Bypass valve position"},
              {UhrsgParameters::Pref, "p.u.", "P^{\\min}", "Minimum steam pressure reference"},
              {UhrsgParameters::Trate, "MW", "T^\\mathrm{rate}", "Steam turbine-rating power base"},
              {UhrsgParameters::MVABase, "MVA", "S_\\Sigma", "Sum of the source generator bases"},
          }},
          .buses          = {},
          .inputs         = {{
              {UhrsgSignalInputs::psource1, "Mechanical power of source generator 1, system base"},
              {UhrsgSignalInputs::psource2, "Mechanical power of source generator 2, system base"},
              {UhrsgSignalInputs::psource3, "Mechanical power of source generator 3, system base"},
              {UhrsgSignalInputs::psource4, "Mechanical power of source generator 4, system base"},
              {UhrsgSignalInputs::psource5, "Mechanical power of source generator 5, system base"},
              {UhrsgSignalInputs::psource6, "Mechanical power of source generator 6, system base"},
              {UhrsgSignalInputs::paux, "Auxiliary pressure signal, system base"},
          }},
          .outputs        = {{
              {UhrsgSignalOutputs::pmech, "Mechanical power output"},
          }},
          .monitors       = {{
              {UhrsgMonitorableVariables::pmech, "p.u.", "Mechanical power output, system base"},
              {UhrsgMonitorableVariables::pressure, "p.u.", "Throttle pressure"},
              {UhrsgMonitorableVariables::drum, "p.u.", "Drum pressure"},
              {UhrsgMonitorableVariables::valve, "p.u.", "Steam valve position"},
              {UhrsgMonitorableVariables::imbalance, "p.u.", "Heat imbalance, component base"},
          }},
          .initial_values = {{
              {UhrsgInitialValues::pmech, "p.u.", "Mechanical power output"},
              {UhrsgInitialValues::psource1, "p.u.", "Mechanical power of source generator 1"},
              {UhrsgInitialValues::psource2, "p.u.", "Mechanical power of source generator 2"},
              {UhrsgInitialValues::psource3, "p.u.", "Mechanical power of source generator 3"},
              {UhrsgInitialValues::psource4, "p.u.", "Mechanical power of source generator 4"},
              {UhrsgInitialValues::psource5, "p.u.", "Mechanical power of source generator 5"},
              {UhrsgInitialValues::psource6, "p.u.", "Mechanical power of source generator 6"},
              {UhrsgInitialValues::paux, "p.u.", "Auxiliary pressure signal"},
          }},
      };

      static_assert(UHRSG_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
