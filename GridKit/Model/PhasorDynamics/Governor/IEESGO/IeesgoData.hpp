/**
 * @file IeesgoData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the IEESGO governor model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the IEESGO governor model.
      enum class IeesgoParameters : size_t
      {
        Trate, ///< \f$T^\mathrm{rate}\f$ Turbine-rating power base
        T1,    ///< \f$T_1\f$ Controller lag time constant
        T2,    ///< \f$T_2\f$ Controller lead time constant
        T3,    ///< \f$T_3\f$ Governor lag time constant
        T4,    ///< \f$T_4\f$ Steam inlet delay time constant
        T5,    ///< \f$T_5\f$ Reheater delay time constant
        T6,    ///< \f$T_6\f$ Pressure stage delay time constant
        K1,    ///< \f$K_1\f$ Inverse of the speed regulation
        K2,    ///< \f$K_2\f$ Reheated power fraction
        K3,    ///< \f$K_3\f$ Second reheated power fraction
        Pmax,  ///< \f$P^{\max}\f$ Maximum turbine power
        Pmin,  ///< \f$P^{\min}\f$ Minimum turbine power
      };

      /// Buses for the IEESGO governor model.
      enum class IeesgoBuses : size_t
      {
      };

      /// Signal inputs for the IEESGO governor model.
      enum class IeesgoSignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        pref,  ///< Optional active-power reference signal ID
        paux,  ///< Optional auxiliary power input signal ID
      };

      /// Signal outputs for the IEESGO governor model.
      enum class IeesgoSignalOutputs : size_t
      {
        pmech, ///< Required mechanical power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class IeesgoMonitorableVariables : size_t
      {
        pmech, ///< Mechanical power output (system base)
        valve, ///< Limited power demand (component base)
      };

      /// Initial values for the IEESGO governor model.
      enum class IeesgoInitialValues : size_t
      {
        pmech, ///< Mechanical power output
        speed, ///< Machine speed deviation
        paux,  ///< Auxiliary power input
        pref,  ///< Active-power reference
      };

      /**
       * @brief Model data for IEESGO: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Ieesgo
       */
      template <typename real_type, typename index_type>
      using IeesgoData =
          ComponentData<real_type,
                        index_type,
                        IeesgoParameters,
                        IeesgoBuses,
                        IeesgoSignalInputs,
                        IeesgoSignalOutputs,
                        IeesgoMonitorableVariables,
                        IeesgoInitialValues>;

      /// Type of the manifest of the IEESGO data
      using IeesgoManifest = ComponentManifest<IeesgoParameters,
                                               IeesgoBuses,
                                               IeesgoSignalInputs,
                                               IeesgoSignalOutputs,
                                               IeesgoMonitorableVariables,
                                               IeesgoInitialValues>;

      /// Units, symbols and descriptions of the IEESGO data
      inline constexpr IeesgoManifest IEESGO_MANIFEST{
          .class_name     = "Ieesgo",
          .description    = "Steam turbine-governor model with a filtered speed droop and three turbine stages",
          .parameters     = {{
              {IeesgoParameters::Trate, "MW", "T^\\mathrm{rate}", "Turbine-rating power base"},
              {IeesgoParameters::T1, "s", "T_1", "Controller lag time constant"},
              {IeesgoParameters::T2, "s", "T_2", "Controller lead time constant"},
              {IeesgoParameters::T3, "s", "T_3", "Governor lag time constant"},
              {IeesgoParameters::T4, "s", "T_4", "Steam inlet delay time constant"},
              {IeesgoParameters::T5, "s", "T_5", "Reheater delay time constant"},
              {IeesgoParameters::T6, "s", "T_6", "Pressure stage delay time constant"},
              {IeesgoParameters::K1, "p.u.", "K_1", "Inverse of the speed regulation"},
              {IeesgoParameters::K2, "p.u.", "K_2", "Reheated power fraction"},
              {IeesgoParameters::K3, "p.u.", "K_3", "Second reheated power fraction"},
              {IeesgoParameters::Pmax, "p.u.", "P^{\\max}", "Maximum turbine power"},
              {IeesgoParameters::Pmin, "p.u.", "P^{\\min}", "Minimum turbine power"},
          }},
          .buses          = {},
          .inputs         = {{
              {IeesgoSignalInputs::speed, "Machine speed deviation"},
              {IeesgoSignalInputs::pref, "Active-power reference, system base"},
              {IeesgoSignalInputs::paux, "Auxiliary power input, system base"},
          }},
          .outputs        = {{
              {IeesgoSignalOutputs::pmech, "Mechanical power output"},
          }},
          .monitors       = {{
              {IeesgoMonitorableVariables::pmech, "p.u.", "Mechanical power output, system base"},
              {IeesgoMonitorableVariables::valve, "p.u.", "Limited power demand, component base"},
          }},
          .initial_values = {{
              {IeesgoInitialValues::pmech, "p.u.", "Mechanical power output"},
              {IeesgoInitialValues::speed, "p.u.", "Machine speed deviation"},
              {IeesgoInitialValues::paux, "p.u.", "Auxiliary power input"},
              {IeesgoInitialValues::pref, "p.u.", "Active-power reference"},
          }},
      };

      static_assert(IEESGO_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
