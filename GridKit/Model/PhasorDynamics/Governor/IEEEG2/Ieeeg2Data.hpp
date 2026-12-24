/**
 * @file Ieeeg2Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the IEEEG2 governor model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the IEEEG2 governor model.
      enum class Ieeeg2Parameters : size_t
      {
        Trate, ///< \f$T^\mathrm{rate}\f$ Turbine-rating power base
        K,     ///< \f$K\f$ Governor gain
        T1,    ///< \f$T_1\f$ First governor lag time constant
        T2,    ///< \f$T_2\f$ Governor lead time constant
        T3,    ///< \f$T_3\f$ Second governor lag time constant
        Pmax,  ///< \f$P^{\max}\f$ Maximum gate power
        Pmin,  ///< \f$P^{\min}\f$ Minimum gate power
        T4,    ///< \f$T_4\f$ Water starting time
      };

      /// Buses for the IEEEG2 governor model.
      enum class Ieeeg2Buses : size_t
      {
      };

      /// Signal inputs for the IEEEG2 governor model.
      enum class Ieeeg2SignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        pref,  ///< Optional active-power reference signal ID
        paux,  ///< Optional auxiliary power input signal ID
      };

      /// Signal outputs for the IEEEG2 governor model.
      enum class Ieeeg2SignalOutputs : size_t
      {
        pmech, ///< Required mechanical power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Ieeeg2MonitorableVariables : size_t
      {
        pmech,     ///< Mechanical power output (system base)
        gatepower, ///< Limited gate power (component base)
      };

      /// Initial values for the IEEEG2 governor model.
      enum class Ieeeg2InitialValues : size_t
      {
        pmech, ///< Mechanical power output
        speed, ///< Machine speed deviation
        paux,  ///< Auxiliary power input
        pref,  ///< Active-power reference
      };

      /**
       * @brief Model data for IEEEG2: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Ieeeg2
       */
      template <typename real_type, typename index_type>
      using Ieeeg2Data =
          ComponentData<real_type,
                        index_type,
                        Ieeeg2Parameters,
                        Ieeeg2Buses,
                        Ieeeg2SignalInputs,
                        Ieeeg2SignalOutputs,
                        Ieeeg2MonitorableVariables,
                        Ieeeg2InitialValues>;

      /// Type of the manifest of the IEEEG2 data
      using Ieeeg2Manifest = ComponentManifest<Ieeeg2Parameters,
                                               Ieeeg2Buses,
                                               Ieeeg2SignalInputs,
                                               Ieeeg2SignalOutputs,
                                               Ieeeg2MonitorableVariables,
                                               Ieeeg2InitialValues>;

      /// Units, symbols and descriptions of the IEEEG2 data
      inline constexpr Ieeeg2Manifest IEEEG2_MANIFEST{
          .class_name     = "Ieeeg2",
          .description    = "Hydro turbine-governor model with a second-order speed droop and a linear penstock",
          .parameters     = {{
              {Ieeeg2Parameters::Trate, "MW", "T^\\mathrm{rate}", "Turbine-rating power base"},
              {Ieeeg2Parameters::K, "p.u.", "K", "Governor gain"},
              {Ieeeg2Parameters::T1, "s", "T_1", "First governor lag time constant"},
              {Ieeeg2Parameters::T2, "s", "T_2", "Governor lead time constant"},
              {Ieeeg2Parameters::T3, "s", "T_3", "Second governor lag time constant"},
              {Ieeeg2Parameters::Pmax, "p.u.", "P^{\\max}", "Maximum gate power"},
              {Ieeeg2Parameters::Pmin, "p.u.", "P^{\\min}", "Minimum gate power"},
              {Ieeeg2Parameters::T4, "s", "T_4", "Water starting time"},
          }},
          .buses          = {},
          .inputs         = {{
              {Ieeeg2SignalInputs::speed, "Machine speed deviation"},
              {Ieeeg2SignalInputs::pref, "Active-power reference, system base"},
              {Ieeeg2SignalInputs::paux, "Auxiliary power input, system base"},
          }},
          .outputs        = {{
              {Ieeeg2SignalOutputs::pmech, "Mechanical power output"},
          }},
          .monitors       = {{
              {Ieeeg2MonitorableVariables::pmech, "p.u.", "Mechanical power output, system base"},
              {Ieeeg2MonitorableVariables::gatepower, "p.u.", "Limited gate power, component base"},
          }},
          .initial_values = {{
              {Ieeeg2InitialValues::pmech, "p.u.", "Mechanical power output"},
              {Ieeeg2InitialValues::speed, "p.u.", "Machine speed deviation"},
              {Ieeeg2InitialValues::paux, "p.u.", "Auxiliary power input"},
              {Ieeeg2InitialValues::pref, "p.u.", "Active-power reference"},
          }},
      };

      static_assert(IEEEG2_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
