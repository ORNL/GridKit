/**
 * @file Isogov1Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the ISOGOV1 governor model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the ISOGOV1 governor model.
      enum class Isogov1Parameters : size_t
      {
        R,     ///< \f$R\f$ Permanent droop
        Ki,    ///< \f$K_i\f$ Integrator gain
        T1,    ///< \f$T_1\f$ Steam bowl time constant
        Vmax,  ///< \f$V^{\max}\f$ Maximum valve position
        Vmin,  ///< \f$V^{\min}\f$ Minimum valve position
        T2,    ///< \f$T_2\f$ Reheater lead time constant
        T3,    ///< \f$T_3\f$ Reheater lag time constant
        Dt,    ///< \f$D_\mathrm{t}\f$ Turbine damping coefficient
        Trate, ///< \f$T^\mathrm{rate}\f$ Turbine-rating power base
      };

      /// Buses for the ISOGOV1 governor model.
      enum class Isogov1Buses : size_t
      {
      };

      /// Signal inputs for the ISOGOV1 governor model.
      enum class Isogov1SignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        pref,  ///< Optional speed-load reference signal ID
        paux,  ///< Optional auxiliary power input signal ID
      };

      /// Signal outputs for the ISOGOV1 governor model.
      enum class Isogov1SignalOutputs : size_t
      {
        pmech, ///< Required mechanical power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Isogov1MonitorableVariables : size_t
      {
        pmech,    ///< Mechanical power output (system base)
        valve,    ///< Valve position (component base)
        integral, ///< Speed-control integrator (component base)
      };

      /// Initial values for the ISOGOV1 governor model.
      enum class Isogov1InitialValues : size_t
      {
        pmech, ///< Mechanical power output
        speed, ///< Machine speed deviation
        paux,  ///< Auxiliary power input
        pref,  ///< Speed-load reference
      };

      /**
       * @brief Model data for ISOGOV1: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Isogov1
       */
      template <typename real_type, typename index_type>
      using Isogov1Data =
          ComponentData<real_type,
                        index_type,
                        Isogov1Parameters,
                        Isogov1Buses,
                        Isogov1SignalInputs,
                        Isogov1SignalOutputs,
                        Isogov1MonitorableVariables,
                        Isogov1InitialValues>;

      /// Type of the manifest of the ISOGOV1 data
      using Isogov1Manifest = ComponentManifest<Isogov1Parameters,
                                                Isogov1Buses,
                                                Isogov1SignalInputs,
                                                Isogov1SignalOutputs,
                                                Isogov1MonitorableVariables,
                                                Isogov1InitialValues>;

      /// Units, symbols and descriptions of the ISOGOV1 data
      inline constexpr Isogov1Manifest ISOGOV1_MANIFEST{
          .class_name     = "Isogov1",
          .description    = "Isochronous steam turbine-governor model with proportional and integral speed control",
          .parameters     = {{
              {Isogov1Parameters::R, "p.u.", "R", "Permanent droop"},
              {Isogov1Parameters::Ki, "p.u./s", "K_i", "Integrator gain"},
              {Isogov1Parameters::T1, "s", "T_1", "Steam bowl time constant"},
              {Isogov1Parameters::Vmax, "p.u.", "V^{\\max}", "Maximum valve position"},
              {Isogov1Parameters::Vmin, "p.u.", "V^{\\min}", "Minimum valve position"},
              {Isogov1Parameters::T2, "s", "T_2", "Reheater lead time constant"},
              {Isogov1Parameters::T3, "s", "T_3", "Reheater lag time constant"},
              {Isogov1Parameters::Dt, "p.u.", "D_\\mathrm{t}", "Turbine damping coefficient"},
              {Isogov1Parameters::Trate, "MW", "T^\\mathrm{rate}", "Turbine-rating power base"},
          }},
          .buses          = {},
          .inputs         = {{
              {Isogov1SignalInputs::speed, "Machine speed deviation"},
              {Isogov1SignalInputs::pref, "Speed-load reference, system base"},
              {Isogov1SignalInputs::paux, "Auxiliary power input, system base"},
          }},
          .outputs        = {{
              {Isogov1SignalOutputs::pmech, "Mechanical power output"},
          }},
          .monitors       = {{
              {Isogov1MonitorableVariables::pmech, "p.u.", "Mechanical power output, system base"},
              {Isogov1MonitorableVariables::valve, "p.u.", "Valve position, component base"},
              {Isogov1MonitorableVariables::integral, "p.u.", "Speed-control integrator, component base"},
          }},
          .initial_values = {{
              {Isogov1InitialValues::pmech, "p.u.", "Mechanical power output"},
              {Isogov1InitialValues::speed, "p.u.", "Machine speed deviation"},
              {Isogov1InitialValues::paux, "p.u.", "Auxiliary power input"},
              {Isogov1InitialValues::pref, "p.u.", "Speed-load reference"},
          }},
      };

      static_assert(ISOGOV1_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
