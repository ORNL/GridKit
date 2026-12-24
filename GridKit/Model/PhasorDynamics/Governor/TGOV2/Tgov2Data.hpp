/**
 * @file Tgov2Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the TGOV2 governor model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the TGOV2 governor model.
      enum class Tgov2Parameters : size_t
      {
        mva,  ///< \f$S^\mathrm{base}\f$ Component power base
        R,    ///< \f$R\f$ Permanent droop
        T1,   ///< \f$T_1\f$ Governor mechanism time constant
        Vmax, ///< \f$V^{\max}\f$ Maximum throttle position
        Vmin, ///< \f$V^{\min}\f$ Minimum throttle position
        K,    ///< \f$K\f$ High-pressure power fraction
        T3,   ///< \f$T_3\f$ Reheater time constant
        Dt,   ///< \f$D_\mathrm{t}\f$ Turbine damping coefficient
        Tt,   ///< \f$T_\mathrm{t}\f$ Intercept valve time constant
      };

      /// Buses for the TGOV2 governor model.
      enum class Tgov2Buses : size_t
      {
      };

      /// Signal inputs for the TGOV2 governor model.
      enum class Tgov2SignalInputs : size_t
      {
        speed,  ///< Optional machine speed deviation signal ID
        ivalve, ///< Optional intercept valve position signal ID
        pref,   ///< Optional speed-load reference signal ID
        paux,   ///< Optional auxiliary power input signal ID
      };

      /// Signal outputs for the TGOV2 governor model.
      enum class Tgov2SignalOutputs : size_t
      {
        pmech, ///< Required mechanical power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Tgov2MonitorableVariables : size_t
      {
        pmech,  ///< Mechanical power output (system base)
        valve,  ///< Throttle position (component base)
        reheat, ///< Reheat pressure (component base)
      };

      /// Initial values for the TGOV2 governor model.
      enum class Tgov2InitialValues : size_t
      {
        pmech,  ///< Mechanical power output
        speed,  ///< Machine speed deviation
        ivalve, ///< Intercept valve position
        paux,   ///< Auxiliary power input
        pref,   ///< Speed-load reference
      };

      /**
       * @brief Model data for TGOV2: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Tgov2
       */
      template <typename real_type, typename index_type>
      using Tgov2Data =
          ComponentData<real_type,
                        index_type,
                        Tgov2Parameters,
                        Tgov2Buses,
                        Tgov2SignalInputs,
                        Tgov2SignalOutputs,
                        Tgov2MonitorableVariables,
                        Tgov2InitialValues>;

      /// Type of the manifest of the TGOV2 data
      using Tgov2Manifest = ComponentManifest<Tgov2Parameters,
                                              Tgov2Buses,
                                              Tgov2SignalInputs,
                                              Tgov2SignalOutputs,
                                              Tgov2MonitorableVariables,
                                              Tgov2InitialValues>;

      /// Units, symbols and descriptions of the TGOV2 data
      inline constexpr Tgov2Manifest TGOV2_MANIFEST{
          .class_name     = "Tgov2",
          .description    = "Steam turbine-governor model with an intercept valve for fast valving",
          .parameters     = {{
              {Tgov2Parameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {Tgov2Parameters::R, "p.u.", "R", "Permanent droop"},
              {Tgov2Parameters::T1, "s", "T_1", "Governor mechanism time constant"},
              {Tgov2Parameters::Vmax, "p.u.", "V^{\\max}", "Maximum throttle position"},
              {Tgov2Parameters::Vmin, "p.u.", "V^{\\min}", "Minimum throttle position"},
              {Tgov2Parameters::K, "p.u.", "K", "High-pressure power fraction"},
              {Tgov2Parameters::T3, "s", "T_3", "Reheater time constant"},
              {Tgov2Parameters::Dt, "p.u.", "D_\\mathrm{t}", "Turbine damping coefficient"},
              {Tgov2Parameters::Tt, "s", "T_\\mathrm{t}", "Intercept valve time constant"},
          }},
          .buses          = {},
          .inputs         = {{
              {Tgov2SignalInputs::speed, "Machine speed deviation"},
              {Tgov2SignalInputs::ivalve, "Intercept valve position"},
              {Tgov2SignalInputs::pref, "Speed-load reference, system base"},
              {Tgov2SignalInputs::paux, "Auxiliary power input, system base"},
          }},
          .outputs        = {{
              {Tgov2SignalOutputs::pmech, "Mechanical power output"},
          }},
          .monitors       = {{
              {Tgov2MonitorableVariables::pmech, "p.u.", "Mechanical power output, system base"},
              {Tgov2MonitorableVariables::valve, "p.u.", "Throttle position, component base"},
              {Tgov2MonitorableVariables::reheat, "p.u.", "Reheat pressure, component base"},
          }},
          .initial_values = {{
              {Tgov2InitialValues::pmech, "p.u.", "Mechanical power output"},
              {Tgov2InitialValues::speed, "p.u.", "Machine speed deviation"},
              {Tgov2InitialValues::ivalve, "p.u.", "Intercept valve position"},
              {Tgov2InitialValues::paux, "p.u.", "Auxiliary power input"},
              {Tgov2InitialValues::pref, "p.u.", "Speed-load reference"},
          }},
      };

      static_assert(TGOV2_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
