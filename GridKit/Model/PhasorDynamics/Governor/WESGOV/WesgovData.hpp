/**
 * @file WesgovData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the WESGOV governor model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the WESGOV governor model.
      enum class WesgovParameters : size_t
      {
        DeltaTC, ///< \f$\Delta T_C\f$ Sampling period of the speed
        DeltaTP, ///< \f$\Delta T_P\f$ Sampling period of the electrical power
        Droop,   ///< \f$R\f$ Droop on electrical power
        Kp,      ///< \f$K_p\f$ Proportional gain
        Ti,      ///< \f$T_i\f$ Integrator time constant
        T1,      ///< \f$T_1\f$ First turbine time constant
        T2,      ///< \f$T_2\f$ Second turbine time constant
        Alim,    ///< \f$A_\mathrm{lim}\f$ Maximum change per sampling period
        Tpe,     ///< \f$T_\mathrm{pe}\f$ Power transducer time constant
        dbH,     ///< \f$D_\mathrm{H}\f$ Speed deadband upper limit
        dbL,     ///< \f$D_\mathrm{L}\f$ Speed deadband lower limit
        Trate,   ///< \f$T^\mathrm{rate}\f$ Turbine-rating power base
      };

      /// Buses for the WESGOV governor model.
      enum class WesgovBuses : size_t
      {
      };

      /// Signal inputs for the WESGOV governor model.
      enum class WesgovSignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        pelec, ///< Required machine electrical power signal ID
        pref,  ///< Optional speed-load reference signal ID
        paux,  ///< Optional auxiliary power input signal ID
      };

      /// Signal outputs for the WESGOV governor model.
      enum class WesgovSignalOutputs : size_t
      {
        pmech, ///< Required mechanical power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class WesgovMonitorableVariables : size_t
      {
        pmech,    ///< Mechanical power output (system base)
        integral, ///< Control integrator (component base)
        pmeas,    ///< Filtered electrical power (component base)
      };

      /// Initial values for the WESGOV governor model.
      enum class WesgovInitialValues : size_t
      {
        pmech, ///< Mechanical power output
        speed, ///< Machine speed deviation
        pelec, ///< Machine electrical power
        paux,  ///< Auxiliary power input
        pref,  ///< Speed-load reference
      };

      /**
       * @brief Model data for WESGOV: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Wesgov
       */
      template <typename real_type, typename index_type>
      using WesgovData =
          ComponentData<real_type,
                        index_type,
                        WesgovParameters,
                        WesgovBuses,
                        WesgovSignalInputs,
                        WesgovSignalOutputs,
                        WesgovMonitorableVariables,
                        WesgovInitialValues>;

      /// Type of the manifest of the WESGOV data
      using WesgovManifest = ComponentManifest<WesgovParameters,
                                               WesgovBuses,
                                               WesgovSignalInputs,
                                               WesgovSignalOutputs,
                                               WesgovMonitorableVariables,
                                               WesgovInitialValues>;

      /// Units, symbols and descriptions of the WESGOV data
      inline constexpr WesgovManifest WESGOV_MANIFEST{
          .class_name     = "Wesgov",
          .description    = "Westinghouse digital gas turbine-governor model with proportional-integral control",
          .parameters     = {{
              {WesgovParameters::DeltaTC, "s", "\\Delta T_C", "Sampling period of the speed"},
              {WesgovParameters::DeltaTP, "s", "\\Delta T_P", "Sampling period of the electrical power"},
              {WesgovParameters::Droop, "p.u.", "R", "Droop on electrical power"},
              {WesgovParameters::Kp, "p.u.", "K_p", "Proportional gain"},
              {WesgovParameters::Ti, "s", "T_i", "Integrator time constant"},
              {WesgovParameters::T1, "s", "T_1", "First turbine time constant"},
              {WesgovParameters::T2, "s", "T_2", "Second turbine time constant"},
              {WesgovParameters::Alim, "p.u.", "A_\\mathrm{lim}", "Maximum change per sampling period"},
              {WesgovParameters::Tpe, "s", "T_\\mathrm{pe}", "Power transducer time constant"},
              {WesgovParameters::dbH, "p.u.", "D_\\mathrm{H}", "Speed deadband upper limit"},
              {WesgovParameters::dbL, "p.u.", "D_\\mathrm{L}", "Speed deadband lower limit"},
              {WesgovParameters::Trate, "MW", "T^\\mathrm{rate}", "Turbine-rating power base"},
          }},
          .buses          = {},
          .inputs         = {{
              {WesgovSignalInputs::speed, "Machine speed deviation"},
              {WesgovSignalInputs::pelec, "Machine electrical power, system base"},
              {WesgovSignalInputs::pref, "Speed-load reference, system base"},
              {WesgovSignalInputs::paux, "Auxiliary power input, system base"},
          }},
          .outputs        = {{
              {WesgovSignalOutputs::pmech, "Mechanical power output"},
          }},
          .monitors       = {{
              {WesgovMonitorableVariables::pmech, "p.u.", "Mechanical power output, system base"},
              {WesgovMonitorableVariables::integral, "p.u.", "Control integrator, component base"},
              {WesgovMonitorableVariables::pmeas, "p.u.", "Filtered electrical power, component base"},
          }},
          .initial_values = {{
              {WesgovInitialValues::pmech, "p.u.", "Mechanical power output"},
              {WesgovInitialValues::speed, "p.u.", "Machine speed deviation"},
              {WesgovInitialValues::pelec, "p.u.", "Machine electrical power"},
              {WesgovInitialValues::paux, "p.u.", "Auxiliary power input"},
              {WesgovInitialValues::pref, "p.u.", "Speed-load reference"},
          }},
      };

      static_assert(WESGOV_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
