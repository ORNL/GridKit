/**
 * @file W2301Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the W2301 governor model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the W2301 governor model.
      enum class W2301Parameters : size_t
      {
        Trate,  ///< \f$T^\mathrm{rate}\f$ Turbine-rating power base
        Tp,     ///< \f$T_p\f$ Power transducer time constant
        Alpha,  ///< \f$\alpha\f$ Gain setting
        Beta,   ///< \f$\beta\f$ Reset setting
        Rho,    ///< \f$\rho\f$ Compensation setting
        Gamma,  ///< \f$\gamma\f$ Droop setting
        Gain,   ///< \f$K_\mathrm{turb}\f$ Turbine gain
        TV,     ///< \f$T_V\f$ Valve actuator time constant
        Velamx, ///< \f$V_\mathrm{el}^{\max}\f$ Maximum valve velocity
        Gmax,   ///< \f$G^{\max}\f$ Maximum valve opening
        Gmin,   ///< \f$G^{\min}\f$ Minimum valve opening
        Gnl,    ///< \f$G_\mathrm{nl}\f$ Valve opening at no load
        Tturb,  ///< \f$T_\mathrm{turb}\f$ Turbine time constant
        D,      ///< \f$D\f$ Turbine damping coefficient
        Kt,     ///< \f$K_\mathrm{t}\f$ Turbine lead-lag ratio
      };

      /// Buses for the W2301 governor model.
      enum class W2301Buses : size_t
      {
      };

      /// Signal inputs for the W2301 governor model.
      enum class W2301SignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        pelec, ///< Required machine electrical power signal ID
        pref,  ///< Optional active-power reference signal ID
        paux,  ///< Optional auxiliary power input signal ID
      };

      /// Signal outputs for the W2301 governor model.
      enum class W2301SignalOutputs : size_t
      {
        pmech, ///< Required mechanical power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class W2301MonitorableVariables : size_t
      {
        pmech, ///< Mechanical power output (system base)
        gate,  ///< Valve opening
        pmeas, ///< Filtered electrical power (component base)
      };

      /// Initial values for the W2301 governor model.
      enum class W2301InitialValues : size_t
      {
        pmech, ///< Mechanical power output
        speed, ///< Machine speed deviation
        pelec, ///< Machine electrical power
        paux,  ///< Auxiliary power input
        pref,  ///< Active-power reference
      };

      /**
       * @brief Model data for W2301: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see W2301
       */
      template <typename real_type, typename index_type>
      using W2301Data =
          ComponentData<real_type,
                        index_type,
                        W2301Parameters,
                        W2301Buses,
                        W2301SignalInputs,
                        W2301SignalOutputs,
                        W2301MonitorableVariables,
                        W2301InitialValues>;

      /// Type of the manifest of the W2301 data
      using W2301Manifest = ComponentManifest<W2301Parameters,
                                              W2301Buses,
                                              W2301SignalInputs,
                                              W2301SignalOutputs,
                                              W2301MonitorableVariables,
                                              W2301InitialValues>;

      /// Units, symbols and descriptions of the W2301 data
      inline constexpr W2301Manifest W2301_MANIFEST{
          .class_name     = "W2301",
          .description    = "Woodward 2301 load-sharing speed control with a basic turbine model",
          .parameters     = {{
              {W2301Parameters::Trate, "MW", "T^\\mathrm{rate}", "Turbine-rating power base"},
              {W2301Parameters::Tp, "s", "T_p", "Power transducer time constant"},
              {W2301Parameters::Alpha, "-", "\\alpha", "Gain setting"},
              {W2301Parameters::Beta, "s", "\\beta", "Reset setting"},
              {W2301Parameters::Rho, "s", "\\rho", "Compensation setting"},
              {W2301Parameters::Gamma, "p.u.", "\\gamma", "Droop setting"},
              {W2301Parameters::Gain, "p.u.", "K_\\mathrm{turb}", "Turbine gain"},
              {W2301Parameters::TV, "s", "T_V", "Valve actuator time constant"},
              {W2301Parameters::Velamx, "p.u./s", "V_\\mathrm{el}^{\\max}", "Maximum valve velocity"},
              {W2301Parameters::Gmax, "p.u.", "G^{\\max}", "Maximum valve opening"},
              {W2301Parameters::Gmin, "p.u.", "G^{\\min}", "Minimum valve opening"},
              {W2301Parameters::Gnl, "p.u.", "G_\\mathrm{nl}", "Valve opening at no load"},
              {W2301Parameters::Tturb, "s", "T_\\mathrm{turb}", "Turbine time constant"},
              {W2301Parameters::D, "p.u.", "D", "Turbine damping coefficient"},
              {W2301Parameters::Kt, "-", "K_\\mathrm{t}", "Turbine lead-lag ratio"},
          }},
          .buses          = {},
          .inputs         = {{
              {W2301SignalInputs::speed, "Machine speed deviation"},
              {W2301SignalInputs::pelec, "Machine electrical power, system base"},
              {W2301SignalInputs::pref, "Active-power reference, system base"},
              {W2301SignalInputs::paux, "Auxiliary power input, system base"},
          }},
          .outputs        = {{
              {W2301SignalOutputs::pmech, "Mechanical power output"},
          }},
          .monitors       = {{
              {W2301MonitorableVariables::pmech, "p.u.", "Mechanical power output, system base"},
              {W2301MonitorableVariables::gate, "p.u.", "Valve opening"},
              {W2301MonitorableVariables::pmeas, "p.u.", "Filtered electrical power, component base"},
          }},
          .initial_values = {{
              {W2301InitialValues::pmech, "p.u.", "Mechanical power output"},
              {W2301InitialValues::speed, "p.u.", "Machine speed deviation"},
              {W2301InitialValues::pelec, "p.u.", "Machine electrical power"},
              {W2301InitialValues::paux, "p.u.", "Auxiliary power input"},
              {W2301InitialValues::pref, "p.u.", "Active-power reference"},
          }},
      };

      static_assert(W2301_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
