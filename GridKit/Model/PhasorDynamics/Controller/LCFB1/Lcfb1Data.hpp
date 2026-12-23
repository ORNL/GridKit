/**
 * @file Lcfb1Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the LCFB1 turbine load model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Parameter keys for the LCFB1 turbine load model.
      enum class Lcfb1Parameters : size_t
      {
        mva,               ///< \f$S^\mathrm{rate}\f$ Turbine power base
        Type,              ///< \f$s_T\f$ Governor reference type
        FrequencyBiasFlag, ///< \f$s_f\f$ Frequency bias flag
        PowerControlFlag,  ///< \f$s_P\f$ Power controller flag
        db,                ///< \f$D_b\f$ Deadband half-width
        emax,              ///< \f$e^{\max}\f$ Maximum control error
        Fb,                ///< \f$F_b\f$ Frequency bias gain
        Kp,                ///< \f$K_P\f$ Proportional gain
        Ki,                ///< \f$K_I\f$ Integral gain
        Tpelec,            ///< \f$T_\mathrm{pelec}\f$ Power transducer time constant
        Irmax,             ///< \f$L_R^{\max}\f$ Maximum reference bias
        Kdrp,              ///< \f$K_\mathrm{drp}\f$ Output scaling
      };

      /// Buses for the LCFB1 turbine load model.
      enum class Lcfb1Buses : size_t
      {
      };

      /// Signal inputs for the LCFB1 turbine load model.
      enum class Lcfb1SignalInputs : size_t
      {
        pelec,  ///< Required generator electrical power signal ID
        freq,   ///< Optional bus frequency, absolute per unit signal ID
        pmwset, ///< Optional generator power setpoint signal ID
      };

      /// Signal outputs for the LCFB1 turbine load model.
      enum class Lcfb1SignalOutputs : size_t
      {
        pref, ///< Required governor reference output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Lcfb1MonitorableVariables : size_t
      {
        pref,  ///< Governor reference output (system base)
        error, ///< Limited control error (component base)
        bias,  ///< Load-control integrator
      };

      /// Initial values for the LCFB1 turbine load model.
      enum class Lcfb1InitialValues : size_t
      {
        pref,   ///< Governor reference output
        pelec,  ///< Generator electrical power
        freq,   ///< Bus frequency, absolute per unit
        pmwset, ///< Generator power setpoint
      };

      /**
       * @brief Model data for LCFB1: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Lcfb1
       */
      template <typename real_type, typename index_type>
      using Lcfb1Data =
          ComponentData<real_type,
                        index_type,
                        Lcfb1Parameters,
                        Lcfb1Buses,
                        Lcfb1SignalInputs,
                        Lcfb1SignalOutputs,
                        Lcfb1MonitorableVariables,
                        Lcfb1InitialValues>;

      /// Type of the manifest of the LCFB1 data
      using Lcfb1Manifest = ComponentManifest<Lcfb1Parameters,
                                              Lcfb1Buses,
                                              Lcfb1SignalInputs,
                                              Lcfb1SignalOutputs,
                                              Lcfb1MonitorableVariables,
                                              Lcfb1InitialValues>;

      /// Units, symbols and descriptions of the LCFB1 data
      inline constexpr Lcfb1Manifest LCFB1_MANIFEST{
          .class_name     = "Lcfb1",
          .description    = "Turbine load controller model with a frequency bias",
          .parameters     = {{
              {Lcfb1Parameters::mva, "MVA", "S^\\mathrm{rate}", "Turbine power base"},
              {Lcfb1Parameters::Type, "integer", "s_T", "Governor reference type"},
              {Lcfb1Parameters::FrequencyBiasFlag, "boolean", "s_f", "Frequency bias flag"},
              {Lcfb1Parameters::PowerControlFlag, "boolean", "s_P", "Power controller flag"},
              {Lcfb1Parameters::db, "p.u.", "D_b", "Deadband half-width"},
              {Lcfb1Parameters::emax, "p.u.", "e^{\\max}", "Maximum control error"},
              {Lcfb1Parameters::Fb, "p.u.", "F_b", "Frequency bias gain"},
              {Lcfb1Parameters::Kp, "p.u.", "K_P", "Proportional gain"},
              {Lcfb1Parameters::Ki, "p.u./s", "K_I", "Integral gain"},
              {Lcfb1Parameters::Tpelec, "s", "T_\\mathrm{pelec}", "Power transducer time constant"},
              {Lcfb1Parameters::Irmax, "p.u.", "L_R^{\\max}", "Maximum reference bias"},
              {Lcfb1Parameters::Kdrp, "p.u.", "K_\\mathrm{drp}", "Output scaling"},
          }},
          .buses          = {},
          .inputs         = {{
              {Lcfb1SignalInputs::pelec, "Generator electrical power, system base"},
              {Lcfb1SignalInputs::freq, "Bus frequency, absolute per unit"},
              {Lcfb1SignalInputs::pmwset, "Generator power setpoint, system base"},
          }},
          .outputs        = {{
              {Lcfb1SignalOutputs::pref, "Governor reference output"},
          }},
          .monitors       = {{
              {Lcfb1MonitorableVariables::pref, "p.u.", "Governor reference output, system base"},
              {Lcfb1MonitorableVariables::error, "p.u.", "Limited control error, component base"},
              {Lcfb1MonitorableVariables::bias, "p.u.", "Load-control integrator"},
          }},
          .initial_values = {{
              {Lcfb1InitialValues::pref, "p.u.", "Governor reference output"},
              {Lcfb1InitialValues::pelec, "p.u.", "Generator electrical power"},
              {Lcfb1InitialValues::freq, "p.u.", "Bus frequency, absolute per unit"},
              {Lcfb1InitialValues::pmwset, "p.u.", "Generator power setpoint"},
          }},
      };

      static_assert(LCFB1_MANIFEST.complete());
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
