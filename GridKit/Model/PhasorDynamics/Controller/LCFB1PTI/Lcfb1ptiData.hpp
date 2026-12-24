/**
 * @file Lcfb1ptiData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the LCFB1PTI turbine load model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Parameter keys for the LCFB1PTI turbine load model.
      enum class Lcfb1ptiParameters : size_t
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
      };

      /// Buses for the LCFB1PTI turbine load model.
      enum class Lcfb1ptiBuses : size_t
      {
      };

      /// Signal inputs for the LCFB1PTI turbine load model.
      enum class Lcfb1ptiSignalInputs : size_t
      {
        pelec,  ///< Required generator electrical power signal ID
        freq,   ///< Optional bus frequency, absolute per unit signal ID
        pmwset, ///< Optional generator power setpoint signal ID
      };

      /// Signal outputs for the LCFB1PTI turbine load model.
      enum class Lcfb1ptiSignalOutputs : size_t
      {
        pref, ///< Required governor reference output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Lcfb1ptiMonitorableVariables : size_t
      {
        pref,  ///< Governor reference output (system base)
        error, ///< Limited control error (component base)
        bias,  ///< Load-control integrator
      };

      /// Initial values for the LCFB1PTI turbine load model.
      enum class Lcfb1ptiInitialValues : size_t
      {
        pref,   ///< Governor reference output
        pelec,  ///< Generator electrical power
        freq,   ///< Bus frequency, absolute per unit
        pmwset, ///< Generator power setpoint
      };

      /**
       * @brief Model data for LCFB1PTI: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Lcfb1pti
       */
      template <typename real_type, typename index_type>
      using Lcfb1ptiData =
          ComponentData<real_type,
                        index_type,
                        Lcfb1ptiParameters,
                        Lcfb1ptiBuses,
                        Lcfb1ptiSignalInputs,
                        Lcfb1ptiSignalOutputs,
                        Lcfb1ptiMonitorableVariables,
                        Lcfb1ptiInitialValues>;

      /// Type of the manifest of the LCFB1PTI data
      using Lcfb1ptiManifest = ComponentManifest<Lcfb1ptiParameters,
                                                 Lcfb1ptiBuses,
                                                 Lcfb1ptiSignalInputs,
                                                 Lcfb1ptiSignalOutputs,
                                                 Lcfb1ptiMonitorableVariables,
                                                 Lcfb1ptiInitialValues>;

      /// Units, symbols and descriptions of the LCFB1PTI data
      inline constexpr Lcfb1ptiManifest LCFB1PTI_MANIFEST{
          .class_name     = "Lcfb1pti",
          .description    = "PSS/E turbine load controller model with a frequency bias",
          .parameters     = {{
              {Lcfb1ptiParameters::mva, "MVA", "S^\\mathrm{rate}", "Turbine power base"},
              {Lcfb1ptiParameters::Type, "integer", "s_T", "Governor reference type"},
              {Lcfb1ptiParameters::FrequencyBiasFlag, "boolean", "s_f", "Frequency bias flag"},
              {Lcfb1ptiParameters::PowerControlFlag, "boolean", "s_P", "Power controller flag"},
              {Lcfb1ptiParameters::db, "p.u.", "D_b", "Deadband half-width"},
              {Lcfb1ptiParameters::emax, "p.u.", "e^{\\max}", "Maximum control error"},
              {Lcfb1ptiParameters::Fb, "p.u.", "F_b", "Frequency bias gain"},
              {Lcfb1ptiParameters::Kp, "p.u.", "K_P", "Proportional gain"},
              {Lcfb1ptiParameters::Ki, "p.u./s", "K_I", "Integral gain"},
              {Lcfb1ptiParameters::Tpelec, "s", "T_\\mathrm{pelec}", "Power transducer time constant"},
              {Lcfb1ptiParameters::Irmax, "p.u.", "L_R^{\\max}", "Maximum reference bias"},
          }},
          .buses          = {},
          .inputs         = {{
              {Lcfb1ptiSignalInputs::pelec, "Generator electrical power, system base"},
              {Lcfb1ptiSignalInputs::freq, "Bus frequency, absolute per unit"},
              {Lcfb1ptiSignalInputs::pmwset, "Generator power setpoint, system base"},
          }},
          .outputs        = {{
              {Lcfb1ptiSignalOutputs::pref, "Governor reference output"},
          }},
          .monitors       = {{
              {Lcfb1ptiMonitorableVariables::pref, "p.u.", "Governor reference output, system base"},
              {Lcfb1ptiMonitorableVariables::error, "p.u.", "Limited control error, component base"},
              {Lcfb1ptiMonitorableVariables::bias, "p.u.", "Load-control integrator"},
          }},
          .initial_values = {{
              {Lcfb1ptiInitialValues::pref, "p.u.", "Governor reference output"},
              {Lcfb1ptiInitialValues::pelec, "p.u.", "Generator electrical power"},
              {Lcfb1ptiInitialValues::freq, "p.u.", "Bus frequency, absolute per unit"},
              {Lcfb1ptiInitialValues::pmwset, "p.u.", "Generator power setpoint"},
          }},
      };

      static_assert(LCFB1PTI_MANIFEST.complete());
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
