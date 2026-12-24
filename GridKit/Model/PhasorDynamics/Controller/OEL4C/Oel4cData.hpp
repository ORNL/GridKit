/**
 * @file Oel4cData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the OEL4C limiter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Parameter keys for the OEL4C limiter model.
      enum class Oel4cParameters : size_t
      {
        mva,    ///< \f$S^\mathrm{rate}\f$ Machine power base
        Qref,   ///< \f$Q^\mathrm{ref}\f$ Reactive-power limit
        TDelay, ///< \f$T_\mathrm{delay}\f$ Delay of the limiter
        Kp,     ///< \f$K_P\f$ Proportional gain
        Ki,     ///< \f$K_I\f$ Integral gain
        Vmin,   ///< \f$V^{\min}\f$ Minimum limiter output
      };

      /// Buses for the OEL4C limiter model.
      enum class Oel4cBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the OEL4C limiter model.
      enum class Oel4cSignalInputs : size_t
      {
        ir, ///< Required machine terminal current, real component signal ID
        ii, ///< Required machine terminal current, imaginary component signal ID
      };

      /// Signal outputs for the OEL4C limiter model.
      enum class Oel4cSignalOutputs : size_t
      {
        voel, ///< Required over-excitation limiter output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Oel4cMonitorableVariables : size_t
      {
        voel, ///< Limiter output
        qt,   ///< Measured reactive power (component base)
      };

      /// Initial values for the OEL4C limiter model.
      enum class Oel4cInitialValues : size_t
      {
        voel, ///< Over-excitation limiter output
        ir,   ///< Machine terminal current, real component
        ii,   ///< Machine terminal current, imaginary component
      };

      /**
       * @brief Model data for OEL4C: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Oel4c
       */
      template <typename real_type, typename index_type>
      using Oel4cData =
          ComponentData<real_type,
                        index_type,
                        Oel4cParameters,
                        Oel4cBuses,
                        Oel4cSignalInputs,
                        Oel4cSignalOutputs,
                        Oel4cMonitorableVariables,
                        Oel4cInitialValues>;

      /// Type of the manifest of the OEL4C data
      using Oel4cManifest = ComponentManifest<Oel4cParameters,
                                              Oel4cBuses,
                                              Oel4cSignalInputs,
                                              Oel4cSignalOutputs,
                                              Oel4cMonitorableVariables,
                                              Oel4cInitialValues>;

      /// Units, symbols and descriptions of the OEL4C data
      inline constexpr Oel4cManifest OEL4C_MANIFEST{
          .class_name     = "Oel4c",
          .description    = "IEEE OEL4C over-excitation limiter model for the reactive power",
          .parameters     = {{
              {Oel4cParameters::mva, "MVA", "S^\\mathrm{rate}", "Machine power base"},
              {Oel4cParameters::Qref, "p.u.", "Q^\\mathrm{ref}", "Reactive-power limit"},
              {Oel4cParameters::TDelay, "s", "T_\\mathrm{delay}", "Delay of the limiter"},
              {Oel4cParameters::Kp, "p.u.", "K_P", "Proportional gain"},
              {Oel4cParameters::Ki, "p.u./s", "K_I", "Integral gain"},
              {Oel4cParameters::Vmin, "p.u.", "V^{\\min}", "Minimum limiter output"},
          }},
          .buses          = {{
              {Oel4cBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Oel4cSignalInputs::ir, "Machine terminal current, real component, system base"},
              {Oel4cSignalInputs::ii, "Machine terminal current, imaginary component, system base"},
          }},
          .outputs        = {{
              {Oel4cSignalOutputs::voel, "Over-excitation limiter output"},
          }},
          .monitors       = {{
              {Oel4cMonitorableVariables::voel, "p.u.", "Limiter output"},
              {Oel4cMonitorableVariables::qt, "p.u.", "Measured reactive power, component base"},
          }},
          .initial_values = {{
              {Oel4cInitialValues::voel, "p.u.", "Over-excitation limiter output"},
              {Oel4cInitialValues::ir, "p.u.", "Machine terminal current, real component"},
              {Oel4cInitialValues::ii, "p.u.", "Machine terminal current, imaginary component"},
          }},
      };

      static_assert(OEL4C_MANIFEST.complete());
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
