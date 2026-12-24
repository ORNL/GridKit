/**
 * @file Oel1bData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the OEL1B limiter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Parameter keys for the OEL1B limiter model.
      enum class Oel1bParameters : size_t
      {
        ITFpu,    ///< \f$I_\mathrm{TF}\f$ Pickup level of the timer
        IFDmax,   ///< \f$I_\mathrm{FD}^{\max}\f$ Instantaneous limit
        IFDlim,   ///< \f$I_\mathrm{FD}^{\lim}\f$ Timed limit
        HYST,     ///< \f$I_\mathrm{hyst}\f$ Hysteresis of the pickup
        KCD,      ///< \f$K_\mathrm{CD}\f$ Cool-down gain
        Kramp,    ///< \f$K_\mathrm{ramp}\f$ Ramp rate of the limit
        IFDrated, ///< \f$I_\mathrm{fd}^\mathrm{rate}\f$ Rated field current
      };

      /// Buses for the OEL1B limiter model.
      enum class Oel1bBuses : size_t
      {
      };

      /// Signal inputs for the OEL1B limiter model.
      enum class Oel1bSignalInputs : size_t
      {
        ifd, ///< Required machine field current signal ID
      };

      /// Signal outputs for the OEL1B limiter model.
      enum class Oel1bSignalOutputs : size_t
      {
        voel, ///< Required ceiling of the field voltage signal ID
      };

      /// Variables available through the monitor interface.
      enum class Oel1bMonitorableVariables : size_t
      {
        voel,  ///< Ceiling of the field voltage
        ipu,   ///< Measured field current
        timer, ///< Timer
      };

      /// Initial values for the OEL1B limiter model.
      enum class Oel1bInitialValues : size_t
      {
        voel, ///< Ceiling of the field voltage
        ifd,  ///< Machine field current
      };

      /**
       * @brief Model data for OEL1B: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Oel1b
       */
      template <typename real_type, typename index_type>
      using Oel1bData =
          ComponentData<real_type,
                        index_type,
                        Oel1bParameters,
                        Oel1bBuses,
                        Oel1bSignalInputs,
                        Oel1bSignalOutputs,
                        Oel1bMonitorableVariables,
                        Oel1bInitialValues>;

      /// Type of the manifest of the OEL1B data
      using Oel1bManifest = ComponentManifest<Oel1bParameters,
                                              Oel1bBuses,
                                              Oel1bSignalInputs,
                                              Oel1bSignalOutputs,
                                              Oel1bMonitorableVariables,
                                              Oel1bInitialValues>;

      /// Units, symbols and descriptions of the OEL1B data
      inline constexpr Oel1bManifest OEL1B_MANIFEST{
          .class_name     = "Oel1b",
          .description    = "IEEE OEL1B over-excitation limiter model with inverse-time and instantaneous limits",
          .parameters     = {{
              {Oel1bParameters::ITFpu, "p.u.", "I_\\mathrm{TF}", "Pickup level of the timer"},
              {Oel1bParameters::IFDmax, "p.u.", "I_\\mathrm{FD}^{\\max}", "Instantaneous limit"},
              {Oel1bParameters::IFDlim, "p.u.", "I_\\mathrm{FD}^{\\lim}", "Timed limit"},
              {Oel1bParameters::HYST, "p.u.", "I_\\mathrm{hyst}", "Hysteresis of the pickup"},
              {Oel1bParameters::KCD, "p.u.", "K_\\mathrm{CD}", "Cool-down gain"},
              {Oel1bParameters::Kramp, "p.u./s", "K_\\mathrm{ramp}", "Ramp rate of the limit"},
              {Oel1bParameters::IFDrated, "p.u.", "I_\\mathrm{fd}^\\mathrm{rate}", "Rated field current"},
          }},
          .buses          = {},
          .inputs         = {{
              {Oel1bSignalInputs::ifd, "Machine field current"},
          }},
          .outputs        = {{
              {Oel1bSignalOutputs::voel, "Ceiling of the field voltage"},
          }},
          .monitors       = {{
              {Oel1bMonitorableVariables::voel, "p.u.", "Ceiling of the field voltage"},
              {Oel1bMonitorableVariables::ipu, "p.u.", "Measured field current"},
              {Oel1bMonitorableVariables::timer, "s", "Timer"},
          }},
          .initial_values = {{
              {Oel1bInitialValues::voel, "p.u.", "Ceiling of the field voltage"},
              {Oel1bInitialValues::ifd, "p.u.", "Machine field current"},
          }},
      };

      static_assert(OEL1B_MANIFEST.complete());
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
