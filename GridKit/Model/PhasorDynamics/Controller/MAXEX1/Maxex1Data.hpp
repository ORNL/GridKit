/**
 * @file Maxex1Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the MAXEX1 limiter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Parameter keys for the MAXEX1 limiter model.
      enum class Maxex1Parameters : size_t
      {
        EfdRated, ///< \f$E^\mathrm{rate}\f$ Rated field voltage
        Efd1,     ///< \f$E_1\f$ Field voltage point 1
        Time1,    ///< \f$T_1\f$ Allowed time at point 1
        Efd2,     ///< \f$E_2\f$ Field voltage point 2
        Time2,    ///< \f$T_2\f$ Allowed time at point 2
        Efd3,     ///< \f$E_3\f$ Field voltage point 3
        Time3,    ///< \f$T_3\f$ Allowed time at point 3 and above
        EfdDes,   ///< \f$E^\mathrm{des}\f$ Desired field voltage
        Kmx,      ///< \f$K_\mathrm{mx}\f$ Limiter gain
        Vlow,     ///< \f$V^\mathrm{low}\f$ Minimum limiter output
      };

      /// Buses for the MAXEX1 limiter model.
      enum class Maxex1Buses : size_t
      {
      };

      /// Signal inputs for the MAXEX1 limiter model.
      enum class Maxex1SignalInputs : size_t
      {
        efd, ///< Required machine field voltage signal ID
      };

      /// Signal outputs for the MAXEX1 limiter model.
      enum class Maxex1SignalOutputs : size_t
      {
        voel, ///< Required over-excitation limiter output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Maxex1MonitorableVariables : size_t
      {
        voel,  ///< Limiter output
        timer, ///< Timer
      };

      /// Initial values for the MAXEX1 limiter model.
      enum class Maxex1InitialValues : size_t
      {
        voel, ///< Over-excitation limiter output
        efd,  ///< Machine field voltage
      };

      /**
       * @brief Model data for MAXEX1: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Maxex1
       */
      template <typename real_type, typename index_type>
      using Maxex1Data =
          ComponentData<real_type,
                        index_type,
                        Maxex1Parameters,
                        Maxex1Buses,
                        Maxex1SignalInputs,
                        Maxex1SignalOutputs,
                        Maxex1MonitorableVariables,
                        Maxex1InitialValues>;

      /// Type of the manifest of the MAXEX1 data
      using Maxex1Manifest = ComponentManifest<Maxex1Parameters,
                                               Maxex1Buses,
                                               Maxex1SignalInputs,
                                               Maxex1SignalOutputs,
                                               Maxex1MonitorableVariables,
                                               Maxex1InitialValues>;

      /// Units, symbols and descriptions of the MAXEX1 data
      inline constexpr Maxex1Manifest MAXEX1_MANIFEST{
          .class_name     = "Maxex1",
          .description    = "Over-excitation limiter model with an inverse-time characteristic and a proportional output",
          .parameters     = {{
              {Maxex1Parameters::EfdRated, "p.u.", "E^\\mathrm{rate}", "Rated field voltage"},
              {Maxex1Parameters::Efd1, "p.u.", "E_1", "Field voltage point 1"},
              {Maxex1Parameters::Time1, "s", "T_1", "Allowed time at point 1"},
              {Maxex1Parameters::Efd2, "p.u.", "E_2", "Field voltage point 2"},
              {Maxex1Parameters::Time2, "s", "T_2", "Allowed time at point 2"},
              {Maxex1Parameters::Efd3, "p.u.", "E_3", "Field voltage point 3"},
              {Maxex1Parameters::Time3, "s", "T_3", "Allowed time at point 3 and above"},
              {Maxex1Parameters::EfdDes, "p.u.", "E^\\mathrm{des}", "Desired field voltage"},
              {Maxex1Parameters::Kmx, "p.u.", "K_\\mathrm{mx}", "Limiter gain"},
              {Maxex1Parameters::Vlow, "p.u.", "V^\\mathrm{low}", "Minimum limiter output"},
          }},
          .buses          = {},
          .inputs         = {{
              {Maxex1SignalInputs::efd, "Machine field voltage"},
          }},
          .outputs        = {{
              {Maxex1SignalOutputs::voel, "Over-excitation limiter output"},
          }},
          .monitors       = {{
              {Maxex1MonitorableVariables::voel, "p.u.", "Limiter output"},
              {Maxex1MonitorableVariables::timer, "p.u.", "Timer"},
          }},
          .initial_values = {{
              {Maxex1InitialValues::voel, "p.u.", "Over-excitation limiter output"},
              {Maxex1InitialValues::efd, "p.u.", "Machine field voltage"},
          }},
      };

      static_assert(MAXEX1_MANIFEST.complete());
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
