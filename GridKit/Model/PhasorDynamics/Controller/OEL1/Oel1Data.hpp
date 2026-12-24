/**
 * @file Oel1Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the OEL1 limiter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Parameter keys for the OEL1 limiter model.
      enum class Oel1Parameters : size_t
      {
        Vfdflag, ///< \f$I_\mathrm{fl}\f$ Signal of the time-dependent limit
        Ifdset,  ///< \f$I_\mathrm{set}\f$ Pickup level of the time-dependent limit
        Ifdmax,  ///< \f$I_\mathrm{fd}^{\max}\f$ Field current that starts the hard limit
        Tpickup, ///< \f$T_\mathrm{pickup}\f$ Timer setting
        RunBack, ///< \f$T_\mathrm{RB}\f$ Runback setting
        Ifcont,  ///< \f$I_\mathrm{cont}\f$ Maximum continuous field current
        Alarm,   ///< \f$I_\mathrm{alarm}\f$ Alarm code
      };

      /// Buses for the OEL1 limiter model.
      enum class Oel1Buses : size_t
      {
      };

      /// Signal inputs for the OEL1 limiter model.
      enum class Oel1SignalInputs : size_t
      {
        ifd, ///< Required machine field current signal ID
        efd, ///< Optional machine field voltage signal ID
      };

      /// Signal outputs for the OEL1 limiter model.
      enum class Oel1SignalOutputs : size_t
      {
        voel,  ///< Required bias of the voltage reference signal ID
        vhard, ///< Optional hard limit of the field voltage signal ID
      };

      /// Variables available through the monitor interface.
      enum class Oel1MonitorableVariables : size_t
      {
        voel,  ///< Bias of the voltage reference
        vhard, ///< Hard limit of the field voltage
        timer, ///< Timer
      };

      /// Initial values for the OEL1 limiter model.
      enum class Oel1InitialValues : size_t
      {
        voel,  ///< Bias of the voltage reference
        vhard, ///< Hard limit of the field voltage
        ifd,   ///< Machine field current
        efd,   ///< Machine field voltage
      };

      /**
       * @brief Model data for OEL1: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Oel1
       */
      template <typename real_type, typename index_type>
      using Oel1Data =
          ComponentData<real_type,
                        index_type,
                        Oel1Parameters,
                        Oel1Buses,
                        Oel1SignalInputs,
                        Oel1SignalOutputs,
                        Oel1MonitorableVariables,
                        Oel1InitialValues>;

      /// Type of the manifest of the OEL1 data
      using Oel1Manifest = ComponentManifest<Oel1Parameters,
                                             Oel1Buses,
                                             Oel1SignalInputs,
                                             Oel1SignalOutputs,
                                             Oel1MonitorableVariables,
                                             Oel1InitialValues>;

      /// Units, symbols and descriptions of the OEL1 data
      inline constexpr Oel1Manifest OEL1_MANIFEST{
          .class_name     = "Oel1",
          .description    = "Over-excitation limiter model with a reference runback and a hard limit",
          .parameters     = {{
              {Oel1Parameters::Vfdflag, "integer", "I_\\mathrm{fl}", "Signal of the time-dependent limit"},
              {Oel1Parameters::Ifdset, "p.u.", "I_\\mathrm{set}", "Pickup level of the time-dependent limit"},
              {Oel1Parameters::Ifdmax, "p.u.", "I_\\mathrm{fd}^{\\max}", "Field current that starts the hard limit"},
              {Oel1Parameters::Tpickup, "s", "T_\\mathrm{pickup}", "Timer setting"},
              {Oel1Parameters::RunBack, "s/p.u.", "T_\\mathrm{RB}", "Runback setting"},
              {Oel1Parameters::Ifcont, "p.u.", "I_\\mathrm{cont}", "Maximum continuous field current"},
              {Oel1Parameters::Alarm, "integer", "I_\\mathrm{alarm}", "Alarm code"},
          }},
          .buses          = {},
          .inputs         = {{
              {Oel1SignalInputs::ifd, "Machine field current"},
              {Oel1SignalInputs::efd, "Machine field voltage"},
          }},
          .outputs        = {{
              {Oel1SignalOutputs::voel, "Bias of the voltage reference"},
              {Oel1SignalOutputs::vhard, "Hard limit of the field voltage"},
          }},
          .monitors       = {{
              {Oel1MonitorableVariables::voel, "p.u.", "Bias of the voltage reference"},
              {Oel1MonitorableVariables::vhard, "p.u.", "Hard limit of the field voltage"},
              {Oel1MonitorableVariables::timer, "p.u.", "Timer"},
          }},
          .initial_values = {{
              {Oel1InitialValues::voel, "p.u.", "Bias of the voltage reference"},
              {Oel1InitialValues::vhard, "p.u.", "Hard limit of the field voltage"},
              {Oel1InitialValues::ifd, "p.u.", "Machine field current"},
              {Oel1InitialValues::efd, "p.u.", "Machine field voltage"},
          }},
      };

      static_assert(OEL1_MANIFEST.complete());
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
