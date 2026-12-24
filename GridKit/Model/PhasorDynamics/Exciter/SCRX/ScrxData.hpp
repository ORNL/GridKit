/**
 * @file ScrxData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the SCRX exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the SCRX exciter model.
      enum class ScrxParameters : size_t
      {
        Ta,      ///< \f$T_A\f$ Lead-lag numerator time constant
        Tb,      ///< \f$T_B\f$ Lead-lag denominator time constant
        K,       ///< \f$K\f$ Exciter gain
        Te,      ///< \f$T_E\f$ Exciter time constant
        Efdmax,  ///< \f$E_\mathrm{fd}^{\max}\f$ Maximum exciter output ahead of the source multiplier
        Efdmin,  ///< \f$E_\mathrm{fd}^{\min}\f$ Minimum exciter output ahead of the source multiplier
        Cswitch, ///< \f$C_\mathrm{sw}\f$ Source multiplier selector
        Rc_Rfd,  ///< \f$R_c/R_\mathrm{fd}\f$ Ratio of field discharge to field winding resistance
      };

      /// Buses for the SCRX exciter model.
      enum class ScrxBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the SCRX exciter model.
      enum class ScrxSignalInputs : size_t
      {
        vref, ///< Optional voltage-control reference signal ID
        vuel, ///< Optional under-excitation limiter input signal ID
        vs,   ///< Optional stabilizer input signal signal ID
        voel, ///< Optional over-excitation limiter input signal ID
      };

      /// Signal outputs for the SCRX exciter model.
      enum class ScrxSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class ScrxMonitorableVariables : size_t
      {
        efd,     ///< Field-voltage output
        efd_pre, ///< Exciter output ahead of the source multiplier
        vll,     ///< Lead-lag output
        msrc,    ///< Source multiplier
      };

      /// Initial values for the SCRX exciter model.
      enum class ScrxInitialValues : size_t
      {
        efd,  ///< Field-voltage output
        vuel, ///< Under-excitation limiter input
        vs,   ///< Stabilizer input signal
        voel, ///< Over-excitation limiter input
        vref, ///< Voltage-control reference
      };

      /**
       * @brief Model data for SCRX: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Scrx
       */
      template <typename real_type, typename index_type>
      using ScrxData =
          ComponentData<real_type,
                        index_type,
                        ScrxParameters,
                        ScrxBuses,
                        ScrxSignalInputs,
                        ScrxSignalOutputs,
                        ScrxMonitorableVariables,
                        ScrxInitialValues>;

      /// Type of the manifest of the SCRX data
      using ScrxManifest = ComponentManifest<ScrxParameters,
                                             ScrxBuses,
                                             ScrxSignalInputs,
                                             ScrxSignalOutputs,
                                             ScrxMonitorableVariables,
                                             ScrxInitialValues>;

      /// Units, symbols and descriptions of the SCRX data
      inline constexpr ScrxManifest SCRX_MANIFEST{
          .class_name     = "Scrx",
          .description    = "Bus-fed or solid-fed static excitation-system model",
          .parameters     = {{
              {ScrxParameters::Ta, "s", "T_A", "Lead-lag numerator time constant"},
              {ScrxParameters::Tb, "s", "T_B", "Lead-lag denominator time constant"},
              {ScrxParameters::K, "p.u.", "K", "Exciter gain"},
              {ScrxParameters::Te, "s", "T_E", "Exciter time constant"},
              {ScrxParameters::Efdmax, "p.u.", "E_\\mathrm{fd}^{\\max}", "Maximum exciter output ahead of the source multiplier"},
              {ScrxParameters::Efdmin, "p.u.", "E_\\mathrm{fd}^{\\min}", "Minimum exciter output ahead of the source multiplier"},
              {ScrxParameters::Cswitch, "integer", "C_\\mathrm{sw}", "Source multiplier selector"},
              {ScrxParameters::Rc_Rfd, "p.u.", "R_c/R_\\mathrm{fd}", "Ratio of field discharge to field winding resistance"},
          }},
          .buses          = {{
              {ScrxBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {ScrxSignalInputs::vref, "Voltage-control reference"},
              {ScrxSignalInputs::vuel, "Under-excitation limiter input"},
              {ScrxSignalInputs::vs, "Stabilizer input signal"},
              {ScrxSignalInputs::voel, "Over-excitation limiter input"},
          }},
          .outputs        = {{
              {ScrxSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {ScrxMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {ScrxMonitorableVariables::efd_pre, "p.u.", "Exciter output ahead of the source multiplier"},
              {ScrxMonitorableVariables::vll, "p.u.", "Lead-lag output"},
              {ScrxMonitorableVariables::msrc, "p.u.", "Source multiplier"},
          }},
          .initial_values = {{
              {ScrxInitialValues::efd, "p.u.", "Field-voltage output"},
              {ScrxInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {ScrxInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {ScrxInitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {ScrxInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(SCRX_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
