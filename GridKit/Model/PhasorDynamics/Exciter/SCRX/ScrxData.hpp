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
        Ta,      ///< Lead-lag numerator time constant [s]
        Tb,      ///< Lead-lag denominator time constant [s]
        K,       ///< Exciter gain [p.u.]
        Te,      ///< Exciter lag time constant [s]
        Efdmax,  ///< Upper limit before source multiplication [p.u.]
        Efdmin,  ///< Lower limit before source multiplication [p.u.]
        Cswitch, ///< Source selector (0 bus-fed, 1 solid-fed)
        Rc_Rfd,  ///< Resistance ratio retained for input compatibility
      };

      /// Buses for the SCRX exciter model.
      enum class ScrxBuses : size_t
      {
        bus, ///< Terminal bus supplying unconnected voltage inputs
      };

      /// Signal inputs for the SCRX exciter model.
      enum class ScrxSignalInputs : size_t
      {
        ec,   ///< Compensated terminal voltage
        et,   ///< Terminal voltage for the bus-fed source
        vref, ///< Voltage reference initialized by the exciter
        vuel, ///< Under-excitation limiter input
        vs,   ///< Stabilizer input
        voel, ///< Over-excitation limiter input
      };

      /// Signal outputs for the SCRX exciter model.
      enum class ScrxSignalOutputs : size_t
      {
        efd, ///< Field voltage seeded by the machine
      };

      /// Monitorable variables for the SCRX exciter model.
      enum class ScrxMonitorableVariables : size_t
      {
        efd,     ///< Field-voltage output
        efd_pre, ///< Limited exciter output before source multiplication
        vll,     ///< Lead-lag output
        msrc,    ///< Source multiplier
      };

      /// Initial values for the SCRX exciter model.
      enum class ScrxInitialValues : size_t
      {
        efd,
        ec,
        et,
        vs,
        vuel,
        voel,
        vref,
      };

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
          .description    = "Static excitation-system model",
          .parameters     = {{
              {ScrxParameters::Ta, "s", "T_A", "Lead-lag numerator time constant"},
              {ScrxParameters::Tb, "s", "T_B", "Lead-lag denominator time constant"},
              {ScrxParameters::K, "p.u.", "K", "Exciter gain"},
              {ScrxParameters::Te, "s", "T_E", "Exciter lag time constant"},
              {ScrxParameters::Efdmax, "p.u.", "E_{\\mathrm{fd}}^{\\max}", "Upper limit before source multiplication"},
              {ScrxParameters::Efdmin, "p.u.", "E_{\\mathrm{fd}}^{\\min}", "Lower limit before source multiplication"},
              {ScrxParameters::Cswitch, "binary", "C_{\\mathrm{sw}}", "Source selector (0 bus-fed, 1 solid-fed)"},
              {ScrxParameters::Rc_Rfd, "p.u.", "R_c/R_{\\mathrm{fd}}", "Resistance ratio retained for input compatibility"},
          }},
          .buses          = {{
              {ScrxBuses::bus, "Terminal bus voltage"},
          }},
          .inputs         = {{
              {ScrxSignalInputs::ec, "Compensated terminal-voltage magnitude"},
              {ScrxSignalInputs::et, "Terminal-voltage magnitude for the bus-fed source"},
              {ScrxSignalInputs::vref, "Voltage-control reference"},
              {ScrxSignalInputs::vuel, "Under-excitation limiter input"},
              {ScrxSignalInputs::vs, "Stabilizer input signal"},
              {ScrxSignalInputs::voel, "Over-excitation limiter input"},
          }},
          .outputs        = {{
              {ScrxSignalOutputs::efd, "Field-voltage output seeded by the machine"},
          }},
          .monitors       = {{
              {ScrxMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {ScrxMonitorableVariables::efd_pre, "p.u.", "Limited exciter output before source multiplication"},
              {ScrxMonitorableVariables::vll, "p.u.", "Lead-lag output"},
              {ScrxMonitorableVariables::msrc, "p.u.", "Source multiplier"},
          }},
          .initial_values = {{
              {ScrxInitialValues::efd, "p.u.", "Initial field voltage"},
              {ScrxInitialValues::ec, "p.u.", "Compensated terminal voltage"},
              {ScrxInitialValues::et, "p.u.", "Terminal voltage for the bus-fed source"},
              {ScrxInitialValues::vs, "p.u.", "Stabilizer voltage"},
              {ScrxInitialValues::vuel, "p.u.", "Underexcitation limiter voltage"},
              {ScrxInitialValues::voel, "p.u.", "Overexcitation limiter voltage"},
              {ScrxInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(SCRX_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
