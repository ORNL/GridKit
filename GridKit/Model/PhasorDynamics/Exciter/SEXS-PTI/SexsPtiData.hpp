/**
 * @file SexsPtiData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the SEXS-PTI exciter.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the SEXS-PTI exciter model.
      enum class SexsPtiParameters : size_t
      {
        Ta,     ///< Numerator time constant of lag-lead block
        Tb,     ///< Denominator time constant of lag-lead block
        Te,     ///< Exciter field time constant
        K,      ///< Voltage regulator gain
        Efdmax, ///< Maximum excitation output
        Efdmin, ///< Minimum excitation output
      };

      /// Buses for the SEXS-PTI exciter model.
      enum class SexsPtiBuses : size_t
      {
        bus, ///< Unique ID of the terminal bus
      };

      /// Signal inputs for the SEXS-PTI exciter model.
      enum class SexsPtiSignalInputs : size_t
      {
        vref, ///< Unique ID of the optional voltage reference signal
        vs,   ///< Unique ID of the optional stabilizer output signal
        vuel, ///< Unique ID of the optional under-excitation limiter signal
        voel, ///< Unique ID of the optional over-excitation limiter signal
      };

      /// Signal outputs for the SEXS-PTI exciter model.
      enum class SexsPtiSignalOutputs : size_t
      {
        efd, ///< Unique ID of the output efd signal
      };

      /// Monitorable variables for the SEXS-PTI exciter model.
      enum class SexsPtiMonitorableVariables : size_t
      {
        efd, ///< Field voltage output
      };

      /// Initial values for the SEXS-PTI exciter model.
      enum class SexsPtiInitialValues : size_t
      {
        efd,
        vs,
        vuel,
        voel,
        vref,
      };

      template <typename real_type, typename index_type>
      using SexsPtiData =
          ComponentData<real_type,
                        index_type,
                        SexsPtiParameters,
                        SexsPtiBuses,
                        SexsPtiSignalInputs,
                        SexsPtiSignalOutputs,
                        SexsPtiMonitorableVariables,
                        SexsPtiInitialValues>;

      /// Type of the manifest of the SEXS-PTI data
      using SexsPtiManifest = ComponentManifest<SexsPtiParameters,
                                                SexsPtiBuses,
                                                SexsPtiSignalInputs,
                                                SexsPtiSignalOutputs,
                                                SexsPtiMonitorableVariables,
                                                SexsPtiInitialValues>;

      /// Units, symbols and descriptions of the SEXS-PTI data
      inline constexpr SexsPtiManifest SEXSPTI_MANIFEST{
          .class_name     = "SexsPti",
          .description    = "Simplified excitation-system model",
          .parameters     = {{
              {SexsPtiParameters::Ta, "s", "T_A", "Numerator time constant of lead-lag block"},
              {SexsPtiParameters::Tb, "s", "T_B", "Denominator time constant of lead-lag block"},
              {SexsPtiParameters::Te, "s", "T_E", "Exciter field time constant"},
              {SexsPtiParameters::K, "p.u.", "K", "Voltage regulator gain"},
              {SexsPtiParameters::Efdmax, "p.u.", "E_{\\mathrm{fd}}^{\\max}", "Maximum excitation output"},
              {SexsPtiParameters::Efdmin, "p.u.", "E_{\\mathrm{fd}}^{\\min}", "Minimum excitation output"},
          }},
          .buses          = {{
              {SexsPtiBuses::bus, "Terminal bus voltage"},
          }},
          .inputs         = {{
              {SexsPtiSignalInputs::vref, "Voltage-control reference"},
              {SexsPtiSignalInputs::vs, "Stabilizer input signal"},
              {SexsPtiSignalInputs::vuel, "Under-excitation limiter input"},
              {SexsPtiSignalInputs::voel, "Over-excitation limiter input"},
          }},
          .outputs        = {{
              {SexsPtiSignalOutputs::efd, "Required field-voltage output seeded by the machine"},
          }},
          .monitors       = {{
              {SexsPtiMonitorableVariables::efd, "p.u.", "Field-voltage output"},
          }},
          .initial_values = {{
              {SexsPtiInitialValues::efd, "p.u.", "Initial field voltage"},
              {SexsPtiInitialValues::vs, "p.u.", "Stabilizer voltage"},
              {SexsPtiInitialValues::vuel, "p.u.", "Underexcitation limiter voltage"},
              {SexsPtiInitialValues::voel, "p.u.", "Overexcitation limiter voltage"},
              {SexsPtiInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(SEXSPTI_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
