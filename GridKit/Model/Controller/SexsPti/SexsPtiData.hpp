/**
 * @file SexsPtiData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enumerations and manifest of the SEXS-PTI exciter data.
 */

#pragma once

#include <cstddef>

#include <GridKit/Model/ComponentManifest.hpp>

namespace GridKit
{
  namespace Model
  {
    namespace Controller
    {
      /// Parameters of a `SexsPti`
      enum class SexsPtiParameters : size_t
      {
        Ta,     ///< Numerator time constant of the lead-lag block
        Tb,     ///< Denominator time constant of the lead-lag block
        Te,     ///< Exciter field time constant
        K,      ///< Voltage regulator gain
        Efdmax, ///< Maximum field voltage
        Efdmin, ///< Minimum field voltage
      };

      /// Buses of a `SexsPti`
      enum class SexsPtiBuses : size_t
      {
      };

      /// Signal inputs of a `SexsPti`
      enum class SexsPtiSignalInputs : size_t
      {
        ec,   ///< Terminal-voltage magnitude
        vref, ///< Voltage-control reference
        vs,   ///< Stabilizer signal
        vuel, ///< Under-excitation limiter signal
        voel, ///< Over-excitation limiter signal
      };

      /// Signal outputs of a `SexsPti`
      enum class SexsPtiSignalOutputs : size_t
      {
        efd, ///< Field voltage
      };

      /// Monitorable variables of a `SexsPti`
      enum class SexsPtiMonitorableVariables : size_t
      {
        efd, ///< Field voltage
      };

      /// Initial values of a `SexsPti`
      enum class SexsPtiInitialValues : size_t
      {
        ec,   ///< Terminal-voltage magnitude
        vref, ///< Voltage-control reference
        vs,   ///< Stabilizer signal
        vuel, ///< Under-excitation limiter signal
        voel, ///< Over-excitation limiter signal
        efd,  ///< Field voltage
      };

      /// Type of the manifest of a `SexsPti`
      using SexsPtiManifest = ComponentManifest<SexsPtiParameters,
                                                SexsPtiBuses,
                                                SexsPtiSignalInputs,
                                                SexsPtiSignalOutputs,
                                                SexsPtiMonitorableVariables,
                                                SexsPtiInitialValues>;

      /// Units, symbols and descriptions of a `SexsPti`
      inline constexpr SexsPtiManifest SEXSPTI_MANIFEST{
          .class_name     = "SexsPti",
          .description    = "Simplified excitation-system model",
          .parameters     = {{
              {SexsPtiParameters::Ta, "s", "T_A", "Numerator time constant of the lead-lag block"},
              {SexsPtiParameters::Tb, "s", "T_B", "Denominator time constant of the lead-lag block"},
              {SexsPtiParameters::Te, "s", "T_E", "Exciter field time constant"},
              {SexsPtiParameters::K, "p.u.", "K", "Voltage regulator gain"},
              {SexsPtiParameters::Efdmax, "p.u.", "E_{\\mathrm{fd}}^{\\max}", "Maximum field voltage"},
              {SexsPtiParameters::Efdmin, "p.u.", "E_{\\mathrm{fd}}^{\\min}", "Minimum field voltage"},
          }},
          .buses          = {},
          .inputs         = {{
              {SexsPtiSignalInputs::ec, "Terminal-voltage magnitude"},
              {SexsPtiSignalInputs::vref, "Voltage-control reference"},
              {SexsPtiSignalInputs::vs, "Stabilizer signal"},
              {SexsPtiSignalInputs::vuel, "Under-excitation limiter signal"},
              {SexsPtiSignalInputs::voel, "Over-excitation limiter signal"},
          }},
          .outputs        = {{
              {SexsPtiSignalOutputs::efd, "Field voltage"},
          }},
          .monitors       = {{
              {SexsPtiMonitorableVariables::efd, "p.u.", "Field voltage"},
          }},
          .initial_values = {{
              {SexsPtiInitialValues::ec, "p.u.", "Terminal-voltage magnitude"},
              {SexsPtiInitialValues::vref, "p.u.", "Voltage-control reference"},
              {SexsPtiInitialValues::vs, "p.u.", "Stabilizer signal"},
              {SexsPtiInitialValues::vuel, "p.u.", "Under-excitation limiter signal"},
              {SexsPtiInitialValues::voel, "p.u.", "Over-excitation limiter signal"},
              {SexsPtiInitialValues::efd, "p.u.", "Field voltage"},
          }},
      };

      static_assert(SEXSPTI_MANIFEST.complete());
    } // namespace Controller
  } // namespace Model
} // namespace GridKit
