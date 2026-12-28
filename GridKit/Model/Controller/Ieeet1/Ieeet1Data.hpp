/**
 * @file Ieeet1Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @author Adam Birchfield (abirchfield@tamu.edu)
 * @brief Enumerations and manifest of the IEEET1 exciter data.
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
      /// Parameters of an `Ieeet1`
      enum class Ieeet1Parameters : size_t
      {
        Tr,      ///< Time constant for voltage sensing
        Ka,      ///< Coefficient for voltage regulation
        Ta,      ///< Time constant for voltage regulation
        Ke,      ///< Exciter field resistance line slope margin, 0 requests automatic calculation
        Te,      ///< Time constant for excitation system
        Kf,      ///< Coefficient for feedback
        Tf,      ///< Time constant for feedback
        Vrmin,   ///< Lower limit to voltage regulation
        Vrmax,   ///< Upper limit to voltage regulation
        E1,      ///< First saturation voltage point
        E2,      ///< Second saturation voltage point
        Se1,     ///< Saturation coefficient at E1
        Se2,     ///< Saturation coefficient at E2
        Ispdlim, ///< Speed limit flag indicator
      };

      /// Buses of an `Ieeet1`
      enum class Ieeet1Buses : size_t
      {
      };

      /// Signal inputs of an `Ieeet1`
      enum class Ieeet1SignalInputs : size_t
      {
        ec,    ///< Terminal-voltage magnitude
        speed, ///< Machine speed deviation
        vref,  ///< Voltage-control reference
        vs,    ///< Stabilizer signal
        vuel,  ///< Under-excitation limiter signal
        voel,  ///< Over-excitation limiter signal
      };

      /// Signal outputs of an `Ieeet1`
      enum class Ieeet1SignalOutputs : size_t
      {
        efd, ///< Field voltage
      };

      /// Monitorable variables of an `Ieeet1`
      enum class Ieeet1MonitorableVariables : size_t
      {
        efd,  ///< Field voltage
        ksat, ///< Scaled-quadratic saturation contribution
      };

      /// Initial values of an `Ieeet1`
      enum class Ieeet1InitialValues : size_t
      {
        ec,    ///< Terminal-voltage magnitude
        speed, ///< Machine speed deviation
        vref,  ///< Voltage-control reference
        vs,    ///< Stabilizer signal
        vuel,  ///< Under-excitation limiter signal
        voel,  ///< Over-excitation limiter signal
        efd,   ///< Field voltage
      };

      /// Type of the manifest of an `Ieeet1`
      using Ieeet1Manifest = ComponentManifest<Ieeet1Parameters,
                                               Ieeet1Buses,
                                               Ieeet1SignalInputs,
                                               Ieeet1SignalOutputs,
                                               Ieeet1MonitorableVariables,
                                               Ieeet1InitialValues>;

      /// Units, symbols and descriptions of an `Ieeet1`
      inline constexpr Ieeet1Manifest IEEET1_MANIFEST{
          .class_name     = "Ieeet1",
          .description    = "IEEE Type 1 excitation-system model",
          .parameters     = {{
              {Ieeet1Parameters::Tr, "s", "T_R", "Time constant for voltage sensing"},
              {Ieeet1Parameters::Ka, "p.u.", "K_A", "Coefficient for voltage regulation"},
              {Ieeet1Parameters::Ta, "s", "T_A", "Time constant for voltage regulation"},
              {Ieeet1Parameters::Ke, "p.u.", "K_E", "Exciter field resistance line slope margin, 0 requests automatic calculation"},
              {Ieeet1Parameters::Te, "s", "T_E", "Time constant for excitation system"},
              {Ieeet1Parameters::Kf, "p.u.", "K_F", "Coefficient for feedback"},
              {Ieeet1Parameters::Tf, "s", "T_F", "Time constant for feedback"},
              {Ieeet1Parameters::Vrmin, "p.u.", "V_R^{\\min}", "Lower limit to voltage regulation"},
              {Ieeet1Parameters::Vrmax, "p.u.", "V_R^{\\max}", "Upper limit to voltage regulation"},
              {Ieeet1Parameters::E1, "p.u.", "E_1", "First saturation voltage point"},
              {Ieeet1Parameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
              {Ieeet1Parameters::Se1, "p.u.", "S_1", "Saturation coefficient at E1"},
              {Ieeet1Parameters::Se2, "p.u.", "S_2", "Saturation coefficient at E2"},
              {Ieeet1Parameters::Ispdlim, "binary", "I_{\\mathrm{spdlim}}", "Speed limit flag indicator"},
          }},
          .buses          = {},
          .inputs         = {{
              {Ieeet1SignalInputs::ec, "Terminal-voltage magnitude"},
              {Ieeet1SignalInputs::speed, "Machine speed deviation"},
              {Ieeet1SignalInputs::vref, "Voltage-control reference"},
              {Ieeet1SignalInputs::vs, "Stabilizer signal"},
              {Ieeet1SignalInputs::vuel, "Under-excitation limiter signal"},
              {Ieeet1SignalInputs::voel, "Over-excitation limiter signal"},
          }},
          .outputs        = {{
              {Ieeet1SignalOutputs::efd, "Field voltage"},
          }},
          .monitors       = {{
              {Ieeet1MonitorableVariables::efd, "p.u.", "Field voltage"},
              {Ieeet1MonitorableVariables::ksat, "p.u.", "Scaled-quadratic saturation contribution"},
          }},
          .initial_values = {{
              {Ieeet1InitialValues::ec, "p.u.", "Terminal-voltage magnitude"},
              {Ieeet1InitialValues::speed, "p.u.", "Machine speed deviation"},
              {Ieeet1InitialValues::vref, "p.u.", "Voltage-control reference"},
              {Ieeet1InitialValues::vs, "p.u.", "Stabilizer signal"},
              {Ieeet1InitialValues::vuel, "p.u.", "Under-excitation limiter signal"},
              {Ieeet1InitialValues::voel, "p.u.", "Over-excitation limiter signal"},
              {Ieeet1InitialValues::efd, "p.u.", "Field voltage"},
          }},
      };

      static_assert(IEEET1_MANIFEST.complete());
    } // namespace Controller
  } // namespace Model
} // namespace GridKit
