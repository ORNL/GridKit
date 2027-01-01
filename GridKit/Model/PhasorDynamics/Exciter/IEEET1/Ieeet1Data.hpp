/**
 * @file Ieeet1Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 *
 * @brief Data structure and manifest for IEEET1 Data
 *
 */
#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Initial parameters for IEEET1 Exciter model
      enum class Ieeet1Parameters : size_t
      {
        Tr,      ///< Time constant for voltage sensing
        Ka,      ///< Coefficient for voltage regulation
        Ta,      ///< Time constant for voltage regulation
        Ke,      ///< Coefficient for excitation system
        Te,      ///< Time constant for excitation system
        Kf,      ///< Coefficient for feedback
        Tf,      ///< Time constant for feedback
        Vrmin,   ///< LL to voltage regulation
        Vrmax,   ///< HH to voltage regulation
        E1,      ///< Saturation parameter
        E2,      ///< Saturation parameter
        Se1,     ///< Saturation parameter
        Se2,     ///< Saturation parameter
        Ispdlim, ///< Speed limit flag indicator
        SatFunc, ///< \f$s_{\mathrm{sat}}\f$ Saturation curve selector
      };

      /// Buses for a IEEET1 Exciter model
      enum class Ieeet1Buses : size_t
      {
        bus, ///< Unique ID of the terminal bus
      };

      /// Signal inputs for a IEEET1 Exciter model
      enum class Ieeet1SignalInputs : size_t
      {
        speed, ///< Unique ID of the generator speed signal
        vref,  ///< Unique ID of the voltage reference signal (optional)
        vs,    ///< Unique ID of the stabilizer output signal (optional)
        vuel,  ///< Unique ID of the under-excitation limiter signal (optional)
        voel,  ///< Unique ID of the over-excitation limiter signal (optional)
      };

      /// Signal outputs for a IEEET1 Exciter model
      enum class Ieeet1SignalOutputs : size_t
      {
        efd, ///< Unique ID of the output efd signal
      };

      /// Variables able to be monitored for a IEEET1 Exciter model
      enum class Ieeet1MonitorableVariables : size_t
      {
        efd,
        ksat,
      };

      /// Initial values for a IEEET1 Exciter model
      enum class Ieeet1InitialValues : size_t
      {
        efd,
        speed,
        vs,
        vuel,
        voel,
        vref,
      };

      /**
       * @brief Contains modeling data for a IEEET1 Exciter model.
       *
       * @tparam real_type  Real parameter data type
       * @tparam index_type Integer parameter data type
       *
       * Integer parameters are of the same type as matrix and vector indices.
       */
      template <typename real_type, typename index_type>
      using Ieeet1Data =
          ComponentData<real_type,
                        index_type,
                        Ieeet1Parameters,
                        Ieeet1Buses,
                        Ieeet1SignalInputs,
                        Ieeet1SignalOutputs,
                        Ieeet1MonitorableVariables,
                        Ieeet1InitialValues>;

      /// Type of the manifest of the IEEET1 data
      using Ieeet1Manifest = ComponentManifest<Ieeet1Parameters,
                                               Ieeet1Buses,
                                               Ieeet1SignalInputs,
                                               Ieeet1SignalOutputs,
                                               Ieeet1MonitorableVariables,
                                               Ieeet1InitialValues>;

      /// Units, symbols and descriptions of the IEEET1 data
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
              {Ieeet1Parameters::E1, "p.u.", "E_1", "Saturation parameter"},
              {Ieeet1Parameters::E2, "p.u.", "E_2", "Saturation parameter"},
              {Ieeet1Parameters::Se1, "p.u.", "S_1", "Saturation parameter"},
              {Ieeet1Parameters::Se2, "p.u.", "S_2", "Saturation parameter"},
              {Ieeet1Parameters::Ispdlim, "binary", "I_{\\mathrm{spdlim}}", "Speed limit flag indicator"},
              {Ieeet1Parameters::SatFunc, "integer", "s_{\\mathrm{sat}}", "Saturation curve (1 scaled quadratic, 2 quadratic)"},
          }},
          .buses          = {{
              {Ieeet1Buses::bus, "Terminal bus voltage"},
          }},
          .inputs         = {{
              {Ieeet1SignalInputs::speed, "Machine speed deviation"},
              {Ieeet1SignalInputs::vref, "Voltage-control reference"},
              {Ieeet1SignalInputs::vs, "Stabilizer input signal"},
              {Ieeet1SignalInputs::vuel, "Under-excitation limiter input"},
              {Ieeet1SignalInputs::voel, "Over-excitation limiter input"},
          }},
          .outputs        = {{
              {Ieeet1SignalOutputs::efd, "Field-voltage output seeded by the machine"},
          }},
          .monitors       = {{
              {Ieeet1MonitorableVariables::efd, "p.u.", "Field winding voltage"},
              {Ieeet1MonitorableVariables::ksat, "p.u.", "Saturation contribution"},
          }},
          .initial_values = {{
              {Ieeet1InitialValues::efd, "p.u.", "Initial field voltage"},
              {Ieeet1InitialValues::speed, "p.u.", "Machine speed deviation"},
              {Ieeet1InitialValues::vs, "p.u.", "Stabilizer voltage"},
              {Ieeet1InitialValues::vuel, "p.u.", "Underexcitation limiter voltage"},
              {Ieeet1InitialValues::voel, "p.u.", "Overexcitation limiter voltage"},
              {Ieeet1InitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(IEEET1_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
