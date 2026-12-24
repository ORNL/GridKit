/**
 * @file Ieet1aData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the IEET1A exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the IEET1A exciter model.
      enum class Ieet1aParameters : size_t
      {
        Ka,     ///< \f$K_A\f$ Voltage-regulator gain
        Ta,     ///< \f$T_A\f$ Voltage-regulator time constant
        Vrmax,  ///< \f$V_R^{\max}\f$ Maximum voltage-regulator output
        Vrmin,  ///< \f$V_R^{\min}\f$ Minimum voltage-regulator output
        Ke,     ///< \f$K_E\f$ Exciter field resistance line slope margin
        Te,     ///< \f$T_E\f$ Exciter time constant
        Kf,     ///< \f$K_F\f$ Rate feedback gain
        Tf,     ///< \f$T_F\f$ Rate feedback time constant
        Efdmin, ///< \f$E_\mathrm{fd}^{\min}\f$ Minimum field voltage
        E1,     ///< \f$E_1\f$ First saturation voltage point
        SE1,    ///< \f$S_E(E_1)\f$ Saturation coefficient at E1
        Efdmax, ///< \f$E_\mathrm{fd}^{\max}\f$ Maximum field voltage
        SE2,    ///< \f$S_E(E_\mathrm{fd}^{\max})\f$ Saturation coefficient at Efdmax
      };

      /// Buses for the IEET1A exciter model.
      enum class Ieet1aBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the IEET1A exciter model.
      enum class Ieet1aSignalInputs : size_t
      {
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional stabilizer input signal signal ID
        vuel, ///< Optional under-excitation limiter input signal ID
        voel, ///< Optional over-excitation limiter input signal ID
      };

      /// Signal outputs for the IEET1A exciter model.
      enum class Ieet1aSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Ieet1aMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        vr,  ///< Voltage-regulator output
        vfe, ///< Exciter field-current feedback
      };

      /// Initial values for the IEET1A exciter model.
      enum class Ieet1aInitialValues : size_t
      {
        efd,  ///< Field-voltage output
        vs,   ///< Stabilizer input signal
        vuel, ///< Under-excitation limiter input
        voel, ///< Over-excitation limiter input
        vref, ///< Voltage-control reference
      };

      /**
       * @brief Model data for IEET1A: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Ieet1a
       */
      template <typename real_type, typename index_type>
      using Ieet1aData =
          ComponentData<real_type,
                        index_type,
                        Ieet1aParameters,
                        Ieet1aBuses,
                        Ieet1aSignalInputs,
                        Ieet1aSignalOutputs,
                        Ieet1aMonitorableVariables,
                        Ieet1aInitialValues>;

      /// Type of the manifest of the IEET1A data
      using Ieet1aManifest = ComponentManifest<Ieet1aParameters,
                                               Ieet1aBuses,
                                               Ieet1aSignalInputs,
                                               Ieet1aSignalOutputs,
                                               Ieet1aMonitorableVariables,
                                               Ieet1aInitialValues>;

      /// Units, symbols and descriptions of the IEET1A data
      inline constexpr Ieet1aManifest IEET1A_MANIFEST{
          .class_name     = "Ieet1a",
          .description    = "Modified IEEE type 1 excitation-system model with field-voltage limits",
          .parameters     = {{
              {Ieet1aParameters::Ka, "p.u.", "K_A", "Voltage-regulator gain"},
              {Ieet1aParameters::Ta, "s", "T_A", "Voltage-regulator time constant"},
              {Ieet1aParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum voltage-regulator output"},
              {Ieet1aParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum voltage-regulator output"},
              {Ieet1aParameters::Ke, "p.u.", "K_E", "Exciter field resistance line slope margin"},
              {Ieet1aParameters::Te, "s", "T_E", "Exciter time constant"},
              {Ieet1aParameters::Kf, "p.u.", "K_F", "Rate feedback gain"},
              {Ieet1aParameters::Tf, "s", "T_F", "Rate feedback time constant"},
              {Ieet1aParameters::Efdmin, "p.u.", "E_\\mathrm{fd}^{\\min}", "Minimum field voltage"},
              {Ieet1aParameters::E1, "p.u.", "E_1", "First saturation voltage point"},
              {Ieet1aParameters::SE1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
              {Ieet1aParameters::Efdmax, "p.u.", "E_\\mathrm{fd}^{\\max}", "Maximum field voltage"},
              {Ieet1aParameters::SE2, "p.u.", "S_E(E_\\mathrm{fd}^{\\max})", "Saturation coefficient at Efdmax"},
          }},
          .buses          = {{
              {Ieet1aBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Ieet1aSignalInputs::vref, "Voltage-control reference"},
              {Ieet1aSignalInputs::vs, "Stabilizer input signal"},
              {Ieet1aSignalInputs::vuel, "Under-excitation limiter input"},
              {Ieet1aSignalInputs::voel, "Over-excitation limiter input"},
          }},
          .outputs        = {{
              {Ieet1aSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Ieet1aMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Ieet1aMonitorableVariables::vr, "p.u.", "Voltage-regulator output"},
              {Ieet1aMonitorableVariables::vfe, "p.u.", "Exciter field-current feedback"},
          }},
          .initial_values = {{
              {Ieet1aInitialValues::efd, "p.u.", "Field-voltage output"},
              {Ieet1aInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Ieet1aInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {Ieet1aInitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {Ieet1aInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(IEET1A_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
