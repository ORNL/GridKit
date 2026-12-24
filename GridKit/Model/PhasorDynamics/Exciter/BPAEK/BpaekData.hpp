/**
 * @file BpaekData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the BPAEK exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the BPAEK exciter model.
      enum class BpaekParameters : size_t
      {
        Ka,     ///< \f$K_A\f$ Voltage-regulator gain
        Ta,     ///< \f$T_A\f$ Voltage-regulator time constant
        Ta1,    ///< \f$T_\mathrm{A1}\f$ Regulator output time constant
        Vrmax,  ///< \f$V_R^{\max}\f$ Maximum voltage-regulator output
        Vrmin,  ///< \f$V_R^{\min}\f$ Minimum voltage-regulator output
        Ke,     ///< \f$K_E\f$ Exciter field resistance constant
        Te,     ///< \f$T_E\f$ Exciter time constant
        E1,     ///< \f$E_1\f$ First saturation voltage point
        SE1,    ///< \f$S_E(E_1)\f$ Saturation coefficient at E1
        E2,     ///< \f$E_2\f$ Second saturation voltage point
        SE2,    ///< \f$S_E(E_2)\f$ Saturation coefficient at E2
        Efdmax, ///< \f$E_\mathrm{fd}^{\max}\f$ Maximum field voltage
        Kf,     ///< \f$K_F\f$ Rate feedback gain
        Tf,     ///< \f$T_F\f$ Rate feedback time constant
      };

      /// Buses for the BPAEK exciter model.
      enum class BpaekBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the BPAEK exciter model.
      enum class BpaekSignalInputs : size_t
      {
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional stabilizer input signal signal ID
      };

      /// Signal outputs for the BPAEK exciter model.
      enum class BpaekSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class BpaekMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        vr,  ///< Voltage-regulator output
        vfe, ///< Exciter field-current feedback
      };

      /// Initial values for the BPAEK exciter model.
      enum class BpaekInitialValues : size_t
      {
        efd,  ///< Field-voltage output
        vs,   ///< Stabilizer input signal
        vref, ///< Voltage-control reference
      };

      /**
       * @brief Model data for BPAEK: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Bpaek
       */
      template <typename real_type, typename index_type>
      using BpaekData =
          ComponentData<real_type,
                        index_type,
                        BpaekParameters,
                        BpaekBuses,
                        BpaekSignalInputs,
                        BpaekSignalOutputs,
                        BpaekMonitorableVariables,
                        BpaekInitialValues>;

      /// Type of the manifest of the BPAEK data
      using BpaekManifest = ComponentManifest<BpaekParameters,
                                              BpaekBuses,
                                              BpaekSignalInputs,
                                              BpaekSignalOutputs,
                                              BpaekMonitorableVariables,
                                              BpaekInitialValues>;

      /// Units, symbols and descriptions of the BPAEK data
      inline constexpr BpaekManifest BPAEK_MANIFEST{
          .class_name     = "Bpaek",
          .description    = "BPA type EK General Electric Alterrex excitation-system model",
          .parameters     = {{
              {BpaekParameters::Ka, "p.u.", "K_A", "Voltage-regulator gain"},
              {BpaekParameters::Ta, "s", "T_A", "Voltage-regulator time constant"},
              {BpaekParameters::Ta1, "s", "T_\\mathrm{A1}", "Regulator output time constant"},
              {BpaekParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum voltage-regulator output"},
              {BpaekParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum voltage-regulator output"},
              {BpaekParameters::Ke, "p.u.", "K_E", "Exciter field resistance constant"},
              {BpaekParameters::Te, "s", "T_E", "Exciter time constant"},
              {BpaekParameters::E1, "p.u.", "E_1", "First saturation voltage point"},
              {BpaekParameters::SE1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
              {BpaekParameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
              {BpaekParameters::SE2, "p.u.", "S_E(E_2)", "Saturation coefficient at E2"},
              {BpaekParameters::Efdmax, "p.u.", "E_\\mathrm{fd}^{\\max}", "Maximum field voltage"},
              {BpaekParameters::Kf, "p.u.", "K_F", "Rate feedback gain"},
              {BpaekParameters::Tf, "s", "T_F", "Rate feedback time constant"},
          }},
          .buses          = {{
              {BpaekBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {BpaekSignalInputs::vref, "Voltage-control reference"},
              {BpaekSignalInputs::vs, "Stabilizer input signal"},
          }},
          .outputs        = {{
              {BpaekSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {BpaekMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {BpaekMonitorableVariables::vr, "p.u.", "Voltage-regulator output"},
              {BpaekMonitorableVariables::vfe, "p.u.", "Exciter field-current feedback"},
          }},
          .initial_values = {{
              {BpaekInitialValues::efd, "p.u.", "Field-voltage output"},
              {BpaekInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {BpaekInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(BPAEK_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
