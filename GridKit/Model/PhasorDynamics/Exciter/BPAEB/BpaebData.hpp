/**
 * @file BpaebData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the BPAEB exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the BPAEB exciter model.
      enum class BpaebParameters : size_t
      {
        Tr,     ///< \f$T_R\f$ Voltage transducer time constant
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
        Tf1,    ///< \f$T_\mathrm{F1}\f$ Rate feedback input time constant
      };

      /// Buses for the BPAEB exciter model.
      enum class BpaebBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the BPAEB exciter model.
      enum class BpaebSignalInputs : size_t
      {
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional stabilizer input signal signal ID
      };

      /// Signal outputs for the BPAEB exciter model.
      enum class BpaebSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class BpaebMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        vr,  ///< Voltage-regulator output
        vfe, ///< Exciter field-current feedback
      };

      /// Initial values for the BPAEB exciter model.
      enum class BpaebInitialValues : size_t
      {
        efd,  ///< Field-voltage output
        vs,   ///< Stabilizer input signal
        vref, ///< Voltage-control reference
      };

      /**
       * @brief Model data for BPAEB: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Bpaeb
       */
      template <typename real_type, typename index_type>
      using BpaebData =
          ComponentData<real_type,
                        index_type,
                        BpaebParameters,
                        BpaebBuses,
                        BpaebSignalInputs,
                        BpaebSignalOutputs,
                        BpaebMonitorableVariables,
                        BpaebInitialValues>;

      /// Type of the manifest of the BPAEB data
      using BpaebManifest = ComponentManifest<BpaebParameters,
                                              BpaebBuses,
                                              BpaebSignalInputs,
                                              BpaebSignalOutputs,
                                              BpaebMonitorableVariables,
                                              BpaebInitialValues>;

      /// Units, symbols and descriptions of the BPAEB data
      inline constexpr BpaebManifest BPAEB_MANIFEST{
          .class_name     = "Bpaeb",
          .description    = "BPA type EB Westinghouse brushless excitation-system model before 1967",
          .parameters     = {{
              {BpaebParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {BpaebParameters::Ka, "p.u.", "K_A", "Voltage-regulator gain"},
              {BpaebParameters::Ta, "s", "T_A", "Voltage-regulator time constant"},
              {BpaebParameters::Ta1, "s", "T_\\mathrm{A1}", "Regulator output time constant"},
              {BpaebParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum voltage-regulator output"},
              {BpaebParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum voltage-regulator output"},
              {BpaebParameters::Ke, "p.u.", "K_E", "Exciter field resistance constant"},
              {BpaebParameters::Te, "s", "T_E", "Exciter time constant"},
              {BpaebParameters::E1, "p.u.", "E_1", "First saturation voltage point"},
              {BpaebParameters::SE1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
              {BpaebParameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
              {BpaebParameters::SE2, "p.u.", "S_E(E_2)", "Saturation coefficient at E2"},
              {BpaebParameters::Efdmax, "p.u.", "E_\\mathrm{fd}^{\\max}", "Maximum field voltage"},
              {BpaebParameters::Kf, "p.u.", "K_F", "Rate feedback gain"},
              {BpaebParameters::Tf, "s", "T_F", "Rate feedback time constant"},
              {BpaebParameters::Tf1, "s", "T_\\mathrm{F1}", "Rate feedback input time constant"},
          }},
          .buses          = {{
              {BpaebBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {BpaebSignalInputs::vref, "Voltage-control reference"},
              {BpaebSignalInputs::vs, "Stabilizer input signal"},
          }},
          .outputs        = {{
              {BpaebSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {BpaebMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {BpaebMonitorableVariables::vr, "p.u.", "Voltage-regulator output"},
              {BpaebMonitorableVariables::vfe, "p.u.", "Exciter field-current feedback"},
          }},
          .initial_values = {{
              {BpaebInitialValues::efd, "p.u.", "Field-voltage output"},
              {BpaebInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {BpaebInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(BPAEB_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
