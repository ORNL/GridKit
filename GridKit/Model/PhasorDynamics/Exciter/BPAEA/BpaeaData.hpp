/**
 * @file BpaeaData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the BPAEA exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the BPAEA exciter model.
      enum class BpaeaParameters : size_t
      {
        Tr,    ///< \f$T_R\f$ Voltage transducer time constant
        Ka,    ///< \f$K_A\f$ Voltage-regulator gain
        Ta,    ///< \f$T_A\f$ Voltage-regulator time constant
        Ta1,   ///< \f$T_\mathrm{A1}\f$ Regulator output time constant
        Vrmax, ///< \f$V_R^{\max}\f$ Maximum voltage-regulator output
        Vrmin, ///< \f$V_R^{\min}\f$ Minimum voltage-regulator output
        Ke,    ///< \f$K_E\f$ Exciter field resistance constant
        Te,    ///< \f$T_E\f$ Exciter time constant
        E1,    ///< \f$E_1\f$ First saturation voltage point
        SE1,   ///< \f$S_E(E_1)\f$ Saturation coefficient at E1
        E2,    ///< \f$E_2\f$ Second saturation voltage point
        SE2,   ///< \f$S_E(E_2)\f$ Saturation coefficient at E2
        Kf,    ///< \f$K_F\f$ Rate feedback gain
        Tf,    ///< \f$T_F\f$ Rate feedback time constant
      };

      /// Buses for the BPAEA exciter model.
      enum class BpaeaBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the BPAEA exciter model.
      enum class BpaeaSignalInputs : size_t
      {
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional stabilizer input signal signal ID
      };

      /// Signal outputs for the BPAEA exciter model.
      enum class BpaeaSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class BpaeaMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        vr,  ///< Voltage-regulator output
        vfe, ///< Exciter field-current feedback
      };

      /// Initial values for the BPAEA exciter model.
      enum class BpaeaInitialValues : size_t
      {
        efd,  ///< Field-voltage output
        vs,   ///< Stabilizer input signal
        vref, ///< Voltage-control reference
      };

      /**
       * @brief Model data for BPAEA: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Bpaea
       */
      template <typename real_type, typename index_type>
      using BpaeaData =
          ComponentData<real_type,
                        index_type,
                        BpaeaParameters,
                        BpaeaBuses,
                        BpaeaSignalInputs,
                        BpaeaSignalOutputs,
                        BpaeaMonitorableVariables,
                        BpaeaInitialValues>;

      /// Type of the manifest of the BPAEA data
      using BpaeaManifest = ComponentManifest<BpaeaParameters,
                                              BpaeaBuses,
                                              BpaeaSignalInputs,
                                              BpaeaSignalOutputs,
                                              BpaeaMonitorableVariables,
                                              BpaeaInitialValues>;

      /// Units, symbols and descriptions of the BPAEA data
      inline constexpr BpaeaManifest BPAEA_MANIFEST{
          .class_name     = "Bpaea",
          .description    = "BPA type EA continuously acting DC rotating excitation-system model",
          .parameters     = {{
              {BpaeaParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {BpaeaParameters::Ka, "p.u.", "K_A", "Voltage-regulator gain"},
              {BpaeaParameters::Ta, "s", "T_A", "Voltage-regulator time constant"},
              {BpaeaParameters::Ta1, "s", "T_\\mathrm{A1}", "Regulator output time constant"},
              {BpaeaParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum voltage-regulator output"},
              {BpaeaParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum voltage-regulator output"},
              {BpaeaParameters::Ke, "p.u.", "K_E", "Exciter field resistance constant"},
              {BpaeaParameters::Te, "s", "T_E", "Exciter time constant"},
              {BpaeaParameters::E1, "p.u.", "E_1", "First saturation voltage point"},
              {BpaeaParameters::SE1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
              {BpaeaParameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
              {BpaeaParameters::SE2, "p.u.", "S_E(E_2)", "Saturation coefficient at E2"},
              {BpaeaParameters::Kf, "p.u.", "K_F", "Rate feedback gain"},
              {BpaeaParameters::Tf, "s", "T_F", "Rate feedback time constant"},
          }},
          .buses          = {{
              {BpaeaBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {BpaeaSignalInputs::vref, "Voltage-control reference"},
              {BpaeaSignalInputs::vs, "Stabilizer input signal"},
          }},
          .outputs        = {{
              {BpaeaSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {BpaeaMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {BpaeaMonitorableVariables::vr, "p.u.", "Voltage-regulator output"},
              {BpaeaMonitorableVariables::vfe, "p.u.", "Exciter field-current feedback"},
          }},
          .initial_values = {{
              {BpaeaInitialValues::efd, "p.u.", "Field-voltage output"},
              {BpaeaInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {BpaeaInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(BPAEA_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
