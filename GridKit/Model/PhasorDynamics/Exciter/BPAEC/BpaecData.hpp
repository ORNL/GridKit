/**
 * @file BpaecData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the BPAEC exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the BPAEC exciter model.
      enum class BpaecParameters : size_t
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

      /// Buses for the BPAEC exciter model.
      enum class BpaecBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the BPAEC exciter model.
      enum class BpaecSignalInputs : size_t
      {
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional stabilizer input signal signal ID
      };

      /// Signal outputs for the BPAEC exciter model.
      enum class BpaecSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class BpaecMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        vr,  ///< Voltage-regulator output
        vfe, ///< Exciter field-current feedback
      };

      /// Initial values for the BPAEC exciter model.
      enum class BpaecInitialValues : size_t
      {
        efd,  ///< Field-voltage output
        vs,   ///< Stabilizer input signal
        vref, ///< Voltage-control reference
      };

      /**
       * @brief Model data for BPAEC: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Bpaec
       */
      template <typename real_type, typename index_type>
      using BpaecData =
          ComponentData<real_type,
                        index_type,
                        BpaecParameters,
                        BpaecBuses,
                        BpaecSignalInputs,
                        BpaecSignalOutputs,
                        BpaecMonitorableVariables,
                        BpaecInitialValues>;

      /// Type of the manifest of the BPAEC data
      using BpaecManifest = ComponentManifest<BpaecParameters,
                                              BpaecBuses,
                                              BpaecSignalInputs,
                                              BpaecSignalOutputs,
                                              BpaecMonitorableVariables,
                                              BpaecInitialValues>;

      /// Units, symbols and descriptions of the BPAEC data
      inline constexpr BpaecManifest BPAEC_MANIFEST{
          .class_name     = "Bpaec",
          .description    = "BPA type EC Westinghouse brushless excitation-system model since 1966",
          .parameters     = {{
              {BpaecParameters::Ka, "p.u.", "K_A", "Voltage-regulator gain"},
              {BpaecParameters::Ta, "s", "T_A", "Voltage-regulator time constant"},
              {BpaecParameters::Ta1, "s", "T_\\mathrm{A1}", "Regulator output time constant"},
              {BpaecParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum voltage-regulator output"},
              {BpaecParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum voltage-regulator output"},
              {BpaecParameters::Ke, "p.u.", "K_E", "Exciter field resistance constant"},
              {BpaecParameters::Te, "s", "T_E", "Exciter time constant"},
              {BpaecParameters::E1, "p.u.", "E_1", "First saturation voltage point"},
              {BpaecParameters::SE1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
              {BpaecParameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
              {BpaecParameters::SE2, "p.u.", "S_E(E_2)", "Saturation coefficient at E2"},
              {BpaecParameters::Efdmax, "p.u.", "E_\\mathrm{fd}^{\\max}", "Maximum field voltage"},
              {BpaecParameters::Kf, "p.u.", "K_F", "Rate feedback gain"},
              {BpaecParameters::Tf, "s", "T_F", "Rate feedback time constant"},
          }},
          .buses          = {{
              {BpaecBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {BpaecSignalInputs::vref, "Voltage-control reference"},
              {BpaecSignalInputs::vs, "Stabilizer input signal"},
          }},
          .outputs        = {{
              {BpaecSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {BpaecMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {BpaecMonitorableVariables::vr, "p.u.", "Voltage-regulator output"},
              {BpaecMonitorableVariables::vfe, "p.u.", "Exciter field-current feedback"},
          }},
          .initial_values = {{
              {BpaecInitialValues::efd, "p.u.", "Field-voltage output"},
              {BpaecInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {BpaecInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(BPAEC_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
