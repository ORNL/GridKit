/**
 * @file BpaefData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the BPAEF exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the BPAEF exciter model.
      enum class BpaefParameters : size_t
      {
        Ka,     ///< \f$K_A\f$ Voltage-regulator integral gain
        Ta,     ///< \f$T_A\f$ Voltage-regulator numerator time constant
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

      /// Buses for the BPAEF exciter model.
      enum class BpaefBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the BPAEF exciter model.
      enum class BpaefSignalInputs : size_t
      {
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional stabilizer input signal signal ID
      };

      /// Signal outputs for the BPAEF exciter model.
      enum class BpaefSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class BpaefMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        vr,  ///< Voltage-regulator output
        vfe, ///< Exciter field-current feedback
      };

      /// Initial values for the BPAEF exciter model.
      enum class BpaefInitialValues : size_t
      {
        efd,  ///< Field-voltage output
        vs,   ///< Stabilizer input signal
        vref, ///< Voltage-control reference
      };

      /**
       * @brief Model data for BPAEF: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Bpaef
       */
      template <typename real_type, typename index_type>
      using BpaefData =
          ComponentData<real_type,
                        index_type,
                        BpaefParameters,
                        BpaefBuses,
                        BpaefSignalInputs,
                        BpaefSignalOutputs,
                        BpaefMonitorableVariables,
                        BpaefInitialValues>;

      /// Type of the manifest of the BPAEF data
      using BpaefManifest = ComponentManifest<BpaefParameters,
                                              BpaefBuses,
                                              BpaefSignalInputs,
                                              BpaefSignalOutputs,
                                              BpaefMonitorableVariables,
                                              BpaefInitialValues>;

      /// Units, symbols and descriptions of the BPAEF data
      inline constexpr BpaefManifest BPAEF_MANIFEST{
          .class_name     = "Bpaef",
          .description    = "BPA type EF Westinghouse continuously acting brushless rotating alternator excitation-system model",
          .parameters     = {{
              {BpaefParameters::Ka, "p.u./s", "K_A", "Voltage-regulator integral gain"},
              {BpaefParameters::Ta, "s", "T_A", "Voltage-regulator numerator time constant"},
              {BpaefParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum voltage-regulator output"},
              {BpaefParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum voltage-regulator output"},
              {BpaefParameters::Ke, "p.u.", "K_E", "Exciter field resistance constant"},
              {BpaefParameters::Te, "s", "T_E", "Exciter time constant"},
              {BpaefParameters::E1, "p.u.", "E_1", "First saturation voltage point"},
              {BpaefParameters::SE1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
              {BpaefParameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
              {BpaefParameters::SE2, "p.u.", "S_E(E_2)", "Saturation coefficient at E2"},
              {BpaefParameters::Efdmax, "p.u.", "E_\\mathrm{fd}^{\\max}", "Maximum field voltage"},
              {BpaefParameters::Kf, "p.u.", "K_F", "Rate feedback gain"},
              {BpaefParameters::Tf, "s", "T_F", "Rate feedback time constant"},
          }},
          .buses          = {{
              {BpaefBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {BpaefSignalInputs::vref, "Voltage-control reference"},
              {BpaefSignalInputs::vs, "Stabilizer input signal"},
          }},
          .outputs        = {{
              {BpaefSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {BpaefMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {BpaefMonitorableVariables::vr, "p.u.", "Voltage-regulator output"},
              {BpaefMonitorableVariables::vfe, "p.u.", "Exciter field-current feedback"},
          }},
          .initial_values = {{
              {BpaefInitialValues::efd, "p.u.", "Field-voltage output"},
              {BpaefInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {BpaefInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(BPAEF_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
