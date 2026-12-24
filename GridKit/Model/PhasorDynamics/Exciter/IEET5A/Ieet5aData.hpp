/**
 * @file Ieet5aData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the IEET5A exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the IEET5A exciter model.
      enum class Ieet5aParameters : size_t
      {
        Ka,     ///< \f$K_A\f$ Voltage-regulator gain
        Trh,    ///< \f$T_\mathrm{RH}\f$ Rheostat time constant
        Kv,     ///< \f$K_V\f$ Voltage-error threshold of the raise and lower contacts
        Vrmax,  ///< \f$V_R^{\max}\f$ Maximum regulator output
        Vrmin,  ///< \f$V_R^{\min}\f$ Minimum regulator output
        Te,     ///< \f$T_E\f$ Exciter time constant
        Ke,     ///< \f$K_E\f$ Exciter field resistance constant
        E1,     ///< \f$E_1\f$ First saturation voltage point
        SE1,    ///< \f$S_E(E_1)\f$ Saturation coefficient at E1
        E2,     ///< \f$E_2\f$ Second saturation voltage point
        SE2,    ///< \f$S_E(E_2)\f$ Saturation coefficient at E2
        Efdmax, ///< \f$E_\mathrm{fd}^{\max}\f$ Maximum field voltage
        Efdmin, ///< \f$E_\mathrm{fd}^{\min}\f$ Minimum field voltage
      };

      /// Buses for the IEET5A exciter model.
      enum class Ieet5aBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the IEET5A exciter model.
      enum class Ieet5aSignalInputs : size_t
      {
        vref, ///< Optional voltage-control reference signal ID
      };

      /// Signal outputs for the IEET5A exciter model.
      enum class Ieet5aSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Ieet5aMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        vr,  ///< Regulator output
        vrh, ///< Rheostat setting
      };

      /// Initial values for the IEET5A exciter model.
      enum class Ieet5aInitialValues : size_t
      {
        efd,  ///< Field-voltage output
        vref, ///< Voltage-control reference
      };

      /**
       * @brief Model data for IEET5A: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Ieet5a
       */
      template <typename real_type, typename index_type>
      using Ieet5aData =
          ComponentData<real_type,
                        index_type,
                        Ieet5aParameters,
                        Ieet5aBuses,
                        Ieet5aSignalInputs,
                        Ieet5aSignalOutputs,
                        Ieet5aMonitorableVariables,
                        Ieet5aInitialValues>;

      /// Type of the manifest of the IEET5A data
      using Ieet5aManifest = ComponentManifest<Ieet5aParameters,
                                               Ieet5aBuses,
                                               Ieet5aSignalInputs,
                                               Ieet5aSignalOutputs,
                                               Ieet5aMonitorableVariables,
                                               Ieet5aInitialValues>;

      /// Units, symbols and descriptions of the IEET5A data
      inline constexpr Ieet5aManifest IEET5A_MANIFEST{
          .class_name     = "Ieet5a",
          .description    = "Modified IEEE type 4 excitation-system model with a proportional rheostat and field-voltage limits",
          .parameters     = {{
              {Ieet5aParameters::Ka, "p.u.", "K_A", "Voltage-regulator gain"},
              {Ieet5aParameters::Trh, "s", "T_\\mathrm{RH}", "Rheostat time constant"},
              {Ieet5aParameters::Kv, "p.u.", "K_V", "Voltage-error threshold of the raise and lower contacts"},
              {Ieet5aParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum regulator output"},
              {Ieet5aParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum regulator output"},
              {Ieet5aParameters::Te, "s", "T_E", "Exciter time constant"},
              {Ieet5aParameters::Ke, "p.u.", "K_E", "Exciter field resistance constant"},
              {Ieet5aParameters::E1, "p.u.", "E_1", "First saturation voltage point"},
              {Ieet5aParameters::SE1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
              {Ieet5aParameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
              {Ieet5aParameters::SE2, "p.u.", "S_E(E_2)", "Saturation coefficient at E2"},
              {Ieet5aParameters::Efdmax, "p.u.", "E_\\mathrm{fd}^{\\max}", "Maximum field voltage"},
              {Ieet5aParameters::Efdmin, "p.u.", "E_\\mathrm{fd}^{\\min}", "Minimum field voltage"},
          }},
          .buses          = {{
              {Ieet5aBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Ieet5aSignalInputs::vref, "Voltage-control reference"},
          }},
          .outputs        = {{
              {Ieet5aSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Ieet5aMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Ieet5aMonitorableVariables::vr, "p.u.", "Regulator output"},
              {Ieet5aMonitorableVariables::vrh, "p.u.", "Rheostat setting"},
          }},
          .initial_values = {{
              {Ieet5aInitialValues::efd, "p.u.", "Field-voltage output"},
              {Ieet5aInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(IEET5A_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
