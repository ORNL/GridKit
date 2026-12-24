/**
 * @file Ieeet5Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the IEEET5 exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the IEEET5 exciter model.
      enum class Ieeet5Parameters : size_t
      {
        Trh,   ///< \f$T_\mathrm{RH}\f$ Rheostat integration time constant
        Kv,    ///< \f$K_V\f$ Voltage-error threshold of the raise and lower contacts
        Vrmax, ///< \f$V_R^{\max}\f$ Maximum regulator output
        Vrmin, ///< \f$V_R^{\min}\f$ Minimum regulator output
        Te,    ///< \f$T_E\f$ Exciter time constant
        Ke,    ///< \f$K_E\f$ Exciter field resistance constant
        E1,    ///< \f$E_1\f$ First saturation voltage point
        SE1,   ///< \f$S_E(E_1)\f$ Saturation coefficient at E1
        E2,    ///< \f$E_2\f$ Second saturation voltage point
        SE2,   ///< \f$S_E(E_2)\f$ Saturation coefficient at E2
      };

      /// Buses for the IEEET5 exciter model.
      enum class Ieeet5Buses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the IEEET5 exciter model.
      enum class Ieeet5SignalInputs : size_t
      {
        vref, ///< Optional voltage-control reference signal ID
      };

      /// Signal outputs for the IEEET5 exciter model.
      enum class Ieeet5SignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Ieeet5MonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        vr,  ///< Regulator output
        vrh, ///< Rheostat setting
      };

      /// Initial values for the IEEET5 exciter model.
      enum class Ieeet5InitialValues : size_t
      {
        efd,  ///< Field-voltage output
        vref, ///< Voltage-control reference
      };

      /**
       * @brief Model data for IEEET5: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Ieeet5
       */
      template <typename real_type, typename index_type>
      using Ieeet5Data =
          ComponentData<real_type,
                        index_type,
                        Ieeet5Parameters,
                        Ieeet5Buses,
                        Ieeet5SignalInputs,
                        Ieeet5SignalOutputs,
                        Ieeet5MonitorableVariables,
                        Ieeet5InitialValues>;

      /// Type of the manifest of the IEEET5 data
      using Ieeet5Manifest = ComponentManifest<Ieeet5Parameters,
                                               Ieeet5Buses,
                                               Ieeet5SignalInputs,
                                               Ieeet5SignalOutputs,
                                               Ieeet5MonitorableVariables,
                                               Ieeet5InitialValues>;

      /// Units, symbols and descriptions of the IEEET5 data
      inline constexpr Ieeet5Manifest IEEET5_MANIFEST{
          .class_name     = "Ieeet5",
          .description    = "Modified IEEE type 4 excitation-system model with a continuously driven rheostat",
          .parameters     = {{
              {Ieeet5Parameters::Trh, "s", "T_\\mathrm{RH}", "Rheostat integration time constant"},
              {Ieeet5Parameters::Kv, "p.u.", "K_V", "Voltage-error threshold of the raise and lower contacts"},
              {Ieeet5Parameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum regulator output"},
              {Ieeet5Parameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum regulator output"},
              {Ieeet5Parameters::Te, "s", "T_E", "Exciter time constant"},
              {Ieeet5Parameters::Ke, "p.u.", "K_E", "Exciter field resistance constant"},
              {Ieeet5Parameters::E1, "p.u.", "E_1", "First saturation voltage point"},
              {Ieeet5Parameters::SE1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
              {Ieeet5Parameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
              {Ieeet5Parameters::SE2, "p.u.", "S_E(E_2)", "Saturation coefficient at E2"},
          }},
          .buses          = {{
              {Ieeet5Buses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Ieeet5SignalInputs::vref, "Voltage-control reference"},
          }},
          .outputs        = {{
              {Ieeet5SignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Ieeet5MonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Ieeet5MonitorableVariables::vr, "p.u.", "Regulator output"},
              {Ieeet5MonitorableVariables::vrh, "p.u.", "Rheostat setting"},
          }},
          .initial_values = {{
              {Ieeet5InitialValues::efd, "p.u.", "Field-voltage output"},
              {Ieeet5InitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(IEEET5_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
