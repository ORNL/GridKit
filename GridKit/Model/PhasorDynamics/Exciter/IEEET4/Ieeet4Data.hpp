/**
 * @file Ieeet4Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the IEEET4 exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the IEEET4 exciter model.
      enum class Ieeet4Parameters : size_t
      {
        Kr,    ///< \f$K_R\f$ Voltage-error deadband of the rheostat motor
        Trh,   ///< \f$T_\mathrm{RH}\f$ Rheostat travel time per unit output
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

      /// Buses for the IEEET4 exciter model.
      enum class Ieeet4Buses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the IEEET4 exciter model.
      enum class Ieeet4SignalInputs : size_t
      {
        vref, ///< Optional voltage-control reference signal ID
      };

      /// Signal outputs for the IEEET4 exciter model.
      enum class Ieeet4SignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Ieeet4MonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        vr,  ///< Regulator output
        vrh, ///< Rheostat setting
      };

      /// Initial values for the IEEET4 exciter model.
      enum class Ieeet4InitialValues : size_t
      {
        efd,  ///< Field-voltage output
        vref, ///< Voltage-control reference
      };

      /**
       * @brief Model data for IEEET4: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Ieeet4
       */
      template <typename real_type, typename index_type>
      using Ieeet4Data =
          ComponentData<real_type,
                        index_type,
                        Ieeet4Parameters,
                        Ieeet4Buses,
                        Ieeet4SignalInputs,
                        Ieeet4SignalOutputs,
                        Ieeet4MonitorableVariables,
                        Ieeet4InitialValues>;

      /// Type of the manifest of the IEEET4 data
      using Ieeet4Manifest = ComponentManifest<Ieeet4Parameters,
                                               Ieeet4Buses,
                                               Ieeet4SignalInputs,
                                               Ieeet4SignalOutputs,
                                               Ieeet4MonitorableVariables,
                                               Ieeet4InitialValues>;

      /// Units, symbols and descriptions of the IEEET4 data
      inline constexpr Ieeet4Manifest IEEET4_MANIFEST{
          .class_name     = "Ieeet4",
          .description    = "IEEE type 4 excitation-system model with a noncontinuous regulator",
          .parameters     = {{
              {Ieeet4Parameters::Kr, "p.u.", "K_R", "Voltage-error deadband of the rheostat motor"},
              {Ieeet4Parameters::Trh, "s", "T_\\mathrm{RH}", "Rheostat travel time per unit output"},
              {Ieeet4Parameters::Kv, "p.u.", "K_V", "Voltage-error threshold of the raise and lower contacts"},
              {Ieeet4Parameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum regulator output"},
              {Ieeet4Parameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum regulator output"},
              {Ieeet4Parameters::Te, "s", "T_E", "Exciter time constant"},
              {Ieeet4Parameters::Ke, "p.u.", "K_E", "Exciter field resistance constant"},
              {Ieeet4Parameters::E1, "p.u.", "E_1", "First saturation voltage point"},
              {Ieeet4Parameters::SE1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
              {Ieeet4Parameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
              {Ieeet4Parameters::SE2, "p.u.", "S_E(E_2)", "Saturation coefficient at E2"},
          }},
          .buses          = {{
              {Ieeet4Buses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Ieeet4SignalInputs::vref, "Voltage-control reference"},
          }},
          .outputs        = {{
              {Ieeet4SignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Ieeet4MonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Ieeet4MonitorableVariables::vr, "p.u.", "Regulator output"},
              {Ieeet4MonitorableVariables::vrh, "p.u.", "Rheostat setting"},
          }},
          .initial_values = {{
              {Ieeet4InitialValues::efd, "p.u.", "Field-voltage output"},
              {Ieeet4InitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(IEEET4_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
