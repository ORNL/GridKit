/**
 * @file Exdc4Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the EXDC4 exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the EXDC4 exciter model.
      enum class Exdc4Parameters : size_t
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

      /// Buses for the EXDC4 exciter model.
      enum class Exdc4Buses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the EXDC4 exciter model.
      enum class Exdc4SignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        vref,  ///< Optional voltage-control reference signal ID
        vs,    ///< Optional stabilizer input signal signal ID
        vuel,  ///< Optional under-excitation limiter input signal ID
        voel,  ///< Optional over-excitation limiter input signal ID
      };

      /// Signal outputs for the EXDC4 exciter model.
      enum class Exdc4SignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Exdc4MonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        vr,  ///< Regulator output
        vrh, ///< Rheostat setting
      };

      /// Initial values for the EXDC4 exciter model.
      enum class Exdc4InitialValues : size_t
      {
        efd,   ///< Field-voltage output
        speed, ///< Machine speed deviation
        vs,    ///< Stabilizer input signal
        vuel,  ///< Under-excitation limiter input
        voel,  ///< Over-excitation limiter input
        vref,  ///< Voltage-control reference
      };

      /**
       * @brief Model data for EXDC4: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Exdc4
       */
      template <typename real_type, typename index_type>
      using Exdc4Data =
          ComponentData<real_type,
                        index_type,
                        Exdc4Parameters,
                        Exdc4Buses,
                        Exdc4SignalInputs,
                        Exdc4SignalOutputs,
                        Exdc4MonitorableVariables,
                        Exdc4InitialValues>;

      /// Type of the manifest of the EXDC4 data
      using Exdc4Manifest = ComponentManifest<Exdc4Parameters,
                                              Exdc4Buses,
                                              Exdc4SignalInputs,
                                              Exdc4SignalOutputs,
                                              Exdc4MonitorableVariables,
                                              Exdc4InitialValues>;

      /// Units, symbols and descriptions of the EXDC4 data
      inline constexpr Exdc4Manifest EXDC4_MANIFEST{
          .class_name     = "Exdc4",
          .description    = "PSLF form of the IEEE type 4 excitation-system model with a noncontinuous regulator",
          .parameters     = {{
              {Exdc4Parameters::Kr, "p.u.", "K_R", "Voltage-error deadband of the rheostat motor"},
              {Exdc4Parameters::Trh, "s", "T_\\mathrm{RH}", "Rheostat travel time per unit output"},
              {Exdc4Parameters::Kv, "p.u.", "K_V", "Voltage-error threshold of the raise and lower contacts"},
              {Exdc4Parameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum regulator output"},
              {Exdc4Parameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum regulator output"},
              {Exdc4Parameters::Te, "s", "T_E", "Exciter time constant"},
              {Exdc4Parameters::Ke, "p.u.", "K_E", "Exciter field resistance constant"},
              {Exdc4Parameters::E1, "p.u.", "E_1", "First saturation voltage point"},
              {Exdc4Parameters::SE1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
              {Exdc4Parameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
              {Exdc4Parameters::SE2, "p.u.", "S_E(E_2)", "Saturation coefficient at E2"},
          }},
          .buses          = {{
              {Exdc4Buses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Exdc4SignalInputs::speed, "Machine speed deviation"},
              {Exdc4SignalInputs::vref, "Voltage-control reference"},
              {Exdc4SignalInputs::vs, "Stabilizer input signal"},
              {Exdc4SignalInputs::vuel, "Under-excitation limiter input"},
              {Exdc4SignalInputs::voel, "Over-excitation limiter input"},
          }},
          .outputs        = {{
              {Exdc4SignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Exdc4MonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Exdc4MonitorableVariables::vr, "p.u.", "Regulator output"},
              {Exdc4MonitorableVariables::vrh, "p.u.", "Rheostat setting"},
          }},
          .initial_values = {{
              {Exdc4InitialValues::efd, "p.u.", "Field-voltage output"},
              {Exdc4InitialValues::speed, "p.u.", "Machine speed deviation"},
              {Exdc4InitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Exdc4InitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {Exdc4InitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {Exdc4InitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(EXDC4_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
