/**
 * @file Esdc3aData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the ESDC3A exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the ESDC3A exciter model.
      enum class Esdc3aParameters : size_t
      {
        Tr,     ///< \f$T_R\f$ Voltage transducer time constant
        Trh,    ///< \f$T_\mathrm{RH}\f$ Rheostat full-range travel time
        Kv,     ///< \f$K_V\f$ Voltage-error threshold of the raise and lower contacts
        Vrmax,  ///< \f$V_R^{\max}\f$ Maximum regulator output
        Vrmin,  ///< \f$V_R^{\min}\f$ Minimum regulator output
        Te,     ///< \f$T_E\f$ Exciter time constant
        Ke,     ///< \f$K_E\f$ Exciter field resistance constant
        E1,     ///< \f$E_1\f$ First saturation voltage point
        SE1,    ///< \f$S_E(E_1)\f$ Saturation coefficient at E1
        E2,     ///< \f$E_2\f$ Second saturation voltage point
        SE2,    ///< \f$S_E(E_2)\f$ Saturation coefficient at E2
        Spdmlt, ///< \f$s_\mathrm{spd}\f$ Speed-multiplier flag
        exclim, ///< \f$s_\mathrm{lim}\f$ Exciter-voltage lower-limit flag
      };

      /// Buses for the ESDC3A exciter model.
      enum class Esdc3aBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the ESDC3A exciter model.
      enum class Esdc3aSignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        vref,  ///< Optional voltage-control reference signal ID
      };

      /// Signal outputs for the ESDC3A exciter model.
      enum class Esdc3aSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Esdc3aMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        ve,  ///< Exciter voltage
        vr,  ///< Regulator output
        vrh, ///< Rheostat setting
      };

      /// Initial values for the ESDC3A exciter model.
      enum class Esdc3aInitialValues : size_t
      {
        efd,   ///< Field-voltage output
        speed, ///< Machine speed deviation
        vref,  ///< Voltage-control reference
      };

      /**
       * @brief Model data for ESDC3A: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Esdc3a
       */
      template <typename real_type, typename index_type>
      using Esdc3aData =
          ComponentData<real_type,
                        index_type,
                        Esdc3aParameters,
                        Esdc3aBuses,
                        Esdc3aSignalInputs,
                        Esdc3aSignalOutputs,
                        Esdc3aMonitorableVariables,
                        Esdc3aInitialValues>;

      /// Type of the manifest of the ESDC3A data
      using Esdc3aManifest = ComponentManifest<Esdc3aParameters,
                                               Esdc3aBuses,
                                               Esdc3aSignalInputs,
                                               Esdc3aSignalOutputs,
                                               Esdc3aMonitorableVariables,
                                               Esdc3aInitialValues>;

      /// Units, symbols and descriptions of the ESDC3A data
      inline constexpr Esdc3aManifest ESDC3A_MANIFEST{
          .class_name     = "Esdc3a",
          .description    = "IEEE DC3A DC-commutator excitation-system model with a noncontinuous regulator",
          .parameters     = {{
              {Esdc3aParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Esdc3aParameters::Trh, "s", "T_\\mathrm{RH}", "Rheostat full-range travel time"},
              {Esdc3aParameters::Kv, "p.u.", "K_V", "Voltage-error threshold of the raise and lower contacts"},
              {Esdc3aParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum regulator output"},
              {Esdc3aParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum regulator output"},
              {Esdc3aParameters::Te, "s", "T_E", "Exciter time constant"},
              {Esdc3aParameters::Ke, "p.u.", "K_E", "Exciter field resistance constant"},
              {Esdc3aParameters::E1, "p.u.", "E_1", "First saturation voltage point"},
              {Esdc3aParameters::SE1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
              {Esdc3aParameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
              {Esdc3aParameters::SE2, "p.u.", "S_E(E_2)", "Saturation coefficient at E2"},
              {Esdc3aParameters::Spdmlt, "boolean", "s_\\mathrm{spd}", "Speed-multiplier flag"},
              {Esdc3aParameters::exclim, "boolean", "s_\\mathrm{lim}", "Exciter-voltage lower-limit flag"},
          }},
          .buses          = {{
              {Esdc3aBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Esdc3aSignalInputs::speed, "Machine speed deviation"},
              {Esdc3aSignalInputs::vref, "Voltage-control reference"},
          }},
          .outputs        = {{
              {Esdc3aSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Esdc3aMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Esdc3aMonitorableVariables::ve, "p.u.", "Exciter voltage"},
              {Esdc3aMonitorableVariables::vr, "p.u.", "Regulator output"},
              {Esdc3aMonitorableVariables::vrh, "p.u.", "Rheostat setting"},
          }},
          .initial_values = {{
              {Esdc3aInitialValues::efd, "p.u.", "Field-voltage output"},
              {Esdc3aInitialValues::speed, "p.u.", "Machine speed deviation"},
              {Esdc3aInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(ESDC3A_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
