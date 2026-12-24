/**
 * @file Ieeex4Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the IEEEX4 exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the IEEEX4 exciter model.
      enum class Ieeex4Parameters : size_t
      {
        Tr,    ///< \f$T_R\f$ Voltage transducer time constant
        Trh,   ///< \f$T_\mathrm{RH}\f$ Rheostat full-range travel time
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

      /// Buses for the IEEEX4 exciter model.
      enum class Ieeex4Buses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the IEEEX4 exciter model.
      enum class Ieeex4SignalInputs : size_t
      {
        vref, ///< Optional voltage-control reference signal ID
      };

      /// Signal outputs for the IEEEX4 exciter model.
      enum class Ieeex4SignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Ieeex4MonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        vr,  ///< Regulator output
        vrh, ///< Rheostat setting
      };

      /// Initial values for the IEEEX4 exciter model.
      enum class Ieeex4InitialValues : size_t
      {
        efd,  ///< Field-voltage output
        vref, ///< Voltage-control reference
      };

      /**
       * @brief Model data for IEEEX4: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Ieeex4
       */
      template <typename real_type, typename index_type>
      using Ieeex4Data =
          ComponentData<real_type,
                        index_type,
                        Ieeex4Parameters,
                        Ieeex4Buses,
                        Ieeex4SignalInputs,
                        Ieeex4SignalOutputs,
                        Ieeex4MonitorableVariables,
                        Ieeex4InitialValues>;

      /// Type of the manifest of the IEEEX4 data
      using Ieeex4Manifest = ComponentManifest<Ieeex4Parameters,
                                               Ieeex4Buses,
                                               Ieeex4SignalInputs,
                                               Ieeex4SignalOutputs,
                                               Ieeex4MonitorableVariables,
                                               Ieeex4InitialValues>;

      /// Units, symbols and descriptions of the IEEEX4 data
      inline constexpr Ieeex4Manifest IEEEX4_MANIFEST{
          .class_name     = "Ieeex4",
          .description    = "IEEE type 4 excitation-system model with a transducer lag and a noncontinuous regulator",
          .parameters     = {{
              {Ieeex4Parameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Ieeex4Parameters::Trh, "s", "T_\\mathrm{RH}", "Rheostat full-range travel time"},
              {Ieeex4Parameters::Kv, "p.u.", "K_V", "Voltage-error threshold of the raise and lower contacts"},
              {Ieeex4Parameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum regulator output"},
              {Ieeex4Parameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum regulator output"},
              {Ieeex4Parameters::Te, "s", "T_E", "Exciter time constant"},
              {Ieeex4Parameters::Ke, "p.u.", "K_E", "Exciter field resistance constant"},
              {Ieeex4Parameters::E1, "p.u.", "E_1", "First saturation voltage point"},
              {Ieeex4Parameters::SE1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
              {Ieeex4Parameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
              {Ieeex4Parameters::SE2, "p.u.", "S_E(E_2)", "Saturation coefficient at E2"},
          }},
          .buses          = {{
              {Ieeex4Buses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Ieeex4SignalInputs::vref, "Voltage-control reference"},
          }},
          .outputs        = {{
              {Ieeex4SignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Ieeex4MonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Ieeex4MonitorableVariables::vr, "p.u.", "Regulator output"},
              {Ieeex4MonitorableVariables::vrh, "p.u.", "Rheostat setting"},
          }},
          .initial_values = {{
              {Ieeex4InitialValues::efd, "p.u.", "Field-voltage output"},
              {Ieeex4InitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(IEEEX4_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
