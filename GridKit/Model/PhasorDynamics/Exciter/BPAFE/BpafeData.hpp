/**
 * @file BpafeData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the BPAFE exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the BPAFE exciter model.
      enum class BpafeParameters : size_t
      {
        mva,   ///< \f$S^\mathrm{rate}\f$ Machine power base
        Rc,    ///< \f$R_C\f$ Load compensation resistance
        Xc,    ///< \f$X_C\f$ Load compensation reactance
        Tr,    ///< \f$T_R\f$ Voltage transducer time constant
        Kv,    ///< \f$K_V\f$ Voltage-error threshold of the raise and lower contacts
        Trh,   ///< \f$T_\mathrm{RH}\f$ Rheostat full-range travel time
        Vrmax, ///< \f$V_R^{\max}\f$ Maximum regulator output
        Vrmin, ///< \f$V_R^{\min}\f$ Minimum regulator output
        Te,    ///< \f$T_E\f$ Exciter time constant
        Ke,    ///< \f$K_E\f$ Exciter field resistance constant
        E1,    ///< \f$E_1\f$ First saturation voltage point
        SE1,   ///< \f$S_E(E_1)\f$ Saturation coefficient at E1
        E2,    ///< \f$E_2\f$ Second saturation voltage point
        SE2,   ///< \f$S_E(E_2)\f$ Saturation coefficient at E2
      };

      /// Buses for the BPAFE exciter model.
      enum class BpafeBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the BPAFE exciter model.
      enum class BpafeSignalInputs : size_t
      {
        ir,   ///< Optional machine terminal current, real component signal ID
        ii,   ///< Optional machine terminal current, imaginary component signal ID
        vref, ///< Optional voltage-control reference signal ID
      };

      /// Signal outputs for the BPAFE exciter model.
      enum class BpafeSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class BpafeMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        vr,  ///< Regulator output
        vrh, ///< Rheostat setting
      };

      /// Initial values for the BPAFE exciter model.
      enum class BpafeInitialValues : size_t
      {
        efd,  ///< Field-voltage output
        ir,   ///< Machine terminal current, real component
        ii,   ///< Machine terminal current, imaginary component
        vref, ///< Voltage-control reference
      };

      /**
       * @brief Model data for BPAFE: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Bpafe
       */
      template <typename real_type, typename index_type>
      using BpafeData =
          ComponentData<real_type,
                        index_type,
                        BpafeParameters,
                        BpafeBuses,
                        BpafeSignalInputs,
                        BpafeSignalOutputs,
                        BpafeMonitorableVariables,
                        BpafeInitialValues>;

      /// Type of the manifest of the BPAFE data
      using BpafeManifest = ComponentManifest<BpafeParameters,
                                              BpafeBuses,
                                              BpafeSignalInputs,
                                              BpafeSignalOutputs,
                                              BpafeMonitorableVariables,
                                              BpafeInitialValues>;

      /// Units, symbols and descriptions of the BPAFE data
      inline constexpr BpafeManifest BPAFE_MANIFEST{
          .class_name     = "Bpafe",
          .description    = "BPA type FE WSCC type E (DC3) excitation-system model",
          .parameters     = {{
              {BpafeParameters::mva, "MVA", "S^\\mathrm{rate}", "Machine power base"},
              {BpafeParameters::Rc, "p.u.", "R_C", "Load compensation resistance"},
              {BpafeParameters::Xc, "p.u.", "X_C", "Load compensation reactance"},
              {BpafeParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {BpafeParameters::Kv, "p.u.", "K_V", "Voltage-error threshold of the raise and lower contacts"},
              {BpafeParameters::Trh, "s", "T_\\mathrm{RH}", "Rheostat full-range travel time"},
              {BpafeParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum regulator output"},
              {BpafeParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum regulator output"},
              {BpafeParameters::Te, "s", "T_E", "Exciter time constant"},
              {BpafeParameters::Ke, "p.u.", "K_E", "Exciter field resistance constant"},
              {BpafeParameters::E1, "p.u.", "E_1", "First saturation voltage point"},
              {BpafeParameters::SE1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
              {BpafeParameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
              {BpafeParameters::SE2, "p.u.", "S_E(E_2)", "Saturation coefficient at E2"},
          }},
          .buses          = {{
              {BpafeBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {BpafeSignalInputs::ir, "Machine terminal current, real component, system base"},
              {BpafeSignalInputs::ii, "Machine terminal current, imaginary component, system base"},
              {BpafeSignalInputs::vref, "Voltage-control reference"},
          }},
          .outputs        = {{
              {BpafeSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {BpafeMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {BpafeMonitorableVariables::vr, "p.u.", "Regulator output"},
              {BpafeMonitorableVariables::vrh, "p.u.", "Rheostat setting"},
          }},
          .initial_values = {{
              {BpafeInitialValues::efd, "p.u.", "Field-voltage output"},
              {BpafeInitialValues::ir, "p.u.", "Machine terminal current, real component"},
              {BpafeInitialValues::ii, "p.u.", "Machine terminal current, imaginary component"},
              {BpafeInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(BPAFE_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
