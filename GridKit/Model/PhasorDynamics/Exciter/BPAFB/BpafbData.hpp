/**
 * @file BpafbData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the BPAFB exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the BPAFB exciter model.
      enum class BpafbParameters : size_t
      {
        mva,   ///< \f$S^\mathrm{rate}\f$ Machine power base
        Rc,    ///< \f$R_C\f$ Load compensation resistance
        Xc,    ///< \f$X_C\f$ Load compensation reactance
        Tr,    ///< \f$T_R\f$ Voltage transducer time constant
        Tb,    ///< \f$T_B\f$ Lead-lag denominator time constant
        Tc,    ///< \f$T_C\f$ Lead-lag numerator time constant
        Ka,    ///< \f$K_A\f$ Voltage-regulator gain
        Ta,    ///< \f$T_A\f$ Voltage-regulator time constant
        Vrmax, ///< \f$V_R^{\max}\f$ Maximum voltage-regulator output at rated terminal voltage
        Vrmin, ///< \f$V_R^{\min}\f$ Minimum voltage-regulator output at rated terminal voltage
        Ke,    ///< \f$K_E\f$ Exciter field resistance constant
        Te,    ///< \f$T_E\f$ Exciter time constant
        E1,    ///< \f$E_1\f$ First saturation voltage point
        SE1,   ///< \f$S_E(E_1)\f$ Saturation coefficient at E1
        E2,    ///< \f$E_2\f$ Second saturation voltage point
        SE2,   ///< \f$S_E(E_2)\f$ Saturation coefficient at E2
        Kf,    ///< \f$K_F\f$ Rate feedback gain
        Tf,    ///< \f$T_F\f$ Rate feedback time constant
      };

      /// Buses for the BPAFB exciter model.
      enum class BpafbBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the BPAFB exciter model.
      enum class BpafbSignalInputs : size_t
      {
        ir,   ///< Optional machine terminal current, real component signal ID
        ii,   ///< Optional machine terminal current, imaginary component signal ID
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional stabilizer input signal signal ID
      };

      /// Signal outputs for the BPAFB exciter model.
      enum class BpafbSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class BpafbMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        vr,  ///< Voltage-regulator output
        vfe, ///< Exciter field-current feedback
      };

      /// Initial values for the BPAFB exciter model.
      enum class BpafbInitialValues : size_t
      {
        efd,  ///< Field-voltage output
        ir,   ///< Machine terminal current, real component
        ii,   ///< Machine terminal current, imaginary component
        vs,   ///< Stabilizer input signal
        vref, ///< Voltage-control reference
      };

      /**
       * @brief Model data for BPAFB: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Bpafb
       */
      template <typename real_type, typename index_type>
      using BpafbData =
          ComponentData<real_type,
                        index_type,
                        BpafbParameters,
                        BpafbBuses,
                        BpafbSignalInputs,
                        BpafbSignalOutputs,
                        BpafbMonitorableVariables,
                        BpafbInitialValues>;

      /// Type of the manifest of the BPAFB data
      using BpafbManifest = ComponentManifest<BpafbParameters,
                                              BpafbBuses,
                                              BpafbSignalInputs,
                                              BpafbSignalOutputs,
                                              BpafbMonitorableVariables,
                                              BpafbInitialValues>;

      /// Units, symbols and descriptions of the BPAFB data
      inline constexpr BpafbManifest BPAFB_MANIFEST{
          .class_name     = "Bpafb",
          .description    = "BPA type FB WSCC type B (DC2) excitation-system model",
          .parameters     = {{
              {BpafbParameters::mva, "MVA", "S^\\mathrm{rate}", "Machine power base"},
              {BpafbParameters::Rc, "p.u.", "R_C", "Load compensation resistance"},
              {BpafbParameters::Xc, "p.u.", "X_C", "Load compensation reactance"},
              {BpafbParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {BpafbParameters::Tb, "s", "T_B", "Lead-lag denominator time constant"},
              {BpafbParameters::Tc, "s", "T_C", "Lead-lag numerator time constant"},
              {BpafbParameters::Ka, "p.u.", "K_A", "Voltage-regulator gain"},
              {BpafbParameters::Ta, "s", "T_A", "Voltage-regulator time constant"},
              {BpafbParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum voltage-regulator output at rated terminal voltage"},
              {BpafbParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum voltage-regulator output at rated terminal voltage"},
              {BpafbParameters::Ke, "p.u.", "K_E", "Exciter field resistance constant"},
              {BpafbParameters::Te, "s", "T_E", "Exciter time constant"},
              {BpafbParameters::E1, "p.u.", "E_1", "First saturation voltage point"},
              {BpafbParameters::SE1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
              {BpafbParameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
              {BpafbParameters::SE2, "p.u.", "S_E(E_2)", "Saturation coefficient at E2"},
              {BpafbParameters::Kf, "p.u.", "K_F", "Rate feedback gain"},
              {BpafbParameters::Tf, "s", "T_F", "Rate feedback time constant"},
          }},
          .buses          = {{
              {BpafbBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {BpafbSignalInputs::ir, "Machine terminal current, real component, system base"},
              {BpafbSignalInputs::ii, "Machine terminal current, imaginary component, system base"},
              {BpafbSignalInputs::vref, "Voltage-control reference"},
              {BpafbSignalInputs::vs, "Stabilizer input signal"},
          }},
          .outputs        = {{
              {BpafbSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {BpafbMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {BpafbMonitorableVariables::vr, "p.u.", "Voltage-regulator output"},
              {BpafbMonitorableVariables::vfe, "p.u.", "Exciter field-current feedback"},
          }},
          .initial_values = {{
              {BpafbInitialValues::efd, "p.u.", "Field-voltage output"},
              {BpafbInitialValues::ir, "p.u.", "Machine terminal current, real component"},
              {BpafbInitialValues::ii, "p.u.", "Machine terminal current, imaginary component"},
              {BpafbInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {BpafbInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(BPAFB_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
