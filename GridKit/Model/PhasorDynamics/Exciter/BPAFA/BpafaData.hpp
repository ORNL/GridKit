/**
 * @file BpafaData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the BPAFA exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the BPAFA exciter model.
      enum class BpafaParameters : size_t
      {
        mva,   ///< \f$S^\mathrm{rate}\f$ Machine power base
        Rc,    ///< \f$R_C\f$ Load compensation resistance
        Xc,    ///< \f$X_C\f$ Load compensation reactance
        Tr,    ///< \f$T_R\f$ Voltage transducer time constant
        Tb,    ///< \f$T_B\f$ Lead-lag denominator time constant
        Tc,    ///< \f$T_C\f$ Lead-lag numerator time constant
        Ka,    ///< \f$K_A\f$ Voltage-regulator gain
        Ta,    ///< \f$T_A\f$ Voltage-regulator time constant
        Vrmax, ///< \f$V_R^{\max}\f$ Maximum voltage-regulator output
        Vrmin, ///< \f$V_R^{\min}\f$ Minimum voltage-regulator output
        Ke,    ///< \f$K_E\f$ Exciter field resistance constant
        Te,    ///< \f$T_E\f$ Exciter time constant
        E1,    ///< \f$E_1\f$ First saturation voltage point
        SE1,   ///< \f$S_E(E_1)\f$ Saturation coefficient at E1
        E2,    ///< \f$E_2\f$ Second saturation voltage point
        SE2,   ///< \f$S_E(E_2)\f$ Saturation coefficient at E2
        Kf,    ///< \f$K_F\f$ Rate feedback gain
        Tf,    ///< \f$T_F\f$ Rate feedback time constant
      };

      /// Buses for the BPAFA exciter model.
      enum class BpafaBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the BPAFA exciter model.
      enum class BpafaSignalInputs : size_t
      {
        ir,   ///< Optional machine terminal current, real component signal ID
        ii,   ///< Optional machine terminal current, imaginary component signal ID
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional stabilizer input signal signal ID
      };

      /// Signal outputs for the BPAFA exciter model.
      enum class BpafaSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class BpafaMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        vr,  ///< Voltage-regulator output
        vfe, ///< Exciter field-current feedback
      };

      /// Initial values for the BPAFA exciter model.
      enum class BpafaInitialValues : size_t
      {
        efd,  ///< Field-voltage output
        ir,   ///< Machine terminal current, real component
        ii,   ///< Machine terminal current, imaginary component
        vs,   ///< Stabilizer input signal
        vref, ///< Voltage-control reference
      };

      /**
       * @brief Model data for BPAFA: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Bpafa
       */
      template <typename real_type, typename index_type>
      using BpafaData =
          ComponentData<real_type,
                        index_type,
                        BpafaParameters,
                        BpafaBuses,
                        BpafaSignalInputs,
                        BpafaSignalOutputs,
                        BpafaMonitorableVariables,
                        BpafaInitialValues>;

      /// Type of the manifest of the BPAFA data
      using BpafaManifest = ComponentManifest<BpafaParameters,
                                              BpafaBuses,
                                              BpafaSignalInputs,
                                              BpafaSignalOutputs,
                                              BpafaMonitorableVariables,
                                              BpafaInitialValues>;

      /// Units, symbols and descriptions of the BPAFA data
      inline constexpr BpafaManifest BPAFA_MANIFEST{
          .class_name     = "Bpafa",
          .description    = "BPA type FA WSCC type A (DC1) excitation-system model",
          .parameters     = {{
              {BpafaParameters::mva, "MVA", "S^\\mathrm{rate}", "Machine power base"},
              {BpafaParameters::Rc, "p.u.", "R_C", "Load compensation resistance"},
              {BpafaParameters::Xc, "p.u.", "X_C", "Load compensation reactance"},
              {BpafaParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {BpafaParameters::Tb, "s", "T_B", "Lead-lag denominator time constant"},
              {BpafaParameters::Tc, "s", "T_C", "Lead-lag numerator time constant"},
              {BpafaParameters::Ka, "p.u.", "K_A", "Voltage-regulator gain"},
              {BpafaParameters::Ta, "s", "T_A", "Voltage-regulator time constant"},
              {BpafaParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum voltage-regulator output"},
              {BpafaParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum voltage-regulator output"},
              {BpafaParameters::Ke, "p.u.", "K_E", "Exciter field resistance constant"},
              {BpafaParameters::Te, "s", "T_E", "Exciter time constant"},
              {BpafaParameters::E1, "p.u.", "E_1", "First saturation voltage point"},
              {BpafaParameters::SE1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
              {BpafaParameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
              {BpafaParameters::SE2, "p.u.", "S_E(E_2)", "Saturation coefficient at E2"},
              {BpafaParameters::Kf, "p.u.", "K_F", "Rate feedback gain"},
              {BpafaParameters::Tf, "s", "T_F", "Rate feedback time constant"},
          }},
          .buses          = {{
              {BpafaBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {BpafaSignalInputs::ir, "Machine terminal current, real component, system base"},
              {BpafaSignalInputs::ii, "Machine terminal current, imaginary component, system base"},
              {BpafaSignalInputs::vref, "Voltage-control reference"},
              {BpafaSignalInputs::vs, "Stabilizer input signal"},
          }},
          .outputs        = {{
              {BpafaSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {BpafaMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {BpafaMonitorableVariables::vr, "p.u.", "Voltage-regulator output"},
              {BpafaMonitorableVariables::vfe, "p.u.", "Exciter field-current feedback"},
          }},
          .initial_values = {{
              {BpafaInitialValues::efd, "p.u.", "Field-voltage output"},
              {BpafaInitialValues::ir, "p.u.", "Machine terminal current, real component"},
              {BpafaInitialValues::ii, "p.u.", "Machine terminal current, imaginary component"},
              {BpafaInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {BpafaInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(BPAFA_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
