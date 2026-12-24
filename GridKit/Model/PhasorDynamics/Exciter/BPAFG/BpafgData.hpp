/**
 * @file BpafgData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the BPAFG exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the BPAFG exciter model.
      enum class BpafgParameters : size_t
      {
        mva,   ///< \f$S^\mathrm{rate}\f$ Machine power base
        Rc,    ///< \f$R_C\f$ Load compensation resistance
        Xc,    ///< \f$X_C\f$ Load compensation reactance
        Tr,    ///< \f$T_R\f$ Voltage transducer time constant
        ViMax, ///< \f$V_I^{\max}\f$ Maximum voltage error
        ViMin, ///< \f$V_I^{\min}\f$ Minimum voltage error
        Tb,    ///< \f$T_B\f$ Lead-lag denominator time constant
        Tc,    ///< \f$T_C\f$ Lead-lag numerator time constant
        Ka,    ///< \f$K_A\f$ Voltage-regulator gain
        Ta,    ///< \f$T_A\f$ Voltage-regulator time constant
        Vrmax, ///< \f$V_R^{\max}\f$ Maximum field voltage at zero field current
        Vrmin, ///< \f$V_R^{\min}\f$ Minimum field voltage at zero field current
        Kc,    ///< \f$K_C\f$ Rectifier loading factor
      };

      /// Buses for the BPAFG exciter model.
      enum class BpafgBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the BPAFG exciter model.
      enum class BpafgSignalInputs : size_t
      {
        ir,   ///< Optional machine terminal current, real component signal ID
        ii,   ///< Optional machine terminal current, imaginary component signal ID
        ifd,  ///< Optional machine field current signal ID
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional stabilizer input signal signal ID
      };

      /// Signal outputs for the BPAFG exciter model.
      enum class BpafgSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class BpafgMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        vr,  ///< Voltage-regulator output
        vi,  ///< Limited voltage error
      };

      /// Initial values for the BPAFG exciter model.
      enum class BpafgInitialValues : size_t
      {
        efd,  ///< Field-voltage output
        ir,   ///< Machine terminal current, real component
        ii,   ///< Machine terminal current, imaginary component
        ifd,  ///< Machine field current
        vs,   ///< Stabilizer input signal
        vref, ///< Voltage-control reference
      };

      /**
       * @brief Model data for BPAFG: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Bpafg
       */
      template <typename real_type, typename index_type>
      using BpafgData =
          ComponentData<real_type,
                        index_type,
                        BpafgParameters,
                        BpafgBuses,
                        BpafgSignalInputs,
                        BpafgSignalOutputs,
                        BpafgMonitorableVariables,
                        BpafgInitialValues>;

      /// Type of the manifest of the BPAFG data
      using BpafgManifest = ComponentManifest<BpafgParameters,
                                              BpafgBuses,
                                              BpafgSignalInputs,
                                              BpafgSignalOutputs,
                                              BpafgMonitorableVariables,
                                              BpafgInitialValues>;

      /// Units, symbols and descriptions of the BPAFG data
      inline constexpr BpafgManifest BPAFG_MANIFEST{
          .class_name     = "Bpafg",
          .description    = "BPA type FG WSCC type G (AC4) excitation-system model",
          .parameters     = {{
              {BpafgParameters::mva, "MVA", "S^\\mathrm{rate}", "Machine power base"},
              {BpafgParameters::Rc, "p.u.", "R_C", "Load compensation resistance"},
              {BpafgParameters::Xc, "p.u.", "X_C", "Load compensation reactance"},
              {BpafgParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {BpafgParameters::ViMax, "p.u.", "V_I^{\\max}", "Maximum voltage error"},
              {BpafgParameters::ViMin, "p.u.", "V_I^{\\min}", "Minimum voltage error"},
              {BpafgParameters::Tb, "s", "T_B", "Lead-lag denominator time constant"},
              {BpafgParameters::Tc, "s", "T_C", "Lead-lag numerator time constant"},
              {BpafgParameters::Ka, "p.u.", "K_A", "Voltage-regulator gain"},
              {BpafgParameters::Ta, "s", "T_A", "Voltage-regulator time constant"},
              {BpafgParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum field voltage at zero field current"},
              {BpafgParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum field voltage at zero field current"},
              {BpafgParameters::Kc, "p.u.", "K_C", "Rectifier loading factor"},
          }},
          .buses          = {{
              {BpafgBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {BpafgSignalInputs::ir, "Machine terminal current, real component, system base"},
              {BpafgSignalInputs::ii, "Machine terminal current, imaginary component, system base"},
              {BpafgSignalInputs::ifd, "Machine field current"},
              {BpafgSignalInputs::vref, "Voltage-control reference"},
              {BpafgSignalInputs::vs, "Stabilizer input signal"},
          }},
          .outputs        = {{
              {BpafgSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {BpafgMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {BpafgMonitorableVariables::vr, "p.u.", "Voltage-regulator output"},
              {BpafgMonitorableVariables::vi, "p.u.", "Limited voltage error"},
          }},
          .initial_values = {{
              {BpafgInitialValues::efd, "p.u.", "Field-voltage output"},
              {BpafgInitialValues::ir, "p.u.", "Machine terminal current, real component"},
              {BpafgInitialValues::ii, "p.u.", "Machine terminal current, imaginary component"},
              {BpafgInitialValues::ifd, "p.u.", "Machine field current"},
              {BpafgInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {BpafgInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(BPAFG_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
