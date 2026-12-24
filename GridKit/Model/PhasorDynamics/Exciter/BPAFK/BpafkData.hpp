/**
 * @file BpafkData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the BPAFK exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the BPAFK exciter model.
      enum class BpafkParameters : size_t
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
        Vrmax, ///< \f$V_R^{\max}\f$ Maximum field voltage at rated terminal voltage
        Vrmin, ///< \f$V_R^{\min}\f$ Minimum field voltage at rated terminal voltage
        Kc,    ///< \f$K_C\f$ Rectifier loading factor
        Kf,    ///< \f$K_F\f$ Rate feedback gain
        Tf,    ///< \f$T_F\f$ Rate feedback time constant
      };

      /// Buses for the BPAFK exciter model.
      enum class BpafkBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the BPAFK exciter model.
      enum class BpafkSignalInputs : size_t
      {
        ir,   ///< Optional machine terminal current, real component signal ID
        ii,   ///< Optional machine terminal current, imaginary component signal ID
        ifd,  ///< Optional machine field current signal ID
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional stabilizer input signal signal ID
      };

      /// Signal outputs for the BPAFK exciter model.
      enum class BpafkSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class BpafkMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        va,  ///< Voltage-regulator output
        vi,  ///< Limited voltage error
      };

      /// Initial values for the BPAFK exciter model.
      enum class BpafkInitialValues : size_t
      {
        efd,  ///< Field-voltage output
        ir,   ///< Machine terminal current, real component
        ii,   ///< Machine terminal current, imaginary component
        ifd,  ///< Machine field current
        vs,   ///< Stabilizer input signal
        vref, ///< Voltage-control reference
      };

      /**
       * @brief Model data for BPAFK: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Bpafk
       */
      template <typename real_type, typename index_type>
      using BpafkData =
          ComponentData<real_type,
                        index_type,
                        BpafkParameters,
                        BpafkBuses,
                        BpafkSignalInputs,
                        BpafkSignalOutputs,
                        BpafkMonitorableVariables,
                        BpafkInitialValues>;

      /// Type of the manifest of the BPAFK data
      using BpafkManifest = ComponentManifest<BpafkParameters,
                                              BpafkBuses,
                                              BpafkSignalInputs,
                                              BpafkSignalOutputs,
                                              BpafkMonitorableVariables,
                                              BpafkInitialValues>;

      /// Units, symbols and descriptions of the BPAFK data
      inline constexpr BpafkManifest BPAFK_MANIFEST{
          .class_name     = "Bpafk",
          .description    = "BPA type FK WSCC type K (ST1) excitation-system model",
          .parameters     = {{
              {BpafkParameters::mva, "MVA", "S^\\mathrm{rate}", "Machine power base"},
              {BpafkParameters::Rc, "p.u.", "R_C", "Load compensation resistance"},
              {BpafkParameters::Xc, "p.u.", "X_C", "Load compensation reactance"},
              {BpafkParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {BpafkParameters::ViMax, "p.u.", "V_I^{\\max}", "Maximum voltage error"},
              {BpafkParameters::ViMin, "p.u.", "V_I^{\\min}", "Minimum voltage error"},
              {BpafkParameters::Tb, "s", "T_B", "Lead-lag denominator time constant"},
              {BpafkParameters::Tc, "s", "T_C", "Lead-lag numerator time constant"},
              {BpafkParameters::Ka, "p.u.", "K_A", "Voltage-regulator gain"},
              {BpafkParameters::Ta, "s", "T_A", "Voltage-regulator time constant"},
              {BpafkParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum field voltage at rated terminal voltage"},
              {BpafkParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum field voltage at rated terminal voltage"},
              {BpafkParameters::Kc, "p.u.", "K_C", "Rectifier loading factor"},
              {BpafkParameters::Kf, "p.u.", "K_F", "Rate feedback gain"},
              {BpafkParameters::Tf, "s", "T_F", "Rate feedback time constant"},
          }},
          .buses          = {{
              {BpafkBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {BpafkSignalInputs::ir, "Machine terminal current, real component, system base"},
              {BpafkSignalInputs::ii, "Machine terminal current, imaginary component, system base"},
              {BpafkSignalInputs::ifd, "Machine field current"},
              {BpafkSignalInputs::vref, "Voltage-control reference"},
              {BpafkSignalInputs::vs, "Stabilizer input signal"},
          }},
          .outputs        = {{
              {BpafkSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {BpafkMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {BpafkMonitorableVariables::va, "p.u.", "Voltage-regulator output"},
              {BpafkMonitorableVariables::vi, "p.u.", "Limited voltage error"},
          }},
          .initial_values = {{
              {BpafkInitialValues::efd, "p.u.", "Field-voltage output"},
              {BpafkInitialValues::ir, "p.u.", "Machine terminal current, real component"},
              {BpafkInitialValues::ii, "p.u.", "Machine terminal current, imaginary component"},
              {BpafkInitialValues::ifd, "p.u.", "Machine field current"},
              {BpafkInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {BpafkInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(BPAFK_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
