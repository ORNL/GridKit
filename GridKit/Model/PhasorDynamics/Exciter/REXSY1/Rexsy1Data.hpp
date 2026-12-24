/**
 * @file Rexsy1Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the REXSY1 exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the REXSY1 exciter model.
      enum class Rexsy1Parameters : size_t
      {
        mva,   ///< \f$S^\mathrm{rate}\f$ Machine power base
        Tr,    ///< \f$T_R\f$ Voltage transducer time constant
        Kvp,   ///< \f$K_\mathrm{VP}\f$ Voltage-regulator proportional gain
        Kvi,   ///< \f$K_\mathrm{VI}\f$ Voltage-regulator integral gain
        ViMax, ///< \f$V_I^{\max}\f$ Voltage-regulator input limit
        Ta,    ///< \f$T_A\f$ Voltage-regulator time constant
        Tb1,   ///< \f$T_\mathrm{B1}\f$ First lag time constant
        Tc1,   ///< \f$T_\mathrm{C1}\f$ First lead time constant
        Tb2,   ///< \f$T_\mathrm{B2}\f$ Second lag time constant
        Tc2,   ///< \f$T_\mathrm{C2}\f$ Second lead time constant
        Vrmax, ///< \f$V_R^{\max}\f$ Maximum voltage-regulator output
        Vrmin, ///< \f$V_R^{\min}\f$ Minimum voltage-regulator output
        Kf,    ///< \f$K_F\f$ Rate feedback gain
        Tf,    ///< \f$T_F\f$ Rate feedback time constant
        Tf1,   ///< \f$T_\mathrm{F1}\f$ Feedback lead time constant
        Tf2,   ///< \f$T_\mathrm{F2}\f$ Feedback lag time constant
        Fbf,   ///< \f$I_\mathrm{fb}\f$ Rate feedback signal flag
        Kip,   ///< \f$K_\mathrm{IP}\f$ Field-current regulator proportional gain
        Kii,   ///< \f$K_\mathrm{II}\f$ Field-current regulator integral gain
        Tp,    ///< \f$T_P\f$ Field-current bridge time constant
        VfMax, ///< \f$V_F^{\max}\f$ Maximum field-current bridge output
        VfMin, ///< \f$V_F^{\min}\f$ Minimum field-current bridge output
        Kh,    ///< \f$K_H\f$ Field-current feedback gain
        Ke,    ///< \f$K_E\f$ Exciter field proportional constant
        Te,    ///< \f$T_E\f$ Exciter field time constant
        Kc,    ///< \f$K_C\f$ Rectifier regulation factor
        Kd,    ///< \f$K_D\f$ Exciter regulation factor
        E1,    ///< \f$E_1\f$ Exciter flux at knee of curve
        SE1,   ///< \f$S_E(E_1)\f$ Saturation factor at E1
        E2,    ///< \f$E_2\f$ Maximum exciter flux
        SE2,   ///< \f$S_E(E_2)\f$ Saturation factor at E2
        Flimf, ///< \f$s_\mathrm{lim}\f$ Limit type flag
        Xc,    ///< \f$X_C\f$ Exciter compounding reactance
        VcMax, ///< \f$V_C^{\max}\f$ Maximum compounding voltage
      };

      /// Buses for the REXSY1 exciter model.
      enum class Rexsy1Buses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the REXSY1 exciter model.
      enum class Rexsy1SignalInputs : size_t
      {
        ir,   ///< Optional machine terminal current, real component signal ID
        ii,   ///< Optional machine terminal current, imaginary component signal ID
        ifd,  ///< Optional machine field current signal ID
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional stabilizer input signal signal ID
        vuel, ///< Optional under-excitation limiter input signal ID
        voel, ///< Optional over-excitation limiter input signal ID
      };

      /// Signal outputs for the REXSY1 exciter model.
      enum class Rexsy1SignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Rexsy1MonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        ve,  ///< Alternator voltage behind commutation
        vr,  ///< Limited voltage-regulator output
        ife, ///< Exciter field current
      };

      /// Initial values for the REXSY1 exciter model.
      enum class Rexsy1InitialValues : size_t
      {
        efd,  ///< Field-voltage output
        ir,   ///< Machine terminal current, real component
        ii,   ///< Machine terminal current, imaginary component
        ifd,  ///< Machine field current
        vs,   ///< Stabilizer input signal
        vuel, ///< Under-excitation limiter input
        voel, ///< Over-excitation limiter input
        vref, ///< Voltage-control reference
        ve,   ///< Alternator voltage behind commutation
      };

      /**
       * @brief Model data for REXSY1: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Rexsy1
       */
      template <typename real_type, typename index_type>
      using Rexsy1Data =
          ComponentData<real_type,
                        index_type,
                        Rexsy1Parameters,
                        Rexsy1Buses,
                        Rexsy1SignalInputs,
                        Rexsy1SignalOutputs,
                        Rexsy1MonitorableVariables,
                        Rexsy1InitialValues>;

      /// Type of the manifest of the REXSY1 data
      using Rexsy1Manifest = ComponentManifest<Rexsy1Parameters,
                                               Rexsy1Buses,
                                               Rexsy1SignalInputs,
                                               Rexsy1SignalOutputs,
                                               Rexsy1MonitorableVariables,
                                               Rexsy1InitialValues>;

      /// Units, symbols and descriptions of the REXSY1 data
      inline constexpr Rexsy1Manifest REXSY1_MANIFEST{
          .class_name     = "Rexsy1",
          .description    = "General-purpose rotating excitation-system model with current compounding",
          .parameters     = {{
              {Rexsy1Parameters::mva, "MVA", "S^\\mathrm{rate}", "Machine power base"},
              {Rexsy1Parameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Rexsy1Parameters::Kvp, "p.u.", "K_\\mathrm{VP}", "Voltage-regulator proportional gain"},
              {Rexsy1Parameters::Kvi, "p.u./s", "K_\\mathrm{VI}", "Voltage-regulator integral gain"},
              {Rexsy1Parameters::ViMax, "p.u.", "V_I^{\\max}", "Voltage-regulator input limit"},
              {Rexsy1Parameters::Ta, "s", "T_A", "Voltage-regulator time constant"},
              {Rexsy1Parameters::Tb1, "s", "T_\\mathrm{B1}", "First lag time constant"},
              {Rexsy1Parameters::Tc1, "s", "T_\\mathrm{C1}", "First lead time constant"},
              {Rexsy1Parameters::Tb2, "s", "T_\\mathrm{B2}", "Second lag time constant"},
              {Rexsy1Parameters::Tc2, "s", "T_\\mathrm{C2}", "Second lead time constant"},
              {Rexsy1Parameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum voltage-regulator output"},
              {Rexsy1Parameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum voltage-regulator output"},
              {Rexsy1Parameters::Kf, "p.u.", "K_F", "Rate feedback gain"},
              {Rexsy1Parameters::Tf, "s", "T_F", "Rate feedback time constant"},
              {Rexsy1Parameters::Tf1, "s", "T_\\mathrm{F1}", "Feedback lead time constant"},
              {Rexsy1Parameters::Tf2, "s", "T_\\mathrm{F2}", "Feedback lag time constant"},
              {Rexsy1Parameters::Fbf, "integer", "I_\\mathrm{fb}", "Rate feedback signal flag"},
              {Rexsy1Parameters::Kip, "p.u.", "K_\\mathrm{IP}", "Field-current regulator proportional gain"},
              {Rexsy1Parameters::Kii, "p.u./s", "K_\\mathrm{II}", "Field-current regulator integral gain"},
              {Rexsy1Parameters::Tp, "s", "T_P", "Field-current bridge time constant"},
              {Rexsy1Parameters::VfMax, "p.u.", "V_F^{\\max}", "Maximum field-current bridge output"},
              {Rexsy1Parameters::VfMin, "p.u.", "V_F^{\\min}", "Minimum field-current bridge output"},
              {Rexsy1Parameters::Kh, "p.u.", "K_H", "Field-current feedback gain"},
              {Rexsy1Parameters::Ke, "p.u.", "K_E", "Exciter field proportional constant"},
              {Rexsy1Parameters::Te, "s", "T_E", "Exciter field time constant"},
              {Rexsy1Parameters::Kc, "p.u.", "K_C", "Rectifier regulation factor"},
              {Rexsy1Parameters::Kd, "p.u.", "K_D", "Exciter regulation factor"},
              {Rexsy1Parameters::E1, "p.u.", "E_1", "Exciter flux at knee of curve"},
              {Rexsy1Parameters::SE1, "p.u.", "S_E(E_1)", "Saturation factor at E1"},
              {Rexsy1Parameters::E2, "p.u.", "E_2", "Maximum exciter flux"},
              {Rexsy1Parameters::SE2, "p.u.", "S_E(E_2)", "Saturation factor at E2"},
              {Rexsy1Parameters::Flimf, "boolean", "s_\\mathrm{lim}", "Limit type flag"},
              {Rexsy1Parameters::Xc, "p.u.", "X_C", "Exciter compounding reactance"},
              {Rexsy1Parameters::VcMax, "p.u.", "V_C^{\\max}", "Maximum compounding voltage"},
          }},
          .buses          = {{
              {Rexsy1Buses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Rexsy1SignalInputs::ir, "Machine terminal current, real component, system base"},
              {Rexsy1SignalInputs::ii, "Machine terminal current, imaginary component, system base"},
              {Rexsy1SignalInputs::ifd, "Machine field current"},
              {Rexsy1SignalInputs::vref, "Voltage-control reference"},
              {Rexsy1SignalInputs::vs, "Stabilizer input signal"},
              {Rexsy1SignalInputs::vuel, "Under-excitation limiter input"},
              {Rexsy1SignalInputs::voel, "Over-excitation limiter input"},
          }},
          .outputs        = {{
              {Rexsy1SignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Rexsy1MonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Rexsy1MonitorableVariables::ve, "p.u.", "Alternator voltage behind commutation"},
              {Rexsy1MonitorableVariables::vr, "p.u.", "Limited voltage-regulator output"},
              {Rexsy1MonitorableVariables::ife, "p.u.", "Exciter field current"},
          }},
          .initial_values = {{
              {Rexsy1InitialValues::efd, "p.u.", "Field-voltage output"},
              {Rexsy1InitialValues::ir, "p.u.", "Machine terminal current, real component"},
              {Rexsy1InitialValues::ii, "p.u.", "Machine terminal current, imaginary component"},
              {Rexsy1InitialValues::ifd, "p.u.", "Machine field current"},
              {Rexsy1InitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Rexsy1InitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {Rexsy1InitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {Rexsy1InitialValues::vref, "p.u.", "Voltage-control reference"},
              {Rexsy1InitialValues::ve, "p.u.", "Alternator voltage behind commutation"},
          }},
      };

      static_assert(REXSY1_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
