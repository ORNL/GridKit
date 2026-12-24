/**
 * @file RexsysData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the REXSYS exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the REXSYS exciter model.
      enum class RexsysParameters : size_t
      {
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
      };

      /// Buses for the REXSYS exciter model.
      enum class RexsysBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the REXSYS exciter model.
      enum class RexsysSignalInputs : size_t
      {
        ifd,  ///< Optional machine field current signal ID
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional stabilizer input signal signal ID
        vuel, ///< Optional under-excitation limiter input signal ID
        voel, ///< Optional over-excitation limiter input signal ID
      };

      /// Signal outputs for the REXSYS exciter model.
      enum class RexsysSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class RexsysMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        ve,  ///< Alternator voltage behind commutation
        vr,  ///< Limited voltage-regulator output
        ife, ///< Exciter field current
      };

      /// Initial values for the REXSYS exciter model.
      enum class RexsysInitialValues : size_t
      {
        efd,  ///< Field-voltage output
        ifd,  ///< Machine field current
        vs,   ///< Stabilizer input signal
        vuel, ///< Under-excitation limiter input
        voel, ///< Over-excitation limiter input
        vref, ///< Voltage-control reference
        ve,   ///< Alternator voltage behind commutation
      };

      /**
       * @brief Model data for REXSYS: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Rexsys
       */
      template <typename real_type, typename index_type>
      using RexsysData =
          ComponentData<real_type,
                        index_type,
                        RexsysParameters,
                        RexsysBuses,
                        RexsysSignalInputs,
                        RexsysSignalOutputs,
                        RexsysMonitorableVariables,
                        RexsysInitialValues>;

      /// Type of the manifest of the REXSYS data
      using RexsysManifest = ComponentManifest<RexsysParameters,
                                               RexsysBuses,
                                               RexsysSignalInputs,
                                               RexsysSignalOutputs,
                                               RexsysMonitorableVariables,
                                               RexsysInitialValues>;

      /// Units, symbols and descriptions of the REXSYS data
      inline constexpr RexsysManifest REXSYS_MANIFEST{
          .class_name     = "Rexsys",
          .description    = "General-purpose rotating excitation-system model",
          .parameters     = {{
              {RexsysParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {RexsysParameters::Kvp, "p.u.", "K_\\mathrm{VP}", "Voltage-regulator proportional gain"},
              {RexsysParameters::Kvi, "p.u./s", "K_\\mathrm{VI}", "Voltage-regulator integral gain"},
              {RexsysParameters::ViMax, "p.u.", "V_I^{\\max}", "Voltage-regulator input limit"},
              {RexsysParameters::Ta, "s", "T_A", "Voltage-regulator time constant"},
              {RexsysParameters::Tb1, "s", "T_\\mathrm{B1}", "First lag time constant"},
              {RexsysParameters::Tc1, "s", "T_\\mathrm{C1}", "First lead time constant"},
              {RexsysParameters::Tb2, "s", "T_\\mathrm{B2}", "Second lag time constant"},
              {RexsysParameters::Tc2, "s", "T_\\mathrm{C2}", "Second lead time constant"},
              {RexsysParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum voltage-regulator output"},
              {RexsysParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum voltage-regulator output"},
              {RexsysParameters::Kf, "p.u.", "K_F", "Rate feedback gain"},
              {RexsysParameters::Tf, "s", "T_F", "Rate feedback time constant"},
              {RexsysParameters::Tf1, "s", "T_\\mathrm{F1}", "Feedback lead time constant"},
              {RexsysParameters::Tf2, "s", "T_\\mathrm{F2}", "Feedback lag time constant"},
              {RexsysParameters::Fbf, "integer", "I_\\mathrm{fb}", "Rate feedback signal flag"},
              {RexsysParameters::Kip, "p.u.", "K_\\mathrm{IP}", "Field-current regulator proportional gain"},
              {RexsysParameters::Kii, "p.u./s", "K_\\mathrm{II}", "Field-current regulator integral gain"},
              {RexsysParameters::Tp, "s", "T_P", "Field-current bridge time constant"},
              {RexsysParameters::VfMax, "p.u.", "V_F^{\\max}", "Maximum field-current bridge output"},
              {RexsysParameters::VfMin, "p.u.", "V_F^{\\min}", "Minimum field-current bridge output"},
              {RexsysParameters::Kh, "p.u.", "K_H", "Field-current feedback gain"},
              {RexsysParameters::Ke, "p.u.", "K_E", "Exciter field proportional constant"},
              {RexsysParameters::Te, "s", "T_E", "Exciter field time constant"},
              {RexsysParameters::Kc, "p.u.", "K_C", "Rectifier regulation factor"},
              {RexsysParameters::Kd, "p.u.", "K_D", "Exciter regulation factor"},
              {RexsysParameters::E1, "p.u.", "E_1", "Exciter flux at knee of curve"},
              {RexsysParameters::SE1, "p.u.", "S_E(E_1)", "Saturation factor at E1"},
              {RexsysParameters::E2, "p.u.", "E_2", "Maximum exciter flux"},
              {RexsysParameters::SE2, "p.u.", "S_E(E_2)", "Saturation factor at E2"},
              {RexsysParameters::Flimf, "boolean", "s_\\mathrm{lim}", "Limit type flag"},
          }},
          .buses          = {{
              {RexsysBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {RexsysSignalInputs::ifd, "Machine field current"},
              {RexsysSignalInputs::vref, "Voltage-control reference"},
              {RexsysSignalInputs::vs, "Stabilizer input signal"},
              {RexsysSignalInputs::vuel, "Under-excitation limiter input"},
              {RexsysSignalInputs::voel, "Over-excitation limiter input"},
          }},
          .outputs        = {{
              {RexsysSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {RexsysMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {RexsysMonitorableVariables::ve, "p.u.", "Alternator voltage behind commutation"},
              {RexsysMonitorableVariables::vr, "p.u.", "Limited voltage-regulator output"},
              {RexsysMonitorableVariables::ife, "p.u.", "Exciter field current"},
          }},
          .initial_values = {{
              {RexsysInitialValues::efd, "p.u.", "Field-voltage output"},
              {RexsysInitialValues::ifd, "p.u.", "Machine field current"},
              {RexsysInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {RexsysInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {RexsysInitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {RexsysInitialValues::vref, "p.u.", "Voltage-control reference"},
              {RexsysInitialValues::ve, "p.u.", "Alternator voltage behind commutation"},
          }},
      };

      static_assert(REXSYS_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
