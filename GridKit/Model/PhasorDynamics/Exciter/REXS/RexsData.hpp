/**
 * @file RexsData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the REXS exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the REXS exciter model.
      enum class RexsParameters : size_t
      {
        mva,    ///< \f$S^\mathrm{rate}\f$ Machine power base
        Tr,     ///< \f$T_R\f$ Voltage transducer time constant
        Kvp,    ///< \f$K_\mathrm{VP}\f$ Voltage-regulator proportional gain
        Kvi,    ///< \f$K_\mathrm{VI}\f$ Voltage-regulator integral gain
        ViMax,  ///< \f$V_I^{\max}\f$ Voltage-regulator input limit
        Ta,     ///< \f$T_A\f$ Voltage-regulator time constant
        Tb1,    ///< \f$T_\mathrm{B1}\f$ First lag time constant
        Tc1,    ///< \f$T_\mathrm{C1}\f$ First lead time constant
        Tb2,    ///< \f$T_\mathrm{B2}\f$ Second lag time constant
        Tc2,    ///< \f$T_\mathrm{C2}\f$ Second lead time constant
        Vrmax,  ///< \f$V_R^{\max}\f$ Maximum control element output
        Vrmin,  ///< \f$V_R^{\min}\f$ Minimum control element output
        Kf,     ///< \f$K_F\f$ Rate feedback gain
        Tf,     ///< \f$T_F\f$ Rate feedback time constant
        Tf1,    ///< \f$T_\mathrm{F1}\f$ Feedback lead time constant
        Tf2,    ///< \f$T_\mathrm{F2}\f$ Feedback lag time constant
        Fbf,    ///< \f$I_\mathrm{fb}\f$ Rate feedback signal flag
        Kip,    ///< \f$K_\mathrm{IP}\f$ Field-current regulator proportional gain
        Kii,    ///< \f$K_\mathrm{II}\f$ Field-current regulator integral gain
        Tp,     ///< \f$T_P\f$ Field-current bridge time constant
        VfMax,  ///< \f$V_F^{\max}\f$ Maximum exciter field current
        VfMin,  ///< \f$V_F^{\min}\f$ Minimum exciter field current
        Kh,     ///< \f$K_H\f$ Field-voltage controller feedback gain
        Ke,     ///< \f$K_E\f$ Exciter field proportional constant
        Te,     ///< \f$T_E\f$ Exciter field time constant
        Kc,     ///< \f$K_C\f$ Rectifier regulation factor
        Kd,     ///< \f$K_D\f$ Exciter regulation factor
        E1,     ///< \f$E_1\f$ Exciter flux at knee of curve
        SE1,    ///< \f$S_E(E_1)\f$ Saturation factor at E1
        E2,     ///< \f$E_2\f$ Maximum exciter flux
        SE2,    ///< \f$S_E(E_2)\f$ Saturation factor at E2
        Nvphz,  ///< \f$N_\mathrm{VPHZ}\f$ Pickup speed of V/Hz limiter
        Kvphz,  ///< \f$K_\mathrm{VPHZ}\f$ V/Hz limiter gain
        Flimf,  ///< \f$s_\mathrm{lim}\f$ Limit type flag
        Xc,     ///< \f$X_C\f$ Exciter compounding reactance
        VcMax,  ///< \f$V_C^{\max}\f$ Maximum compounding voltage
        Kefd,   ///< \f$K_\mathrm{EFD}\f$ Field-voltage feedback gain
        Limflg, ///< \f$I_\mathrm{lim}\f$ Limit flag
      };

      /// Buses for the REXS exciter model.
      enum class RexsBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the REXS exciter model.
      enum class RexsSignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        ir,    ///< Optional machine terminal current, real component signal ID
        ii,    ///< Optional machine terminal current, imaginary component signal ID
        ifd,   ///< Optional machine field current signal ID
        vref,  ///< Optional voltage-control reference signal ID
        vs,    ///< Optional stabilizer input signal signal ID
        vuel,  ///< Optional under-excitation limiter input signal ID
        voel,  ///< Optional over-excitation limiter input signal ID
      };

      /// Signal outputs for the REXS exciter model.
      enum class RexsSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class RexsMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        ve,  ///< Alternator voltage behind commutation
        vr,  ///< Limited voltage-regulator output
        ife, ///< Exciter field current
      };

      /// Initial values for the REXS exciter model.
      enum class RexsInitialValues : size_t
      {
        efd,   ///< Field-voltage output
        speed, ///< Machine speed deviation
        ir,    ///< Machine terminal current, real component
        ii,    ///< Machine terminal current, imaginary component
        ifd,   ///< Machine field current
        vs,    ///< Stabilizer input signal
        vuel,  ///< Under-excitation limiter input
        voel,  ///< Over-excitation limiter input
        vref,  ///< Voltage-control reference
        ve,    ///< Alternator voltage behind commutation
      };

      /**
       * @brief Model data for REXS: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Rexs
       */
      template <typename real_type, typename index_type>
      using RexsData =
          ComponentData<real_type,
                        index_type,
                        RexsParameters,
                        RexsBuses,
                        RexsSignalInputs,
                        RexsSignalOutputs,
                        RexsMonitorableVariables,
                        RexsInitialValues>;

      /// Type of the manifest of the REXS data
      using RexsManifest = ComponentManifest<RexsParameters,
                                             RexsBuses,
                                             RexsSignalInputs,
                                             RexsSignalOutputs,
                                             RexsMonitorableVariables,
                                             RexsInitialValues>;

      /// Units, symbols and descriptions of the REXS data
      inline constexpr RexsManifest REXS_MANIFEST{
          .class_name     = "Rexs",
          .description    = "General-purpose rotating excitation-system model",
          .parameters     = {{
              {RexsParameters::mva, "MVA", "S^\\mathrm{rate}", "Machine power base"},
              {RexsParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {RexsParameters::Kvp, "p.u.", "K_\\mathrm{VP}", "Voltage-regulator proportional gain"},
              {RexsParameters::Kvi, "p.u./s", "K_\\mathrm{VI}", "Voltage-regulator integral gain"},
              {RexsParameters::ViMax, "p.u.", "V_I^{\\max}", "Voltage-regulator input limit"},
              {RexsParameters::Ta, "s", "T_A", "Voltage-regulator time constant"},
              {RexsParameters::Tb1, "s", "T_\\mathrm{B1}", "First lag time constant"},
              {RexsParameters::Tc1, "s", "T_\\mathrm{C1}", "First lead time constant"},
              {RexsParameters::Tb2, "s", "T_\\mathrm{B2}", "Second lag time constant"},
              {RexsParameters::Tc2, "s", "T_\\mathrm{C2}", "Second lead time constant"},
              {RexsParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum control element output"},
              {RexsParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum control element output"},
              {RexsParameters::Kf, "p.u.", "K_F", "Rate feedback gain"},
              {RexsParameters::Tf, "s", "T_F", "Rate feedback time constant"},
              {RexsParameters::Tf1, "s", "T_\\mathrm{F1}", "Feedback lead time constant"},
              {RexsParameters::Tf2, "s", "T_\\mathrm{F2}", "Feedback lag time constant"},
              {RexsParameters::Fbf, "integer", "I_\\mathrm{fb}", "Rate feedback signal flag"},
              {RexsParameters::Kip, "p.u.", "K_\\mathrm{IP}", "Field-current regulator proportional gain"},
              {RexsParameters::Kii, "p.u./s", "K_\\mathrm{II}", "Field-current regulator integral gain"},
              {RexsParameters::Tp, "s", "T_P", "Field-current bridge time constant"},
              {RexsParameters::VfMax, "p.u.", "V_F^{\\max}", "Maximum exciter field current"},
              {RexsParameters::VfMin, "p.u.", "V_F^{\\min}", "Minimum exciter field current"},
              {RexsParameters::Kh, "p.u.", "K_H", "Field-voltage controller feedback gain"},
              {RexsParameters::Ke, "p.u.", "K_E", "Exciter field proportional constant"},
              {RexsParameters::Te, "s", "T_E", "Exciter field time constant"},
              {RexsParameters::Kc, "p.u.", "K_C", "Rectifier regulation factor"},
              {RexsParameters::Kd, "p.u.", "K_D", "Exciter regulation factor"},
              {RexsParameters::E1, "p.u.", "E_1", "Exciter flux at knee of curve"},
              {RexsParameters::SE1, "p.u.", "S_E(E_1)", "Saturation factor at E1"},
              {RexsParameters::E2, "p.u.", "E_2", "Maximum exciter flux"},
              {RexsParameters::SE2, "p.u.", "S_E(E_2)", "Saturation factor at E2"},
              {RexsParameters::Nvphz, "p.u.", "N_\\mathrm{VPHZ}", "Pickup speed of V/Hz limiter"},
              {RexsParameters::Kvphz, "p.u.", "K_\\mathrm{VPHZ}", "V/Hz limiter gain"},
              {RexsParameters::Flimf, "boolean", "s_\\mathrm{lim}", "Limit type flag"},
              {RexsParameters::Xc, "p.u.", "X_C", "Exciter compounding reactance"},
              {RexsParameters::VcMax, "p.u.", "V_C^{\\max}", "Maximum compounding voltage"},
              {RexsParameters::Kefd, "p.u.", "K_\\mathrm{EFD}", "Field-voltage feedback gain"},
              {RexsParameters::Limflg, "integer", "I_\\mathrm{lim}", "Limit flag"},
          }},
          .buses          = {{
              {RexsBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {RexsSignalInputs::speed, "Machine speed deviation"},
              {RexsSignalInputs::ir, "Machine terminal current, real component, system base"},
              {RexsSignalInputs::ii, "Machine terminal current, imaginary component, system base"},
              {RexsSignalInputs::ifd, "Machine field current"},
              {RexsSignalInputs::vref, "Voltage-control reference"},
              {RexsSignalInputs::vs, "Stabilizer input signal"},
              {RexsSignalInputs::vuel, "Under-excitation limiter input"},
              {RexsSignalInputs::voel, "Over-excitation limiter input"},
          }},
          .outputs        = {{
              {RexsSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {RexsMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {RexsMonitorableVariables::ve, "p.u.", "Alternator voltage behind commutation"},
              {RexsMonitorableVariables::vr, "p.u.", "Limited voltage-regulator output"},
              {RexsMonitorableVariables::ife, "p.u.", "Exciter field current"},
          }},
          .initial_values = {{
              {RexsInitialValues::efd, "p.u.", "Field-voltage output"},
              {RexsInitialValues::speed, "p.u.", "Machine speed deviation"},
              {RexsInitialValues::ir, "p.u.", "Machine terminal current, real component"},
              {RexsInitialValues::ii, "p.u.", "Machine terminal current, imaginary component"},
              {RexsInitialValues::ifd, "p.u.", "Machine field current"},
              {RexsInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {RexsInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {RexsInitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {RexsInitialValues::vref, "p.u.", "Voltage-control reference"},
              {RexsInitialValues::ve, "p.u.", "Alternator voltage behind commutation"},
          }},
      };

      static_assert(REXS_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
