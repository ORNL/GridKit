/**
 * @file St5cData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the ST5C exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the ST5C exciter model.
      enum class St5cParameters : size_t
      {
        OEL,   ///< \f$I_\mathrm{oel}\f$ Over-excitation limiter input location
        UEL,   ///< \f$I_\mathrm{uel}\f$ Under-excitation limiter input location
        SCL,   ///< \f$I_\mathrm{scl}\f$ Stator-current limiter input location
        Tr,    ///< \f$T_R\f$ Voltage transducer time constant
        Tc1,   ///< \f$T_{C1}\f$ Regulator numerator time constant, stage 1
        Tb1,   ///< \f$T_{B1}\f$ Regulator denominator time constant, stage 1
        Tc2,   ///< \f$T_{C2}\f$ Regulator numerator time constant, stage 2
        Tb2,   ///< \f$T_{B2}\f$ Regulator denominator time constant, stage 2
        Kr,    ///< \f$K_R\f$ Regulator gain
        Vrmax, ///< \f$V_R^{\max}\f$ Maximum regulator output
        Vrmin, ///< \f$V_R^{\min}\f$ Minimum regulator output
        T1,    ///< \f$T_1\f$ Firing circuit time constant
        Kc,    ///< \f$K_C\f$ Rectifier regulation factor
        Tuc1,  ///< \f$T_{UC1}\f$ Under-excitation numerator time constant, stage 1
        Tub1,  ///< \f$T_{UB1}\f$ Under-excitation denominator time constant, stage 1
        Tuc2,  ///< \f$T_{UC2}\f$ Under-excitation numerator time constant, stage 2
        Tub2,  ///< \f$T_{UB2}\f$ Under-excitation denominator time constant, stage 2
        Toc1,  ///< \f$T_{OC1}\f$ Over-excitation numerator time constant, stage 1
        Tob1,  ///< \f$T_{OB1}\f$ Over-excitation denominator time constant, stage 1
        Toc2,  ///< \f$T_{OC2}\f$ Over-excitation numerator time constant, stage 2
        Tob2,  ///< \f$T_{OB2}\f$ Over-excitation denominator time constant, stage 2
      };

      /// Buses for the ST5C exciter model.
      enum class St5cBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the ST5C exciter model.
      enum class St5cSignalInputs : size_t
      {
        ifd,     ///< Optional machine field current signal ID
        vref,    ///< Optional voltage-control reference signal ID
        vs,      ///< Optional stabilizer input signal signal ID
        vuel,    ///< Optional under-excitation limiter input signal ID
        voel,    ///< Optional over-excitation limiter input signal ID
        vscl,    ///< Optional stator-current limiter summation input signal ID
        vscluel, ///< Optional stator-current limiter under-excitation gate input signal ID
        vscloel, ///< Optional stator-current limiter over-excitation gate input signal ID
      };

      /// Signal outputs for the ST5C exciter model.
      enum class St5cSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class St5cMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        vr,  ///< Regulator output
      };

      /// Initial values for the ST5C exciter model.
      enum class St5cInitialValues : size_t
      {
        efd,     ///< Field-voltage output
        ifd,     ///< Machine field current
        vs,      ///< Stabilizer input signal
        vuel,    ///< Under-excitation limiter input
        voel,    ///< Over-excitation limiter input
        vscl,    ///< Stator-current limiter summation input
        vscluel, ///< Stator-current limiter under-excitation gate input
        vscloel, ///< Stator-current limiter over-excitation gate input
        vref,    ///< Voltage-control reference
      };

      /**
       * @brief Model data for ST5C: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see St5c
       */
      template <typename real_type, typename index_type>
      using St5cData =
          ComponentData<real_type,
                        index_type,
                        St5cParameters,
                        St5cBuses,
                        St5cSignalInputs,
                        St5cSignalOutputs,
                        St5cMonitorableVariables,
                        St5cInitialValues>;

      /// Type of the manifest of the ST5C data
      using St5cManifest = ComponentManifest<St5cParameters,
                                             St5cBuses,
                                             St5cSignalInputs,
                                             St5cSignalOutputs,
                                             St5cMonitorableVariables,
                                             St5cInitialValues>;

      /// Units, symbols and descriptions of the ST5C data
      inline constexpr St5cManifest ST5C_MANIFEST{
          .class_name     = "St5c",
          .description    = "IEEE ST5C static excitation-system model with limiter-dependent lead-lag compensation and selectable limiter inputs",
          .parameters     = {{
              {St5cParameters::OEL, "integer", "I_\\mathrm{oel}", "Over-excitation limiter input location"},
              {St5cParameters::UEL, "integer", "I_\\mathrm{uel}", "Under-excitation limiter input location"},
              {St5cParameters::SCL, "integer", "I_\\mathrm{scl}", "Stator-current limiter input location"},
              {St5cParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {St5cParameters::Tc1, "s", "T_{C1}", "Regulator numerator time constant, stage 1"},
              {St5cParameters::Tb1, "s", "T_{B1}", "Regulator denominator time constant, stage 1"},
              {St5cParameters::Tc2, "s", "T_{C2}", "Regulator numerator time constant, stage 2"},
              {St5cParameters::Tb2, "s", "T_{B2}", "Regulator denominator time constant, stage 2"},
              {St5cParameters::Kr, "p.u.", "K_R", "Regulator gain"},
              {St5cParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum regulator output"},
              {St5cParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum regulator output"},
              {St5cParameters::T1, "s", "T_1", "Firing circuit time constant"},
              {St5cParameters::Kc, "p.u.", "K_C", "Rectifier regulation factor"},
              {St5cParameters::Tuc1, "s", "T_{UC1}", "Under-excitation numerator time constant, stage 1"},
              {St5cParameters::Tub1, "s", "T_{UB1}", "Under-excitation denominator time constant, stage 1"},
              {St5cParameters::Tuc2, "s", "T_{UC2}", "Under-excitation numerator time constant, stage 2"},
              {St5cParameters::Tub2, "s", "T_{UB2}", "Under-excitation denominator time constant, stage 2"},
              {St5cParameters::Toc1, "s", "T_{OC1}", "Over-excitation numerator time constant, stage 1"},
              {St5cParameters::Tob1, "s", "T_{OB1}", "Over-excitation denominator time constant, stage 1"},
              {St5cParameters::Toc2, "s", "T_{OC2}", "Over-excitation numerator time constant, stage 2"},
              {St5cParameters::Tob2, "s", "T_{OB2}", "Over-excitation denominator time constant, stage 2"},
          }},
          .buses          = {{
              {St5cBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {St5cSignalInputs::ifd, "Machine field current"},
              {St5cSignalInputs::vref, "Voltage-control reference"},
              {St5cSignalInputs::vs, "Stabilizer input signal"},
              {St5cSignalInputs::vuel, "Under-excitation limiter input"},
              {St5cSignalInputs::voel, "Over-excitation limiter input"},
              {St5cSignalInputs::vscl, "Stator-current limiter summation input"},
              {St5cSignalInputs::vscluel, "Stator-current limiter under-excitation gate input"},
              {St5cSignalInputs::vscloel, "Stator-current limiter over-excitation gate input"},
          }},
          .outputs        = {{
              {St5cSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {St5cMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {St5cMonitorableVariables::vr, "p.u.", "Regulator output"},
          }},
          .initial_values = {{
              {St5cInitialValues::efd, "p.u.", "Field-voltage output"},
              {St5cInitialValues::ifd, "p.u.", "Machine field current"},
              {St5cInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {St5cInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {St5cInitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {St5cInitialValues::vscl, "p.u.", "Stator-current limiter summation input"},
              {St5cInitialValues::vscluel, "p.u.", "Stator-current limiter under-excitation gate input"},
              {St5cInitialValues::vscloel, "p.u.", "Stator-current limiter over-excitation gate input"},
              {St5cInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(ST5C_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
