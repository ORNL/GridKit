/**
 * @file Exac1mData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the EXAC1M exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the EXAC1M exciter model.
      enum class Exac1mParameters : size_t
      {
        Tr,     ///< \f$T_R\f$ Voltage transducer time constant
        Ta,     ///< \f$T_A\f$ First lead-lag numerator time constant
        Tb,     ///< \f$T_B\f$ First lead-lag denominator time constant
        Tc,     ///< \f$T_C\f$ Second lead-lag numerator time constant
        Td,     ///< \f$T_D\f$ Second lead-lag denominator time constant
        K1,     ///< \f$K_{1}\f$ Voltage-regulator gain
        T1,     ///< \f$T_1\f$ Field-current feedback time constant
        K2,     ///< \f$K_{2}\f$ Field-current feedback gain
        Kf,     ///< \f$K_F\f$ Rate feedback gain
        Tf,     ///< \f$T_F\f$ Rate feedback time constant
        Vrmax,  ///< \f$V_R^{\max}\f$ Maximum voltage-regulator output
        Vrmin,  ///< \f$V_R^{\min}\f$ Minimum voltage-regulator output
        Te,     ///< \f$T_E\f$ Exciter time constant
        E1,     ///< \f$E_1\f$ First saturation voltage point
        SE1,    ///< \f$S_E(E_1)\f$ Saturation coefficient at E1
        E2,     ///< \f$E_2\f$ Second saturation voltage point
        SE2,    ///< \f$S_E(E_2)\f$ Saturation coefficient at E2
        Kc,     ///< \f$K_C\f$ Rectifier loading factor
        Kd,     ///< \f$K_D\f$ Demagnetizing factor
        Ke,     ///< \f$K_E\f$ Exciter field resistance constant
        Spdmlt, ///< \f$s_\mathrm{spd}\f$ Speed-multiplier flag
      };

      /// Buses for the EXAC1M exciter model.
      enum class Exac1mBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the EXAC1M exciter model.
      enum class Exac1mSignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        ifd,   ///< Optional machine field current signal ID
        vref,  ///< Optional voltage-control reference signal ID
        vs,    ///< Optional stabilizer input signal signal ID
        iref,  ///< Optional field-current reference signal ID
        vuel,  ///< Optional under-excitation limiter input signal ID
      };

      /// Signal outputs for the EXAC1M exciter model.
      enum class Exac1mSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Exac1mMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        ve,  ///< Alternator voltage behind commutation
        vr,  ///< Voltage-regulator output
        vfe, ///< Exciter field-current feedback
      };

      /// Initial values for the EXAC1M exciter model.
      enum class Exac1mInitialValues : size_t
      {
        efd,   ///< Field-voltage output
        speed, ///< Machine speed deviation
        ifd,   ///< Machine field current
        vs,    ///< Stabilizer input signal
        vuel,  ///< Under-excitation limiter input
        vref,  ///< Voltage-control reference
        iref,  ///< Field-current reference
        ve,    ///< Alternator voltage behind commutation
      };

      /**
       * @brief Model data for EXAC1M: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Exac1m
       */
      template <typename real_type, typename index_type>
      using Exac1mData =
          ComponentData<real_type,
                        index_type,
                        Exac1mParameters,
                        Exac1mBuses,
                        Exac1mSignalInputs,
                        Exac1mSignalOutputs,
                        Exac1mMonitorableVariables,
                        Exac1mInitialValues>;

      /// Type of the manifest of the EXAC1M data
      using Exac1mManifest = ComponentManifest<Exac1mParameters,
                                               Exac1mBuses,
                                               Exac1mSignalInputs,
                                               Exac1mSignalOutputs,
                                               Exac1mMonitorableVariables,
                                               Exac1mInitialValues>;

      /// Units, symbols and descriptions of the EXAC1M data
      inline constexpr Exac1mManifest EXAC1M_MANIFEST{
          .class_name     = "Exac1m",
          .description    = "Modified IEEE type AC1A alternator-rectifier excitation-system model, PSLF form",
          .parameters     = {{
              {Exac1mParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Exac1mParameters::Ta, "s", "T_A", "First lead-lag numerator time constant"},
              {Exac1mParameters::Tb, "s", "T_B", "First lead-lag denominator time constant"},
              {Exac1mParameters::Tc, "s", "T_C", "Second lead-lag numerator time constant"},
              {Exac1mParameters::Td, "s", "T_D", "Second lead-lag denominator time constant"},
              {Exac1mParameters::K1, "p.u.", "K_{1}", "Voltage-regulator gain"},
              {Exac1mParameters::T1, "s", "T_1", "Field-current feedback time constant"},
              {Exac1mParameters::K2, "p.u.", "K_{2}", "Field-current feedback gain"},
              {Exac1mParameters::Kf, "p.u.", "K_F", "Rate feedback gain"},
              {Exac1mParameters::Tf, "s", "T_F", "Rate feedback time constant"},
              {Exac1mParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum voltage-regulator output"},
              {Exac1mParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum voltage-regulator output"},
              {Exac1mParameters::Te, "s", "T_E", "Exciter time constant"},
              {Exac1mParameters::E1, "p.u.", "E_1", "First saturation voltage point"},
              {Exac1mParameters::SE1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
              {Exac1mParameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
              {Exac1mParameters::SE2, "p.u.", "S_E(E_2)", "Saturation coefficient at E2"},
              {Exac1mParameters::Kc, "p.u.", "K_C", "Rectifier loading factor"},
              {Exac1mParameters::Kd, "p.u.", "K_D", "Demagnetizing factor"},
              {Exac1mParameters::Ke, "p.u.", "K_E", "Exciter field resistance constant"},
              {Exac1mParameters::Spdmlt, "boolean", "s_\\mathrm{spd}", "Speed-multiplier flag"},
          }},
          .buses          = {{
              {Exac1mBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Exac1mSignalInputs::speed, "Machine speed deviation"},
              {Exac1mSignalInputs::ifd, "Machine field current"},
              {Exac1mSignalInputs::vref, "Voltage-control reference"},
              {Exac1mSignalInputs::vs, "Stabilizer input signal"},
              {Exac1mSignalInputs::iref, "Field-current reference"},
              {Exac1mSignalInputs::vuel, "Under-excitation limiter input"},
          }},
          .outputs        = {{
              {Exac1mSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Exac1mMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Exac1mMonitorableVariables::ve, "p.u.", "Alternator voltage behind commutation"},
              {Exac1mMonitorableVariables::vr, "p.u.", "Voltage-regulator output"},
              {Exac1mMonitorableVariables::vfe, "p.u.", "Exciter field-current feedback"},
          }},
          .initial_values = {{
              {Exac1mInitialValues::efd, "p.u.", "Field-voltage output"},
              {Exac1mInitialValues::speed, "p.u.", "Machine speed deviation"},
              {Exac1mInitialValues::ifd, "p.u.", "Machine field current"},
              {Exac1mInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Exac1mInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {Exac1mInitialValues::vref, "p.u.", "Voltage-control reference"},
              {Exac1mInitialValues::iref, "p.u.", "Field-current reference"},
              {Exac1mInitialValues::ve, "p.u.", "Alternator voltage behind commutation"},
          }},
      };

      static_assert(EXAC1M_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
