/**
 * @file EsurryData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the ESURRY exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the ESURRY exciter model.
      enum class EsurryParameters : size_t
      {
        Tr,     ///< \f$T_R\f$ Voltage transducer time constant
        Ta,     ///< \f$T_A\f$ First lead-lag numerator time constant
        Tb,     ///< \f$T_B\f$ First lead-lag denominator time constant
        Tc,     ///< \f$T_C\f$ Second lead-lag numerator time constant
        Td,     ///< \f$T_D\f$ Second lead-lag denominator time constant
        K10,    ///< \f$K_{10}\f$ Voltage-regulator gain
        T1,     ///< \f$T_1\f$ Field-current feedback time constant
        K16,    ///< \f$K_{16}\f$ Field-current feedback gain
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

      /// Buses for the ESURRY exciter model.
      enum class EsurryBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the ESURRY exciter model.
      enum class EsurrySignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        ifd,   ///< Optional machine field current signal ID
        vref,  ///< Optional voltage-control reference signal ID
        vs,    ///< Optional stabilizer input signal signal ID
        iref,  ///< Optional field-current reference signal ID
        vuel,  ///< Optional under-excitation limiter input signal ID
      };

      /// Signal outputs for the ESURRY exciter model.
      enum class EsurrySignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class EsurryMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        ve,  ///< Alternator voltage behind commutation
        vr,  ///< Voltage-regulator output
        vfe, ///< Exciter field-current feedback
      };

      /// Initial values for the ESURRY exciter model.
      enum class EsurryInitialValues : size_t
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
       * @brief Model data for ESURRY: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Esurry
       */
      template <typename real_type, typename index_type>
      using EsurryData =
          ComponentData<real_type,
                        index_type,
                        EsurryParameters,
                        EsurryBuses,
                        EsurrySignalInputs,
                        EsurrySignalOutputs,
                        EsurryMonitorableVariables,
                        EsurryInitialValues>;

      /// Type of the manifest of the ESURRY data
      using EsurryManifest = ComponentManifest<EsurryParameters,
                                               EsurryBuses,
                                               EsurrySignalInputs,
                                               EsurrySignalOutputs,
                                               EsurryMonitorableVariables,
                                               EsurryInitialValues>;

      /// Units, symbols and descriptions of the ESURRY data
      inline constexpr EsurryManifest ESURRY_MANIFEST{
          .class_name     = "Esurry",
          .description    = "Modified IEEE type AC1A alternator-rectifier excitation-system model, PSS/E form",
          .parameters     = {{
              {EsurryParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {EsurryParameters::Ta, "s", "T_A", "First lead-lag numerator time constant"},
              {EsurryParameters::Tb, "s", "T_B", "First lead-lag denominator time constant"},
              {EsurryParameters::Tc, "s", "T_C", "Second lead-lag numerator time constant"},
              {EsurryParameters::Td, "s", "T_D", "Second lead-lag denominator time constant"},
              {EsurryParameters::K10, "p.u.", "K_{10}", "Voltage-regulator gain"},
              {EsurryParameters::T1, "s", "T_1", "Field-current feedback time constant"},
              {EsurryParameters::K16, "p.u.", "K_{16}", "Field-current feedback gain"},
              {EsurryParameters::Kf, "p.u.", "K_F", "Rate feedback gain"},
              {EsurryParameters::Tf, "s", "T_F", "Rate feedback time constant"},
              {EsurryParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum voltage-regulator output"},
              {EsurryParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum voltage-regulator output"},
              {EsurryParameters::Te, "s", "T_E", "Exciter time constant"},
              {EsurryParameters::E1, "p.u.", "E_1", "First saturation voltage point"},
              {EsurryParameters::SE1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
              {EsurryParameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
              {EsurryParameters::SE2, "p.u.", "S_E(E_2)", "Saturation coefficient at E2"},
              {EsurryParameters::Kc, "p.u.", "K_C", "Rectifier loading factor"},
              {EsurryParameters::Kd, "p.u.", "K_D", "Demagnetizing factor"},
              {EsurryParameters::Ke, "p.u.", "K_E", "Exciter field resistance constant"},
              {EsurryParameters::Spdmlt, "boolean", "s_\\mathrm{spd}", "Speed-multiplier flag"},
          }},
          .buses          = {{
              {EsurryBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {EsurrySignalInputs::speed, "Machine speed deviation"},
              {EsurrySignalInputs::ifd, "Machine field current"},
              {EsurrySignalInputs::vref, "Voltage-control reference"},
              {EsurrySignalInputs::vs, "Stabilizer input signal"},
              {EsurrySignalInputs::iref, "Field-current reference"},
              {EsurrySignalInputs::vuel, "Under-excitation limiter input"},
          }},
          .outputs        = {{
              {EsurrySignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {EsurryMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {EsurryMonitorableVariables::ve, "p.u.", "Alternator voltage behind commutation"},
              {EsurryMonitorableVariables::vr, "p.u.", "Voltage-regulator output"},
              {EsurryMonitorableVariables::vfe, "p.u.", "Exciter field-current feedback"},
          }},
          .initial_values = {{
              {EsurryInitialValues::efd, "p.u.", "Field-voltage output"},
              {EsurryInitialValues::speed, "p.u.", "Machine speed deviation"},
              {EsurryInitialValues::ifd, "p.u.", "Machine field current"},
              {EsurryInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {EsurryInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {EsurryInitialValues::vref, "p.u.", "Voltage-control reference"},
              {EsurryInitialValues::iref, "p.u.", "Field-current reference"},
              {EsurryInitialValues::ve, "p.u.", "Alternator voltage behind commutation"},
          }},
      };

      static_assert(ESURRY_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
