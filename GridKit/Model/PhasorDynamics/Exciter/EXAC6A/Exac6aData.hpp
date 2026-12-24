/**
 * @file Exac6aData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the EXAC6A exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the EXAC6A exciter model.
      enum class Exac6aParameters : size_t
      {
        Tr,     ///< \f$T_R\f$ Voltage transducer time constant
        Ka,     ///< \f$K_A\f$ Voltage-regulator gain
        Ta,     ///< \f$T_A\f$ Voltage-regulator lag time constant
        Tk,     ///< \f$T_K\f$ Voltage-regulator lead time constant
        Tb,     ///< \f$T_B\f$ Lead-lag denominator time constant
        Tc,     ///< \f$T_C\f$ Lead-lag numerator time constant
        VaMax,  ///< \f$V_A^{\max}\f$ Maximum voltage-regulator output
        VaMin,  ///< \f$V_A^{\min}\f$ Minimum voltage-regulator output
        Vrmax,  ///< \f$V_R^{\max}\f$ Maximum exciter field voltage at rated terminal voltage
        Vrmin,  ///< \f$V_R^{\min}\f$ Minimum exciter field voltage at rated terminal voltage
        Te,     ///< \f$T_E\f$ Exciter time constant
        Kh,     ///< \f$K_H\f$ Field-current limiter gain
        Tj,     ///< \f$T_J\f$ Field-current limiter lead time constant
        Th,     ///< \f$T_H\f$ Field-current limiter lag time constant
        Vfelim, ///< \f$V_\mathrm{FE}^\mathrm{lim}\f$ Exciter field-current limit
        Vhmax,  ///< \f$V_H^{\max}\f$ Maximum field-current limiter output
        Kc,     ///< \f$K_C\f$ Rectifier loading factor
        Kd,     ///< \f$K_D\f$ Demagnetizing factor
        Ke,     ///< \f$K_E\f$ Exciter field resistance constant
        E1,     ///< \f$E_1\f$ First saturation voltage point
        SE1,    ///< \f$S_E(E_1)\f$ Saturation coefficient at E1
        E2,     ///< \f$E_2\f$ Second saturation voltage point
        SE2,    ///< \f$S_E(E_2)\f$ Saturation coefficient at E2
      };

      /// Buses for the EXAC6A exciter model.
      enum class Exac6aBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the EXAC6A exciter model.
      enum class Exac6aSignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        ifd,   ///< Optional machine field current signal ID
        vref,  ///< Optional voltage-control reference signal ID
        vs,    ///< Optional stabilizer input signal signal ID
        vuel,  ///< Optional under-excitation limiter input signal ID
        voel,  ///< Optional over-excitation limiter input signal ID
      };

      /// Signal outputs for the EXAC6A exciter model.
      enum class Exac6aSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Exac6aMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        ve,  ///< Alternator voltage behind commutation
        va,  ///< Voltage-regulator output
        vr,  ///< Exciter field voltage
        vfe, ///< Exciter field-current feedback
      };

      /// Initial values for the EXAC6A exciter model.
      enum class Exac6aInitialValues : size_t
      {
        efd,   ///< Field-voltage output
        speed, ///< Machine speed deviation
        ifd,   ///< Machine field current
        vs,    ///< Stabilizer input signal
        vuel,  ///< Under-excitation limiter input
        voel,  ///< Over-excitation limiter input
        vref,  ///< Voltage-control reference
        ve,    ///< Alternator voltage behind commutation
      };

      /**
       * @brief Model data for EXAC6A: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Exac6a
       */
      template <typename real_type, typename index_type>
      using Exac6aData =
          ComponentData<real_type,
                        index_type,
                        Exac6aParameters,
                        Exac6aBuses,
                        Exac6aSignalInputs,
                        Exac6aSignalOutputs,
                        Exac6aMonitorableVariables,
                        Exac6aInitialValues>;

      /// Type of the manifest of the EXAC6A data
      using Exac6aManifest = ComponentManifest<Exac6aParameters,
                                               Exac6aBuses,
                                               Exac6aSignalInputs,
                                               Exac6aSignalOutputs,
                                               Exac6aMonitorableVariables,
                                               Exac6aInitialValues>;

      /// Units, symbols and descriptions of the EXAC6A data
      inline constexpr Exac6aManifest EXAC6A_MANIFEST{
          .class_name     = "Exac6a",
          .description    = "IEEE type AC6A alternator-rectifier excitation-system model",
          .parameters     = {{
              {Exac6aParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Exac6aParameters::Ka, "p.u.", "K_A", "Voltage-regulator gain"},
              {Exac6aParameters::Ta, "s", "T_A", "Voltage-regulator lag time constant"},
              {Exac6aParameters::Tk, "s", "T_K", "Voltage-regulator lead time constant"},
              {Exac6aParameters::Tb, "s", "T_B", "Lead-lag denominator time constant"},
              {Exac6aParameters::Tc, "s", "T_C", "Lead-lag numerator time constant"},
              {Exac6aParameters::VaMax, "p.u.", "V_A^{\\max}", "Maximum voltage-regulator output"},
              {Exac6aParameters::VaMin, "p.u.", "V_A^{\\min}", "Minimum voltage-regulator output"},
              {Exac6aParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum exciter field voltage at rated terminal voltage"},
              {Exac6aParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum exciter field voltage at rated terminal voltage"},
              {Exac6aParameters::Te, "s", "T_E", "Exciter time constant"},
              {Exac6aParameters::Kh, "p.u.", "K_H", "Field-current limiter gain"},
              {Exac6aParameters::Tj, "s", "T_J", "Field-current limiter lead time constant"},
              {Exac6aParameters::Th, "s", "T_H", "Field-current limiter lag time constant"},
              {Exac6aParameters::Vfelim, "p.u.", "V_\\mathrm{FE}^\\mathrm{lim}", "Exciter field-current limit"},
              {Exac6aParameters::Vhmax, "p.u.", "V_H^{\\max}", "Maximum field-current limiter output"},
              {Exac6aParameters::Kc, "p.u.", "K_C", "Rectifier loading factor"},
              {Exac6aParameters::Kd, "p.u.", "K_D", "Demagnetizing factor"},
              {Exac6aParameters::Ke, "p.u.", "K_E", "Exciter field resistance constant"},
              {Exac6aParameters::E1, "p.u.", "E_1", "First saturation voltage point"},
              {Exac6aParameters::SE1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
              {Exac6aParameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
              {Exac6aParameters::SE2, "p.u.", "S_E(E_2)", "Saturation coefficient at E2"},
          }},
          .buses          = {{
              {Exac6aBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Exac6aSignalInputs::speed, "Machine speed deviation"},
              {Exac6aSignalInputs::ifd, "Machine field current"},
              {Exac6aSignalInputs::vref, "Voltage-control reference"},
              {Exac6aSignalInputs::vs, "Stabilizer input signal"},
              {Exac6aSignalInputs::vuel, "Under-excitation limiter input"},
              {Exac6aSignalInputs::voel, "Over-excitation limiter input"},
          }},
          .outputs        = {{
              {Exac6aSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Exac6aMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Exac6aMonitorableVariables::ve, "p.u.", "Alternator voltage behind commutation"},
              {Exac6aMonitorableVariables::va, "p.u.", "Voltage-regulator output"},
              {Exac6aMonitorableVariables::vr, "p.u.", "Exciter field voltage"},
              {Exac6aMonitorableVariables::vfe, "p.u.", "Exciter field-current feedback"},
          }},
          .initial_values = {{
              {Exac6aInitialValues::efd, "p.u.", "Field-voltage output"},
              {Exac6aInitialValues::speed, "p.u.", "Machine speed deviation"},
              {Exac6aInitialValues::ifd, "p.u.", "Machine field current"},
              {Exac6aInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Exac6aInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {Exac6aInitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {Exac6aInitialValues::vref, "p.u.", "Voltage-control reference"},
              {Exac6aInitialValues::ve, "p.u.", "Alternator voltage behind commutation"},
          }},
      };

      static_assert(EXAC6A_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
