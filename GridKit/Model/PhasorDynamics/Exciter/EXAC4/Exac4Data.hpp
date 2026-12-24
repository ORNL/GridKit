/**
 * @file Exac4Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the EXAC4 exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the EXAC4 exciter model.
      enum class Exac4Parameters : size_t
      {
        Tr,    ///< \f$T_R\f$ Voltage transducer time constant
        ViMax, ///< \f$V_I^{\max}\f$ Maximum voltage error
        ViMin, ///< \f$V_I^{\min}\f$ Minimum voltage error
        Tc,    ///< \f$T_C\f$ Lead-lag numerator time constant
        Tb,    ///< \f$T_B\f$ Lead-lag denominator time constant
        Ka,    ///< \f$K_A\f$ Voltage-regulator gain
        Ta,    ///< \f$T_A\f$ Voltage-regulator time constant
        Vrmax, ///< \f$V_R^{\max}\f$ Maximum field voltage at zero field current
        Vrmin, ///< \f$V_R^{\min}\f$ Minimum field voltage at zero field current
        Kc,    ///< \f$K_C\f$ Rectifier loading factor
      };

      /// Buses for the EXAC4 exciter model.
      enum class Exac4Buses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the EXAC4 exciter model.
      enum class Exac4SignalInputs : size_t
      {
        ifd,  ///< Optional machine field current signal ID
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional stabilizer input signal signal ID
        vuel, ///< Optional under-excitation limiter input signal ID
        voel, ///< Optional over-excitation limiter input signal ID
      };

      /// Signal outputs for the EXAC4 exciter model.
      enum class Exac4SignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Exac4MonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        vr,  ///< Voltage-regulator output
        vi,  ///< Limited voltage error
      };

      /// Initial values for the EXAC4 exciter model.
      enum class Exac4InitialValues : size_t
      {
        efd,  ///< Field-voltage output
        ifd,  ///< Machine field current
        vs,   ///< Stabilizer input signal
        vuel, ///< Under-excitation limiter input
        voel, ///< Over-excitation limiter input
        vref, ///< Voltage-control reference
      };

      /**
       * @brief Model data for EXAC4: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Exac4
       */
      template <typename real_type, typename index_type>
      using Exac4Data =
          ComponentData<real_type,
                        index_type,
                        Exac4Parameters,
                        Exac4Buses,
                        Exac4SignalInputs,
                        Exac4SignalOutputs,
                        Exac4MonitorableVariables,
                        Exac4InitialValues>;

      /// Type of the manifest of the EXAC4 data
      using Exac4Manifest = ComponentManifest<Exac4Parameters,
                                              Exac4Buses,
                                              Exac4SignalInputs,
                                              Exac4SignalOutputs,
                                              Exac4MonitorableVariables,
                                              Exac4InitialValues>;

      /// Units, symbols and descriptions of the EXAC4 data
      inline constexpr Exac4Manifest EXAC4_MANIFEST{
          .class_name     = "Exac4",
          .description    = "IEEE type AC4 alternator-supplied controlled-rectifier excitation-system model",
          .parameters     = {{
              {Exac4Parameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Exac4Parameters::ViMax, "p.u.", "V_I^{\\max}", "Maximum voltage error"},
              {Exac4Parameters::ViMin, "p.u.", "V_I^{\\min}", "Minimum voltage error"},
              {Exac4Parameters::Tc, "s", "T_C", "Lead-lag numerator time constant"},
              {Exac4Parameters::Tb, "s", "T_B", "Lead-lag denominator time constant"},
              {Exac4Parameters::Ka, "p.u.", "K_A", "Voltage-regulator gain"},
              {Exac4Parameters::Ta, "s", "T_A", "Voltage-regulator time constant"},
              {Exac4Parameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum field voltage at zero field current"},
              {Exac4Parameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum field voltage at zero field current"},
              {Exac4Parameters::Kc, "p.u.", "K_C", "Rectifier loading factor"},
          }},
          .buses          = {{
              {Exac4Buses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Exac4SignalInputs::ifd, "Machine field current"},
              {Exac4SignalInputs::vref, "Voltage-control reference"},
              {Exac4SignalInputs::vs, "Stabilizer input signal"},
              {Exac4SignalInputs::vuel, "Under-excitation limiter input"},
              {Exac4SignalInputs::voel, "Over-excitation limiter input"},
          }},
          .outputs        = {{
              {Exac4SignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Exac4MonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Exac4MonitorableVariables::vr, "p.u.", "Voltage-regulator output"},
              {Exac4MonitorableVariables::vi, "p.u.", "Limited voltage error"},
          }},
          .initial_values = {{
              {Exac4InitialValues::efd, "p.u.", "Field-voltage output"},
              {Exac4InitialValues::ifd, "p.u.", "Machine field current"},
              {Exac4InitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Exac4InitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {Exac4InitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {Exac4InitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(EXAC4_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
