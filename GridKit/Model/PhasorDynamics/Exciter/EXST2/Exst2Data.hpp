/**
 * @file Exst2Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the EXST2 exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the EXST2 exciter model.
      enum class Exst2Parameters : size_t
      {
        mva,    ///< \f$S^\mathrm{rate}\f$ Machine power base
        Tr,     ///< \f$T_R\f$ Voltage transducer time constant
        Ka,     ///< \f$K_A\f$ Voltage-regulator gain
        Ta,     ///< \f$T_A\f$ Voltage-regulator time constant
        Vrmax,  ///< \f$V_R^{\max}\f$ Maximum voltage-regulator output
        Vrmin,  ///< \f$V_R^{\min}\f$ Minimum voltage-regulator output
        Ke,     ///< \f$K_E\f$ Exciter field resistance constant
        Te,     ///< \f$T_E\f$ Exciter time constant
        Kf,     ///< \f$K_F\f$ Rate feedback gain
        Tf,     ///< \f$T_F\f$ Rate feedback time constant
        Kp,     ///< \f$K_P\f$ Potential source gain
        Ki,     ///< \f$K_I\f$ Current source gain
        Kc,     ///< \f$K_C\f$ Rectifier loading factor
        Efdmax, ///< \f$E_\mathrm{fd}^{\max}\f$ Maximum field voltage
        Tb,     ///< \f$T_B\f$ Lead-lag denominator time constant
        Tc,     ///< \f$T_C\f$ Lead-lag numerator time constant
      };

      /// Buses for the EXST2 exciter model.
      enum class Exst2Buses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the EXST2 exciter model.
      enum class Exst2SignalInputs : size_t
      {
        ir,   ///< Optional machine terminal current, real component signal ID
        ii,   ///< Optional machine terminal current, imaginary component signal ID
        ifd,  ///< Optional machine field current signal ID
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional stabilizer input signal signal ID
        vuel, ///< Optional under-excitation limiter input signal ID
        voel, ///< Optional over-excitation limiter input signal ID
      };

      /// Signal outputs for the EXST2 exciter model.
      enum class Exst2SignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Exst2MonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        vr,  ///< Voltage-regulator output
        vb,  ///< Rectified source voltage
      };

      /// Initial values for the EXST2 exciter model.
      enum class Exst2InitialValues : size_t
      {
        efd,  ///< Field-voltage output
        ir,   ///< Machine terminal current, real component
        ii,   ///< Machine terminal current, imaginary component
        ifd,  ///< Machine field current
        vs,   ///< Stabilizer input signal
        vuel, ///< Under-excitation limiter input
        voel, ///< Over-excitation limiter input
        vref, ///< Voltage-control reference
      };

      /**
       * @brief Model data for EXST2: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Exst2
       */
      template <typename real_type, typename index_type>
      using Exst2Data =
          ComponentData<real_type,
                        index_type,
                        Exst2Parameters,
                        Exst2Buses,
                        Exst2SignalInputs,
                        Exst2SignalOutputs,
                        Exst2MonitorableVariables,
                        Exst2InitialValues>;

      /// Type of the manifest of the EXST2 data
      using Exst2Manifest = ComponentManifest<Exst2Parameters,
                                              Exst2Buses,
                                              Exst2SignalInputs,
                                              Exst2SignalOutputs,
                                              Exst2MonitorableVariables,
                                              Exst2InitialValues>;

      /// Units, symbols and descriptions of the EXST2 data
      inline constexpr Exst2Manifest EXST2_MANIFEST{
          .class_name     = "Exst2",
          .description    = "IEEE type ST2 compound-source static excitation-system model",
          .parameters     = {{
              {Exst2Parameters::mva, "MVA", "S^\\mathrm{rate}", "Machine power base"},
              {Exst2Parameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Exst2Parameters::Ka, "p.u.", "K_A", "Voltage-regulator gain"},
              {Exst2Parameters::Ta, "s", "T_A", "Voltage-regulator time constant"},
              {Exst2Parameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum voltage-regulator output"},
              {Exst2Parameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum voltage-regulator output"},
              {Exst2Parameters::Ke, "p.u.", "K_E", "Exciter field resistance constant"},
              {Exst2Parameters::Te, "s", "T_E", "Exciter time constant"},
              {Exst2Parameters::Kf, "p.u.", "K_F", "Rate feedback gain"},
              {Exst2Parameters::Tf, "s", "T_F", "Rate feedback time constant"},
              {Exst2Parameters::Kp, "p.u.", "K_P", "Potential source gain"},
              {Exst2Parameters::Ki, "p.u.", "K_I", "Current source gain"},
              {Exst2Parameters::Kc, "p.u.", "K_C", "Rectifier loading factor"},
              {Exst2Parameters::Efdmax, "p.u.", "E_\\mathrm{fd}^{\\max}", "Maximum field voltage"},
              {Exst2Parameters::Tb, "s", "T_B", "Lead-lag denominator time constant"},
              {Exst2Parameters::Tc, "s", "T_C", "Lead-lag numerator time constant"},
          }},
          .buses          = {{
              {Exst2Buses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Exst2SignalInputs::ir, "Machine terminal current, real component, system base"},
              {Exst2SignalInputs::ii, "Machine terminal current, imaginary component, system base"},
              {Exst2SignalInputs::ifd, "Machine field current"},
              {Exst2SignalInputs::vref, "Voltage-control reference"},
              {Exst2SignalInputs::vs, "Stabilizer input signal"},
              {Exst2SignalInputs::vuel, "Under-excitation limiter input"},
              {Exst2SignalInputs::voel, "Over-excitation limiter input"},
          }},
          .outputs        = {{
              {Exst2SignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Exst2MonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Exst2MonitorableVariables::vr, "p.u.", "Voltage-regulator output"},
              {Exst2MonitorableVariables::vb, "p.u.", "Rectified source voltage"},
          }},
          .initial_values = {{
              {Exst2InitialValues::efd, "p.u.", "Field-voltage output"},
              {Exst2InitialValues::ir, "p.u.", "Machine terminal current, real component"},
              {Exst2InitialValues::ii, "p.u.", "Machine terminal current, imaginary component"},
              {Exst2InitialValues::ifd, "p.u.", "Machine field current"},
              {Exst2InitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Exst2InitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {Exst2InitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {Exst2InitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(EXST2_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
