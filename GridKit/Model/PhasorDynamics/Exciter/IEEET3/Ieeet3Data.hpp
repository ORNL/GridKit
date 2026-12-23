/**
 * @file Ieeet3Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the IEEET3 exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the IEEET3 exciter model.
      enum class Ieeet3Parameters : size_t
      {
        mva,   ///< \f$S^\mathrm{rate}\f$ Machine power base
        Tr,    ///< \f$T_R\f$ Voltage transducer time constant
        Ka,    ///< \f$K_A\f$ Voltage-regulator gain
        Ta,    ///< \f$T_A\f$ Voltage-regulator time constant
        Vrmax, ///< \f$V_R^{\max}\f$ Maximum voltage-regulator output
        Vrmin, ///< \f$V_R^{\min}\f$ Minimum voltage-regulator output
        Te,    ///< \f$T_E\f$ Exciter time constant
        Kf,    ///< \f$K_F\f$ Rate feedback gain
        Tf,    ///< \f$T_F\f$ Rate feedback time constant
        Kp,    ///< \f$K_P\f$ Potential source gain
        Ki,    ///< \f$K_I\f$ Current source gain
        VbMax, ///< \f$V_B^{\max}\f$ Maximum exciter input
        Ke,    ///< \f$K_E\f$ Exciter field resistance constant
      };

      /// Buses for the IEEET3 exciter model.
      enum class Ieeet3Buses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the IEEET3 exciter model.
      enum class Ieeet3SignalInputs : size_t
      {
        ir,   ///< Optional machine terminal current, real component signal ID
        ii,   ///< Optional machine terminal current, imaginary component signal ID
        ifd,  ///< Required machine field current signal ID
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional stabilizer input signal signal ID
        vuel, ///< Optional under-excitation limiter input signal ID
        voel, ///< Optional over-excitation limiter input signal ID
      };

      /// Signal outputs for the IEEET3 exciter model.
      enum class Ieeet3SignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Ieeet3MonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        vr,  ///< Voltage-regulator output
        vb,  ///< Limited exciter input
      };

      /// Initial values for the IEEET3 exciter model.
      enum class Ieeet3InitialValues : size_t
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
       * @brief Model data for IEEET3: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Ieeet3
       */
      template <typename real_type, typename index_type>
      using Ieeet3Data =
          ComponentData<real_type,
                        index_type,
                        Ieeet3Parameters,
                        Ieeet3Buses,
                        Ieeet3SignalInputs,
                        Ieeet3SignalOutputs,
                        Ieeet3MonitorableVariables,
                        Ieeet3InitialValues>;

      /// Type of the manifest of the IEEET3 data
      using Ieeet3Manifest = ComponentManifest<Ieeet3Parameters,
                                               Ieeet3Buses,
                                               Ieeet3SignalInputs,
                                               Ieeet3SignalOutputs,
                                               Ieeet3MonitorableVariables,
                                               Ieeet3InitialValues>;

      /// Units, symbols and descriptions of the IEEET3 data
      inline constexpr Ieeet3Manifest IEEET3_MANIFEST{
          .class_name     = "Ieeet3",
          .description    = "IEEE type 3 compound-source static excitation-system model",
          .parameters     = {{
              {Ieeet3Parameters::mva, "MVA", "S^\\mathrm{rate}", "Machine power base"},
              {Ieeet3Parameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Ieeet3Parameters::Ka, "p.u.", "K_A", "Voltage-regulator gain"},
              {Ieeet3Parameters::Ta, "s", "T_A", "Voltage-regulator time constant"},
              {Ieeet3Parameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum voltage-regulator output"},
              {Ieeet3Parameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum voltage-regulator output"},
              {Ieeet3Parameters::Te, "s", "T_E", "Exciter time constant"},
              {Ieeet3Parameters::Kf, "p.u.", "K_F", "Rate feedback gain"},
              {Ieeet3Parameters::Tf, "s", "T_F", "Rate feedback time constant"},
              {Ieeet3Parameters::Kp, "p.u.", "K_P", "Potential source gain"},
              {Ieeet3Parameters::Ki, "p.u.", "K_I", "Current source gain"},
              {Ieeet3Parameters::VbMax, "p.u.", "V_B^{\\max}", "Maximum exciter input"},
              {Ieeet3Parameters::Ke, "p.u.", "K_E", "Exciter field resistance constant"},
          }},
          .buses          = {{
              {Ieeet3Buses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Ieeet3SignalInputs::ir, "Machine terminal current, real component, system base"},
              {Ieeet3SignalInputs::ii, "Machine terminal current, imaginary component, system base"},
              {Ieeet3SignalInputs::ifd, "Machine field current"},
              {Ieeet3SignalInputs::vref, "Voltage-control reference"},
              {Ieeet3SignalInputs::vs, "Stabilizer input signal"},
              {Ieeet3SignalInputs::vuel, "Under-excitation limiter input"},
              {Ieeet3SignalInputs::voel, "Over-excitation limiter input"},
          }},
          .outputs        = {{
              {Ieeet3SignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Ieeet3MonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Ieeet3MonitorableVariables::vr, "p.u.", "Voltage-regulator output"},
              {Ieeet3MonitorableVariables::vb, "p.u.", "Limited exciter input"},
          }},
          .initial_values = {{
              {Ieeet3InitialValues::efd, "p.u.", "Field-voltage output"},
              {Ieeet3InitialValues::ir, "p.u.", "Machine terminal current, real component"},
              {Ieeet3InitialValues::ii, "p.u.", "Machine terminal current, imaginary component"},
              {Ieeet3InitialValues::ifd, "p.u.", "Machine field current"},
              {Ieeet3InitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Ieeet3InitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {Ieeet3InitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {Ieeet3InitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(IEEET3_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
