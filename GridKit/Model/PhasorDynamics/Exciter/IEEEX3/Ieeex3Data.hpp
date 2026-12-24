/**
 * @file Ieeex3Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the IEEEX3 exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the IEEEX3 exciter model.
      enum class Ieeex3Parameters : size_t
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
        VbMax, ///< \f$V_B^{\max}\f$ Maximum source voltage
        Ke,    ///< \f$K_E\f$ Exciter field resistance constant
      };

      /// Buses for the IEEEX3 exciter model.
      enum class Ieeex3Buses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the IEEEX3 exciter model.
      enum class Ieeex3SignalInputs : size_t
      {
        ir,   ///< Optional machine terminal current, real component signal ID
        ii,   ///< Optional machine terminal current, imaginary component signal ID
        ifd,  ///< Required machine field current signal ID
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional stabilizer input signal signal ID
        vuel, ///< Optional under-excitation limiter input signal ID
        voel, ///< Optional over-excitation limiter input signal ID
      };

      /// Signal outputs for the IEEEX3 exciter model.
      enum class Ieeex3SignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Ieeex3MonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        vr,  ///< Voltage-regulator output
        vb,  ///< Limited source voltage
      };

      /// Initial values for the IEEEX3 exciter model.
      enum class Ieeex3InitialValues : size_t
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
       * @brief Model data for IEEEX3: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Ieeex3
       */
      template <typename real_type, typename index_type>
      using Ieeex3Data =
          ComponentData<real_type,
                        index_type,
                        Ieeex3Parameters,
                        Ieeex3Buses,
                        Ieeex3SignalInputs,
                        Ieeex3SignalOutputs,
                        Ieeex3MonitorableVariables,
                        Ieeex3InitialValues>;

      /// Type of the manifest of the IEEEX3 data
      using Ieeex3Manifest = ComponentManifest<Ieeex3Parameters,
                                               Ieeex3Buses,
                                               Ieeex3SignalInputs,
                                               Ieeex3SignalOutputs,
                                               Ieeex3MonitorableVariables,
                                               Ieeex3InitialValues>;

      /// Units, symbols and descriptions of the IEEEX3 data
      inline constexpr Ieeex3Manifest IEEEX3_MANIFEST{
          .class_name     = "Ieeex3",
          .description    = "IEEE type 3 compound-source static excitation-system model with a limited source voltage",
          .parameters     = {{
              {Ieeex3Parameters::mva, "MVA", "S^\\mathrm{rate}", "Machine power base"},
              {Ieeex3Parameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Ieeex3Parameters::Ka, "p.u.", "K_A", "Voltage-regulator gain"},
              {Ieeex3Parameters::Ta, "s", "T_A", "Voltage-regulator time constant"},
              {Ieeex3Parameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum voltage-regulator output"},
              {Ieeex3Parameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum voltage-regulator output"},
              {Ieeex3Parameters::Te, "s", "T_E", "Exciter time constant"},
              {Ieeex3Parameters::Kf, "p.u.", "K_F", "Rate feedback gain"},
              {Ieeex3Parameters::Tf, "s", "T_F", "Rate feedback time constant"},
              {Ieeex3Parameters::Kp, "p.u.", "K_P", "Potential source gain"},
              {Ieeex3Parameters::Ki, "p.u.", "K_I", "Current source gain"},
              {Ieeex3Parameters::VbMax, "p.u.", "V_B^{\\max}", "Maximum source voltage"},
              {Ieeex3Parameters::Ke, "p.u.", "K_E", "Exciter field resistance constant"},
          }},
          .buses          = {{
              {Ieeex3Buses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Ieeex3SignalInputs::ir, "Machine terminal current, real component, system base"},
              {Ieeex3SignalInputs::ii, "Machine terminal current, imaginary component, system base"},
              {Ieeex3SignalInputs::ifd, "Machine field current"},
              {Ieeex3SignalInputs::vref, "Voltage-control reference"},
              {Ieeex3SignalInputs::vs, "Stabilizer input signal"},
              {Ieeex3SignalInputs::vuel, "Under-excitation limiter input"},
              {Ieeex3SignalInputs::voel, "Over-excitation limiter input"},
          }},
          .outputs        = {{
              {Ieeex3SignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Ieeex3MonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Ieeex3MonitorableVariables::vr, "p.u.", "Voltage-regulator output"},
              {Ieeex3MonitorableVariables::vb, "p.u.", "Limited source voltage"},
          }},
          .initial_values = {{
              {Ieeex3InitialValues::efd, "p.u.", "Field-voltage output"},
              {Ieeex3InitialValues::ir, "p.u.", "Machine terminal current, real component"},
              {Ieeex3InitialValues::ii, "p.u.", "Machine terminal current, imaginary component"},
              {Ieeex3InitialValues::ifd, "p.u.", "Machine field current"},
              {Ieeex3InitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Ieeex3InitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {Ieeex3InitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {Ieeex3InitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(IEEEX3_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
