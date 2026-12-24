/**
 * @file BpaedData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the BPAED exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the BPAED exciter model.
      enum class BpaedParameters : size_t
      {
        mva,   ///< \f$S^\mathrm{rate}\f$ Machine power base
        Tr,    ///< \f$T_R\f$ Voltage transducer time constant
        Ka,    ///< \f$K_A\f$ Voltage-regulator gain
        Ta,    ///< \f$T_A\f$ Voltage-regulator time constant
        Ta1,   ///< \f$T_\mathrm{A1}\f$ Regulator output time constant
        Vrmax, ///< \f$V_R^{\max}\f$ Maximum voltage-regulator output
        Vrmin, ///< \f$V_R^{\min}\f$ Minimum voltage-regulator output
        Kp,    ///< \f$K_P\f$ Potential source gain
        Ki,    ///< \f$K_I\f$ Current source gain
        VbMax, ///< \f$V_B^{\max}\f$ Maximum exciter input
        Ke,    ///< \f$K_E\f$ Exciter field resistance constant
        Te,    ///< \f$T_E\f$ Exciter time constant
        Kf,    ///< \f$K_F\f$ Rate feedback gain
        Tf,    ///< \f$T_F\f$ Rate feedback time constant
      };

      /// Buses for the BPAED exciter model.
      enum class BpaedBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the BPAED exciter model.
      enum class BpaedSignalInputs : size_t
      {
        ir,   ///< Optional machine terminal current, real component signal ID
        ii,   ///< Optional machine terminal current, imaginary component signal ID
        ifd,  ///< Required machine field current signal ID
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional stabilizer input signal signal ID
      };

      /// Signal outputs for the BPAED exciter model.
      enum class BpaedSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class BpaedMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        vr,  ///< Voltage-regulator output
        vb,  ///< Limited exciter input
      };

      /// Initial values for the BPAED exciter model.
      enum class BpaedInitialValues : size_t
      {
        efd,  ///< Field-voltage output
        ir,   ///< Machine terminal current, real component
        ii,   ///< Machine terminal current, imaginary component
        ifd,  ///< Machine field current
        vs,   ///< Stabilizer input signal
        vref, ///< Voltage-control reference
      };

      /**
       * @brief Model data for BPAED: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Bpaed
       */
      template <typename real_type, typename index_type>
      using BpaedData =
          ComponentData<real_type,
                        index_type,
                        BpaedParameters,
                        BpaedBuses,
                        BpaedSignalInputs,
                        BpaedSignalOutputs,
                        BpaedMonitorableVariables,
                        BpaedInitialValues>;

      /// Type of the manifest of the BPAED data
      using BpaedManifest = ComponentManifest<BpaedParameters,
                                              BpaedBuses,
                                              BpaedSignalInputs,
                                              BpaedSignalOutputs,
                                              BpaedMonitorableVariables,
                                              BpaedInitialValues>;

      /// Units, symbols and descriptions of the BPAED data
      inline constexpr BpaedManifest BPAED_MANIFEST{
          .class_name     = "Bpaed",
          .description    = "BPA type ED SCPT excitation-system model",
          .parameters     = {{
              {BpaedParameters::mva, "MVA", "S^\\mathrm{rate}", "Machine power base"},
              {BpaedParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {BpaedParameters::Ka, "p.u.", "K_A", "Voltage-regulator gain"},
              {BpaedParameters::Ta, "s", "T_A", "Voltage-regulator time constant"},
              {BpaedParameters::Ta1, "s", "T_\\mathrm{A1}", "Regulator output time constant"},
              {BpaedParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum voltage-regulator output"},
              {BpaedParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum voltage-regulator output"},
              {BpaedParameters::Kp, "p.u.", "K_P", "Potential source gain"},
              {BpaedParameters::Ki, "p.u.", "K_I", "Current source gain"},
              {BpaedParameters::VbMax, "p.u.", "V_B^{\\max}", "Maximum exciter input"},
              {BpaedParameters::Ke, "p.u.", "K_E", "Exciter field resistance constant"},
              {BpaedParameters::Te, "s", "T_E", "Exciter time constant"},
              {BpaedParameters::Kf, "p.u.", "K_F", "Rate feedback gain"},
              {BpaedParameters::Tf, "s", "T_F", "Rate feedback time constant"},
          }},
          .buses          = {{
              {BpaedBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {BpaedSignalInputs::ir, "Machine terminal current, real component, system base"},
              {BpaedSignalInputs::ii, "Machine terminal current, imaginary component, system base"},
              {BpaedSignalInputs::ifd, "Machine field current"},
              {BpaedSignalInputs::vref, "Voltage-control reference"},
              {BpaedSignalInputs::vs, "Stabilizer input signal"},
          }},
          .outputs        = {{
              {BpaedSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {BpaedMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {BpaedMonitorableVariables::vr, "p.u.", "Voltage-regulator output"},
              {BpaedMonitorableVariables::vb, "p.u.", "Limited exciter input"},
          }},
          .initial_values = {{
              {BpaedInitialValues::efd, "p.u.", "Field-voltage output"},
              {BpaedInitialValues::ir, "p.u.", "Machine terminal current, real component"},
              {BpaedInitialValues::ii, "p.u.", "Machine terminal current, imaginary component"},
              {BpaedInitialValues::ifd, "p.u.", "Machine field current"},
              {BpaedInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {BpaedInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(BPAED_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
