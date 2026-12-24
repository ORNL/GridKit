/**
 * @file BpafdData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the BPAFD exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the BPAFD exciter model.
      enum class BpafdParameters : size_t
      {
        mva,    ///< \f$S^\mathrm{rate}\f$ Machine power base
        Rc,     ///< \f$R_C\f$ Load compensation resistance
        Xc,     ///< \f$X_C\f$ Load compensation reactance
        Tr,     ///< \f$T_R\f$ Voltage transducer time constant
        Ka,     ///< \f$K_A\f$ Voltage-regulator gain
        Ta,     ///< \f$T_A\f$ Voltage-regulator time constant
        Vrmax,  ///< \f$V_R^{\max}\f$ Maximum voltage-regulator output
        Vrmin,  ///< \f$V_R^{\min}\f$ Minimum voltage-regulator output
        Ke,     ///< \f$K_E\f$ Exciter field resistance constant
        Te,     ///< \f$T_E\f$ Exciter time constant
        Efdmax, ///< \f$E_\mathrm{fd}^{\max}\f$ Maximum field voltage
        Kf,     ///< \f$K_F\f$ Rate feedback gain
        Tf,     ///< \f$T_F\f$ Rate feedback time constant
        Kp,     ///< \f$K_P\f$ Potential source gain
        Ki,     ///< \f$K_I\f$ Current source gain
        Kc,     ///< \f$K_C\f$ Rectifier loading factor
      };

      /// Buses for the BPAFD exciter model.
      enum class BpafdBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the BPAFD exciter model.
      enum class BpafdSignalInputs : size_t
      {
        ir,   ///< Optional machine terminal current, real component signal ID
        ii,   ///< Optional machine terminal current, imaginary component signal ID
        ifd,  ///< Optional machine field current signal ID
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional stabilizer input signal signal ID
      };

      /// Signal outputs for the BPAFD exciter model.
      enum class BpafdSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class BpafdMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        vr,  ///< Voltage-regulator output
        vb,  ///< Rectified source voltage
      };

      /// Initial values for the BPAFD exciter model.
      enum class BpafdInitialValues : size_t
      {
        efd,  ///< Field-voltage output
        ir,   ///< Machine terminal current, real component
        ii,   ///< Machine terminal current, imaginary component
        ifd,  ///< Machine field current
        vs,   ///< Stabilizer input signal
        vref, ///< Voltage-control reference
      };

      /**
       * @brief Model data for BPAFD: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Bpafd
       */
      template <typename real_type, typename index_type>
      using BpafdData =
          ComponentData<real_type,
                        index_type,
                        BpafdParameters,
                        BpafdBuses,
                        BpafdSignalInputs,
                        BpafdSignalOutputs,
                        BpafdMonitorableVariables,
                        BpafdInitialValues>;

      /// Type of the manifest of the BPAFD data
      using BpafdManifest = ComponentManifest<BpafdParameters,
                                              BpafdBuses,
                                              BpafdSignalInputs,
                                              BpafdSignalOutputs,
                                              BpafdMonitorableVariables,
                                              BpafdInitialValues>;

      /// Units, symbols and descriptions of the BPAFD data
      inline constexpr BpafdManifest BPAFD_MANIFEST{
          .class_name     = "Bpafd",
          .description    = "BPA type FD WSCC type D (ST2) excitation-system model",
          .parameters     = {{
              {BpafdParameters::mva, "MVA", "S^\\mathrm{rate}", "Machine power base"},
              {BpafdParameters::Rc, "p.u.", "R_C", "Load compensation resistance"},
              {BpafdParameters::Xc, "p.u.", "X_C", "Load compensation reactance"},
              {BpafdParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {BpafdParameters::Ka, "p.u.", "K_A", "Voltage-regulator gain"},
              {BpafdParameters::Ta, "s", "T_A", "Voltage-regulator time constant"},
              {BpafdParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum voltage-regulator output"},
              {BpafdParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum voltage-regulator output"},
              {BpafdParameters::Ke, "p.u.", "K_E", "Exciter field resistance constant"},
              {BpafdParameters::Te, "s", "T_E", "Exciter time constant"},
              {BpafdParameters::Efdmax, "p.u.", "E_\\mathrm{fd}^{\\max}", "Maximum field voltage"},
              {BpafdParameters::Kf, "p.u.", "K_F", "Rate feedback gain"},
              {BpafdParameters::Tf, "s", "T_F", "Rate feedback time constant"},
              {BpafdParameters::Kp, "p.u.", "K_P", "Potential source gain"},
              {BpafdParameters::Ki, "p.u.", "K_I", "Current source gain"},
              {BpafdParameters::Kc, "p.u.", "K_C", "Rectifier loading factor"},
          }},
          .buses          = {{
              {BpafdBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {BpafdSignalInputs::ir, "Machine terminal current, real component, system base"},
              {BpafdSignalInputs::ii, "Machine terminal current, imaginary component, system base"},
              {BpafdSignalInputs::ifd, "Machine field current"},
              {BpafdSignalInputs::vref, "Voltage-control reference"},
              {BpafdSignalInputs::vs, "Stabilizer input signal"},
          }},
          .outputs        = {{
              {BpafdSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {BpafdMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {BpafdMonitorableVariables::vr, "p.u.", "Voltage-regulator output"},
              {BpafdMonitorableVariables::vb, "p.u.", "Rectified source voltage"},
          }},
          .initial_values = {{
              {BpafdInitialValues::efd, "p.u.", "Field-voltage output"},
              {BpafdInitialValues::ir, "p.u.", "Machine terminal current, real component"},
              {BpafdInitialValues::ii, "p.u.", "Machine terminal current, imaginary component"},
              {BpafdInitialValues::ifd, "p.u.", "Machine field current"},
              {BpafdInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {BpafdInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(BPAFD_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
