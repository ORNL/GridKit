/**
 * @file BpaflData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the BPAFL exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the BPAFL exciter model.
      enum class BpaflParameters : size_t
      {
        mva,       ///< \f$S^\mathrm{rate}\f$ Machine power base
        Rc,        ///< \f$R_C\f$ Load compensation resistance
        Xc,        ///< \f$X_C\f$ Load compensation reactance
        Tr,        ///< \f$T_R\f$ Voltage transducer time constant
        ViMax,     ///< \f$V_I^{\max}\f$ Maximum voltage error
        ViMin,     ///< \f$V_I^{\min}\f$ Minimum voltage error
        Kj,        ///< \f$K_J\f$ Voltage-regulator gain
        Tb,        ///< \f$T_B\f$ Lead-lag denominator time constant
        Tc,        ///< \f$T_C\f$ Lead-lag numerator time constant
        Ka,        ///< \f$K_A\f$ Inner regulator gain
        Ta,        ///< \f$T_A\f$ Inner regulator time constant
        Vrmax,     ///< \f$V_R^{\max}\f$ Maximum inner regulator output
        Vrmin,     ///< \f$V_R^{\min}\f$ Minimum inner regulator output
        Kg,        ///< \f$K_G\f$ Field-voltage feedback gain
        VgMax,     ///< \f$V_G^{\max}\f$ Maximum field-voltage feedback
        Efdmax,    ///< \f$E_\mathrm{fd}^{\max}\f$ Maximum field voltage
        Kp,        ///< \f$K_P\f$ Potential source gain
        ThetaPDeg, ///< \f$\theta_P\f$ Potential source phase angle
        Ki,        ///< \f$K_I\f$ Current source gain
        Xl,        ///< \f$X_L\f$ Potential source reactance
        Kc,        ///< \f$K_C\f$ Rectifier loading factor
      };

      /// Buses for the BPAFL exciter model.
      enum class BpaflBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the BPAFL exciter model.
      enum class BpaflSignalInputs : size_t
      {
        ir,   ///< Optional machine terminal current, real component signal ID
        ii,   ///< Optional machine terminal current, imaginary component signal ID
        ifd,  ///< Optional machine field current signal ID
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional stabilizer input signal signal ID
      };

      /// Signal outputs for the BPAFL exciter model.
      enum class BpaflSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class BpaflMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        vr,  ///< Inner regulator output
        vb,  ///< Rectified source voltage
        vi,  ///< Limited voltage error
      };

      /// Initial values for the BPAFL exciter model.
      enum class BpaflInitialValues : size_t
      {
        efd,  ///< Field-voltage output
        ir,   ///< Machine terminal current, real component
        ii,   ///< Machine terminal current, imaginary component
        ifd,  ///< Machine field current
        vs,   ///< Stabilizer input signal
        vref, ///< Voltage-control reference
      };

      /**
       * @brief Model data for BPAFL: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Bpafl
       */
      template <typename real_type, typename index_type>
      using BpaflData =
          ComponentData<real_type,
                        index_type,
                        BpaflParameters,
                        BpaflBuses,
                        BpaflSignalInputs,
                        BpaflSignalOutputs,
                        BpaflMonitorableVariables,
                        BpaflInitialValues>;

      /// Type of the manifest of the BPAFL data
      using BpaflManifest = ComponentManifest<BpaflParameters,
                                              BpaflBuses,
                                              BpaflSignalInputs,
                                              BpaflSignalOutputs,
                                              BpaflMonitorableVariables,
                                              BpaflInitialValues>;

      /// Units, symbols and descriptions of the BPAFL data
      inline constexpr BpaflManifest BPAFL_MANIFEST{
          .class_name     = "Bpafl",
          .description    = "BPA type FL WSCC type L (ST3) excitation-system model",
          .parameters     = {{
              {BpaflParameters::mva, "MVA", "S^\\mathrm{rate}", "Machine power base"},
              {BpaflParameters::Rc, "p.u.", "R_C", "Load compensation resistance"},
              {BpaflParameters::Xc, "p.u.", "X_C", "Load compensation reactance"},
              {BpaflParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {BpaflParameters::ViMax, "p.u.", "V_I^{\\max}", "Maximum voltage error"},
              {BpaflParameters::ViMin, "p.u.", "V_I^{\\min}", "Minimum voltage error"},
              {BpaflParameters::Kj, "p.u.", "K_J", "Voltage-regulator gain"},
              {BpaflParameters::Tb, "s", "T_B", "Lead-lag denominator time constant"},
              {BpaflParameters::Tc, "s", "T_C", "Lead-lag numerator time constant"},
              {BpaflParameters::Ka, "p.u.", "K_A", "Inner regulator gain"},
              {BpaflParameters::Ta, "s", "T_A", "Inner regulator time constant"},
              {BpaflParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum inner regulator output"},
              {BpaflParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum inner regulator output"},
              {BpaflParameters::Kg, "p.u.", "K_G", "Field-voltage feedback gain"},
              {BpaflParameters::VgMax, "p.u.", "V_G^{\\max}", "Maximum field-voltage feedback"},
              {BpaflParameters::Efdmax, "p.u.", "E_\\mathrm{fd}^{\\max}", "Maximum field voltage"},
              {BpaflParameters::Kp, "p.u.", "K_P", "Potential source gain"},
              {BpaflParameters::ThetaPDeg, "deg", "\\theta_P", "Potential source phase angle"},
              {BpaflParameters::Ki, "p.u.", "K_I", "Current source gain"},
              {BpaflParameters::Xl, "p.u.", "X_L", "Potential source reactance"},
              {BpaflParameters::Kc, "p.u.", "K_C", "Rectifier loading factor"},
          }},
          .buses          = {{
              {BpaflBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {BpaflSignalInputs::ir, "Machine terminal current, real component, system base"},
              {BpaflSignalInputs::ii, "Machine terminal current, imaginary component, system base"},
              {BpaflSignalInputs::ifd, "Machine field current"},
              {BpaflSignalInputs::vref, "Voltage-control reference"},
              {BpaflSignalInputs::vs, "Stabilizer input signal"},
          }},
          .outputs        = {{
              {BpaflSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {BpaflMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {BpaflMonitorableVariables::vr, "p.u.", "Inner regulator output"},
              {BpaflMonitorableVariables::vb, "p.u.", "Rectified source voltage"},
              {BpaflMonitorableVariables::vi, "p.u.", "Limited voltage error"},
          }},
          .initial_values = {{
              {BpaflInitialValues::efd, "p.u.", "Field-voltage output"},
              {BpaflInitialValues::ir, "p.u.", "Machine terminal current, real component"},
              {BpaflInitialValues::ii, "p.u.", "Machine terminal current, imaginary component"},
              {BpaflInitialValues::ifd, "p.u.", "Machine field current"},
              {BpaflInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {BpaflInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(BPAFL_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
