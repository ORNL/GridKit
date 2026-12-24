/**
 * @file BpaffData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the BPAFF exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the BPAFF exciter model.
      enum class BpaffParameters : size_t
      {
        mva,   ///< \f$S^\mathrm{rate}\f$ Machine power base
        Rc,    ///< \f$R_C\f$ Load compensation resistance
        Xc,    ///< \f$X_C\f$ Load compensation reactance
        Tr,    ///< \f$T_R\f$ Voltage transducer time constant
        Tb,    ///< \f$T_B\f$ Lead-lag denominator time constant
        Tc,    ///< \f$T_C\f$ Lead-lag numerator time constant
        Ka,    ///< \f$K_A\f$ Voltage-amplifier gain
        Ta,    ///< \f$T_A\f$ Voltage-amplifier time constant
        VaMax, ///< \f$V_A^{\max}\f$ Maximum voltage-amplifier output
        VaMin, ///< \f$V_A^{\min}\f$ Minimum voltage-amplifier output
        Kb,    ///< \f$K_B\f$ Exciter field-current controller gain
        Vrmax, ///< \f$V_R^{\max}\f$ Maximum exciter field voltage
        Vrmin, ///< \f$V_R^{\min}\f$ Minimum exciter field voltage
        Te,    ///< \f$T_E\f$ Exciter time constant
        Kl,    ///< \f$K_L\f$ Exciter field-current limiter gain
        VLr,   ///< \f$V_\mathrm{lr}\f$ Exciter field-current limit reference
        Kh,    ///< \f$K_H\f$ Exciter field-current feedback gain
        Kf,    ///< \f$K_F\f$ Rate feedback gain
        Tf,    ///< \f$T_F\f$ Rate feedback time constant
        Kc,    ///< \f$K_C\f$ Rectifier loading factor
        Kd,    ///< \f$K_D\f$ Demagnetizing factor
        Ke,    ///< \f$K_E\f$ Exciter field resistance constant
        E1,    ///< \f$E_1\f$ First saturation voltage point
        SE1,   ///< \f$S_E(E_1)\f$ Saturation coefficient at E1
        E2,    ///< \f$E_2\f$ Second saturation voltage point
        SE2,   ///< \f$S_E(E_2)\f$ Saturation coefficient at E2
      };

      /// Buses for the BPAFF exciter model.
      enum class BpaffBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the BPAFF exciter model.
      enum class BpaffSignalInputs : size_t
      {
        ir,   ///< Optional machine terminal current, real component signal ID
        ii,   ///< Optional machine terminal current, imaginary component signal ID
        ifd,  ///< Optional machine field current signal ID
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional stabilizer input signal signal ID
      };

      /// Signal outputs for the BPAFF exciter model.
      enum class BpaffSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class BpaffMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        ve,  ///< Alternator voltage behind commutation
        vc,  ///< Filtered terminal voltage
        va,  ///< Voltage-amplifier output
        vr,  ///< Exciter field voltage
        vfe, ///< Exciter field-current feedback
      };

      /// Initial values for the BPAFF exciter model.
      enum class BpaffInitialValues : size_t
      {
        efd,  ///< Field-voltage output
        ir,   ///< Machine terminal current, real component
        ii,   ///< Machine terminal current, imaginary component
        ifd,  ///< Machine field current
        vs,   ///< Stabilizer input signal
        vref, ///< Voltage-control reference
        ve,   ///< Alternator voltage behind commutation
      };

      /**
       * @brief Model data for BPAFF: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Bpaff
       */
      template <typename real_type, typename index_type>
      using BpaffData =
          ComponentData<real_type,
                        index_type,
                        BpaffParameters,
                        BpaffBuses,
                        BpaffSignalInputs,
                        BpaffSignalOutputs,
                        BpaffMonitorableVariables,
                        BpaffInitialValues>;

      /// Type of the manifest of the BPAFF data
      using BpaffManifest = ComponentManifest<BpaffParameters,
                                              BpaffBuses,
                                              BpaffSignalInputs,
                                              BpaffSignalOutputs,
                                              BpaffMonitorableVariables,
                                              BpaffInitialValues>;

      /// Units, symbols and descriptions of the BPAFF data
      inline constexpr BpaffManifest BPAFF_MANIFEST{
          .class_name     = "Bpaff",
          .description    = "BPA type FF WSCC type F (AC2) excitation-system model",
          .parameters     = {{
              {BpaffParameters::mva, "MVA", "S^\\mathrm{rate}", "Machine power base"},
              {BpaffParameters::Rc, "p.u.", "R_C", "Load compensation resistance"},
              {BpaffParameters::Xc, "p.u.", "X_C", "Load compensation reactance"},
              {BpaffParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {BpaffParameters::Tb, "s", "T_B", "Lead-lag denominator time constant"},
              {BpaffParameters::Tc, "s", "T_C", "Lead-lag numerator time constant"},
              {BpaffParameters::Ka, "p.u.", "K_A", "Voltage-amplifier gain"},
              {BpaffParameters::Ta, "s", "T_A", "Voltage-amplifier time constant"},
              {BpaffParameters::VaMax, "p.u.", "V_A^{\\max}", "Maximum voltage-amplifier output"},
              {BpaffParameters::VaMin, "p.u.", "V_A^{\\min}", "Minimum voltage-amplifier output"},
              {BpaffParameters::Kb, "p.u.", "K_B", "Exciter field-current controller gain"},
              {BpaffParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum exciter field voltage"},
              {BpaffParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum exciter field voltage"},
              {BpaffParameters::Te, "s", "T_E", "Exciter time constant"},
              {BpaffParameters::Kl, "p.u.", "K_L", "Exciter field-current limiter gain"},
              {BpaffParameters::VLr, "p.u.", "V_\\mathrm{lr}", "Exciter field-current limit reference"},
              {BpaffParameters::Kh, "p.u.", "K_H", "Exciter field-current feedback gain"},
              {BpaffParameters::Kf, "p.u.", "K_F", "Rate feedback gain"},
              {BpaffParameters::Tf, "s", "T_F", "Rate feedback time constant"},
              {BpaffParameters::Kc, "p.u.", "K_C", "Rectifier loading factor"},
              {BpaffParameters::Kd, "p.u.", "K_D", "Demagnetizing factor"},
              {BpaffParameters::Ke, "p.u.", "K_E", "Exciter field resistance constant"},
              {BpaffParameters::E1, "p.u.", "E_1", "First saturation voltage point"},
              {BpaffParameters::SE1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
              {BpaffParameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
              {BpaffParameters::SE2, "p.u.", "S_E(E_2)", "Saturation coefficient at E2"},
          }},
          .buses          = {{
              {BpaffBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {BpaffSignalInputs::ir, "Machine terminal current, real component, system base"},
              {BpaffSignalInputs::ii, "Machine terminal current, imaginary component, system base"},
              {BpaffSignalInputs::ifd, "Machine field current"},
              {BpaffSignalInputs::vref, "Voltage-control reference"},
              {BpaffSignalInputs::vs, "Stabilizer input signal"},
          }},
          .outputs        = {{
              {BpaffSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {BpaffMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {BpaffMonitorableVariables::ve, "p.u.", "Alternator voltage behind commutation"},
              {BpaffMonitorableVariables::vc, "p.u.", "Filtered terminal voltage"},
              {BpaffMonitorableVariables::va, "p.u.", "Voltage-amplifier output"},
              {BpaffMonitorableVariables::vr, "p.u.", "Exciter field voltage"},
              {BpaffMonitorableVariables::vfe, "p.u.", "Exciter field-current feedback"},
          }},
          .initial_values = {{
              {BpaffInitialValues::efd, "p.u.", "Field-voltage output"},
              {BpaffInitialValues::ir, "p.u.", "Machine terminal current, real component"},
              {BpaffInitialValues::ii, "p.u.", "Machine terminal current, imaginary component"},
              {BpaffInitialValues::ifd, "p.u.", "Machine field current"},
              {BpaffInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {BpaffInitialValues::vref, "p.u.", "Voltage-control reference"},
              {BpaffInitialValues::ve, "p.u.", "Alternator voltage behind commutation"},
          }},
      };

      static_assert(BPAFF_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
