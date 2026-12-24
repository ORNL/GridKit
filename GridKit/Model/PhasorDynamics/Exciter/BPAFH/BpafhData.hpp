/**
 * @file BpafhData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the BPAFH exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the BPAFH exciter model.
      enum class BpafhParameters : size_t
      {
        mva,   ///< \f$S^\mathrm{rate}\f$ Machine power base
        Rc,    ///< \f$R_C\f$ Load compensation resistance
        Xc,    ///< \f$X_C\f$ Load compensation reactance
        Tr,    ///< \f$T_R\f$ Voltage transducer time constant
        Tb,    ///< \f$T_B\f$ Lead-lag denominator time constant
        Tc,    ///< \f$T_C\f$ Lead-lag numerator time constant
        Ka,    ///< \f$K_A\f$ Voltage-regulator gain
        Ta,    ///< \f$T_A\f$ Voltage-regulator time constant
        VaMax, ///< \f$V_A^{\max}\f$ Maximum voltage-regulator output
        VaMin, ///< \f$V_A^{\min}\f$ Minimum voltage-regulator output
        Klv,   ///< \f$K_\mathrm{LV}\f$ Minimum field-voltage limiter gain
        Vlv,   ///< \f$V_\mathrm{LV}\f$ Minimum field voltage
        Te,    ///< \f$T_E\f$ Exciter time constant
        Kr,    ///< \f$K_R\f$ Field-voltage feedback gain
        Kf,    ///< \f$K_F\f$ Rate feedback gain below the break level
        Kn,    ///< \f$K_N\f$ Rate feedback gain above the break level
        Efdn,  ///< \f$E_\mathrm{fdn}\f$ Rate feedback break level
        Tf,    ///< \f$T_F\f$ Rate feedback time constant
        Kc,    ///< \f$K_C\f$ Rectifier loading factor
        Kd,    ///< \f$K_D\f$ Demagnetizing factor
        Ke,    ///< \f$K_E\f$ Exciter field resistance constant
        E1,    ///< \f$E_1\f$ First saturation voltage point
        SE1,   ///< \f$S_E(E_1)\f$ Saturation coefficient at E1
        E2,    ///< \f$E_2\f$ Second saturation voltage point
        SE2,   ///< \f$S_E(E_2)\f$ Saturation coefficient at E2
      };

      /// Buses for the BPAFH exciter model.
      enum class BpafhBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the BPAFH exciter model.
      enum class BpafhSignalInputs : size_t
      {
        ir,   ///< Optional machine terminal current, real component signal ID
        ii,   ///< Optional machine terminal current, imaginary component signal ID
        ifd,  ///< Optional machine field current signal ID
        vref, ///< Optional voltage-control reference signal ID
        vs,   ///< Optional stabilizer input signal signal ID
      };

      /// Signal outputs for the BPAFH exciter model.
      enum class BpafhSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class BpafhMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        ve,  ///< Alternator voltage behind commutation
        vr,  ///< Exciter field voltage
        vfe, ///< Exciter field-current feedback
      };

      /// Initial values for the BPAFH exciter model.
      enum class BpafhInitialValues : size_t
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
       * @brief Model data for BPAFH: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Bpafh
       */
      template <typename real_type, typename index_type>
      using BpafhData =
          ComponentData<real_type,
                        index_type,
                        BpafhParameters,
                        BpafhBuses,
                        BpafhSignalInputs,
                        BpafhSignalOutputs,
                        BpafhMonitorableVariables,
                        BpafhInitialValues>;

      /// Type of the manifest of the BPAFH data
      using BpafhManifest = ComponentManifest<BpafhParameters,
                                              BpafhBuses,
                                              BpafhSignalInputs,
                                              BpafhSignalOutputs,
                                              BpafhMonitorableVariables,
                                              BpafhInitialValues>;

      /// Units, symbols and descriptions of the BPAFH data
      inline constexpr BpafhManifest BPAFH_MANIFEST{
          .class_name     = "Bpafh",
          .description    = "BPA type FH WSCC type H (AC3) excitation-system model",
          .parameters     = {{
              {BpafhParameters::mva, "MVA", "S^\\mathrm{rate}", "Machine power base"},
              {BpafhParameters::Rc, "p.u.", "R_C", "Load compensation resistance"},
              {BpafhParameters::Xc, "p.u.", "X_C", "Load compensation reactance"},
              {BpafhParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {BpafhParameters::Tb, "s", "T_B", "Lead-lag denominator time constant"},
              {BpafhParameters::Tc, "s", "T_C", "Lead-lag numerator time constant"},
              {BpafhParameters::Ka, "p.u.", "K_A", "Voltage-regulator gain"},
              {BpafhParameters::Ta, "s", "T_A", "Voltage-regulator time constant"},
              {BpafhParameters::VaMax, "p.u.", "V_A^{\\max}", "Maximum voltage-regulator output"},
              {BpafhParameters::VaMin, "p.u.", "V_A^{\\min}", "Minimum voltage-regulator output"},
              {BpafhParameters::Klv, "p.u.", "K_\\mathrm{LV}", "Minimum field-voltage limiter gain"},
              {BpafhParameters::Vlv, "p.u.", "V_\\mathrm{LV}", "Minimum field voltage"},
              {BpafhParameters::Te, "s", "T_E", "Exciter time constant"},
              {BpafhParameters::Kr, "p.u.", "K_R", "Field-voltage feedback gain"},
              {BpafhParameters::Kf, "p.u.", "K_F", "Rate feedback gain below the break level"},
              {BpafhParameters::Kn, "p.u.", "K_N", "Rate feedback gain above the break level"},
              {BpafhParameters::Efdn, "p.u.", "E_\\mathrm{fdn}", "Rate feedback break level"},
              {BpafhParameters::Tf, "s", "T_F", "Rate feedback time constant"},
              {BpafhParameters::Kc, "p.u.", "K_C", "Rectifier loading factor"},
              {BpafhParameters::Kd, "p.u.", "K_D", "Demagnetizing factor"},
              {BpafhParameters::Ke, "p.u.", "K_E", "Exciter field resistance constant"},
              {BpafhParameters::E1, "p.u.", "E_1", "First saturation voltage point"},
              {BpafhParameters::SE1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
              {BpafhParameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
              {BpafhParameters::SE2, "p.u.", "S_E(E_2)", "Saturation coefficient at E2"},
          }},
          .buses          = {{
              {BpafhBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {BpafhSignalInputs::ir, "Machine terminal current, real component, system base"},
              {BpafhSignalInputs::ii, "Machine terminal current, imaginary component, system base"},
              {BpafhSignalInputs::ifd, "Machine field current"},
              {BpafhSignalInputs::vref, "Voltage-control reference"},
              {BpafhSignalInputs::vs, "Stabilizer input signal"},
          }},
          .outputs        = {{
              {BpafhSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {BpafhMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {BpafhMonitorableVariables::ve, "p.u.", "Alternator voltage behind commutation"},
              {BpafhMonitorableVariables::vr, "p.u.", "Exciter field voltage"},
              {BpafhMonitorableVariables::vfe, "p.u.", "Exciter field-current feedback"},
          }},
          .initial_values = {{
              {BpafhInitialValues::efd, "p.u.", "Field-voltage output"},
              {BpafhInitialValues::ir, "p.u.", "Machine terminal current, real component"},
              {BpafhInitialValues::ii, "p.u.", "Machine terminal current, imaginary component"},
              {BpafhInitialValues::ifd, "p.u.", "Machine field current"},
              {BpafhInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {BpafhInitialValues::vref, "p.u.", "Voltage-control reference"},
              {BpafhInitialValues::ve, "p.u.", "Alternator voltage behind commutation"},
          }},
      };

      static_assert(BPAFH_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
