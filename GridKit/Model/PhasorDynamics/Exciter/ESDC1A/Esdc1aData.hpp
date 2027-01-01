/**
 * @file Esdc1aData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the ESDC1A exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the ESDC1A exciter model. Every parameter is
      /// optional and retains its documented default when omitted.
      enum class Esdc1aParameters : size_t
      {
        Tr,     ///< \f$T_R\f$ Voltage transducer time constant [sec]
        Ka,     ///< \f$K_A\f$ Voltage-regulator gain [p.u.]
        Ta,     ///< \f$T_A\f$ Voltage-regulator time constant [sec]
        Tb,     ///< \f$T_B\f$ Input lead-lag denominator time constant [sec]
        Tc,     ///< \f$T_C\f$ Input lead-lag numerator time constant [sec]
        Vrmax,  ///< \f$V_R^{\max}\f$ Maximum voltage-regulator output [p.u.]
        Vrmin,  ///< \f$V_R^{\min}\f$ Minimum voltage-regulator output [p.u.]
        Ke,     ///< \f$K_E\f$ Exciter constant [p.u.]
        Te,     ///< \f$T_E\f$ Exciter time constant [sec]
        Kf,     ///< \f$K_F\f$ Stabilizing feedback gain [p.u.]
        Tf1,    ///< \f$T_{F1}\f$ Stabilizing feedback time constant [sec]
        Spdmlt, ///< \f$s_{\mathrm{spd}}\f$ Field-voltage speed-multiplier flag [boolean]
        E1,     ///< \f$E_1\f$ First saturation voltage point [p.u.]
        Se1,    ///< \f$S_E(E_1)\f$ Saturation coefficient at \f$E_1\f$ [p.u.]
        E2,     ///< \f$E_2\f$ Second saturation voltage point [p.u.]
        Se2,    ///< \f$S_E(E_2)\f$ Saturation coefficient at \f$E_2\f$ [p.u.]
        UEL,    ///< \f$I_{\mathrm{UEL}}\f$ UEL input-routing selector [integer]
        exclim, ///< \f$s_{\mathrm{lim}}\f$ Exciter field-voltage-state lower-limit flag [boolean]

        SatFunc, ///< \f$s_{\mathrm{sat}}\f$ Saturation curve selector
      };

      /// Buses for the ESDC1A exciter model.
      enum class Esdc1aBuses : size_t
      {
        bus, ///< \f$V_{\mathrm{r}},V_{\mathrm{i}}\f$ Required Known terminal-bus voltage [p.u.]
      };

      /// Signal inputs for the ESDC1A exciter model.
      enum class Esdc1aSignalInputs : size_t
      {
        speed, ///< \f$\omega\f$ Known machine speed-deviation input [p.u.]; required when \f$s_{\mathrm{spd}}=1\f$
        vref,  ///< \f$V_{\mathrm{ref}}\f$ Optional Unknown voltage-reference input [p.u.]
        vs,    ///< \f$V_S\f$ Optional Known stabilizer input [p.u.]
        vuel,  ///< \f$V_{\mathrm{UEL}}\f$ Optional Known UEL input [p.u.]
      };

      /// Signal outputs for the ESDC1A exciter model.
      enum class Esdc1aSignalOutputs : size_t
      {
        efd, ///< \f$E_{\mathrm{fd}}\f$ Required Known field-voltage output [p.u.]
      };

      /// Variables available through the monitor interface.
      enum class Esdc1aMonitorableVariables : size_t
      {
        efd, ///< \f$E_{\mathrm{fd}}\f$ Field-voltage output [p.u.]
        vc,  ///< \f$V_C\f$ Filtered terminal-voltage magnitude [p.u.]
        vr,  ///< \f$V_R\f$ Voltage-regulator output [p.u.]
        vf,  ///< \f$V_F\f$ Stabilizing feedback state [p.u.]
        se,  ///< \f$s_e\f$ Saturation contribution [p.u.]
        vfe, ///< \f$V_{\mathrm{FE}}\f$ Exciter feedback drive [p.u.]
      };

      /// Initial values for the ESDC1A exciter model.
      enum class Esdc1aInitialValues : size_t
      {
        efd,
        speed,
        vs,
        vuel,
        vref,
      };

      /**
       * @brief Model data for ESDC1A parameters, terminal bus, signal ports,
       *        and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Esdc1a
       */
      template <typename real_type, typename index_type>
      using Esdc1aData =
          ComponentData<real_type,
                        index_type,
                        Esdc1aParameters,
                        Esdc1aBuses,
                        Esdc1aSignalInputs,
                        Esdc1aSignalOutputs,
                        Esdc1aMonitorableVariables,
                        Esdc1aInitialValues>;

      /// Type of the manifest of the ESDC1A data
      using Esdc1aManifest = ComponentManifest<Esdc1aParameters,
                                               Esdc1aBuses,
                                               Esdc1aSignalInputs,
                                               Esdc1aSignalOutputs,
                                               Esdc1aMonitorableVariables,
                                               Esdc1aInitialValues>;

      /// Units, symbols and descriptions of the ESDC1A data
      inline constexpr Esdc1aManifest ESDC1A_MANIFEST{
          .class_name     = "Esdc1a",
          .description    = "IEEE DC1A excitation-system model",
          .parameters     = {{
              {Esdc1aParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Esdc1aParameters::Ka, "p.u.", "K_A", "Voltage-regulator gain"},
              {Esdc1aParameters::Ta, "s", "T_A", "Voltage-regulator time constant"},
              {Esdc1aParameters::Tb, "s", "T_B", "Input lead-lag denominator time constant"},
              {Esdc1aParameters::Tc, "s", "T_C", "Input lead-lag numerator time constant"},
              {Esdc1aParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum voltage-regulator output"},
              {Esdc1aParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum voltage-regulator output"},
              {Esdc1aParameters::Ke, "p.u.", "K_E", "Exciter field resistance line slope margin, 0 requests automatic calculation"},
              {Esdc1aParameters::Te, "s", "T_E", "Exciter time constant"},
              {Esdc1aParameters::Kf, "p.u.", "K_F", "Stabilizing feedback gain"},
              {Esdc1aParameters::Tf1, "s", "T_{F1}", "Stabilizing feedback time constant"},
              {Esdc1aParameters::Spdmlt, "boolean", "s_{\\mathrm{spd}}", "Field-voltage speed-multiplier flag"},
              {Esdc1aParameters::E1, "p.u.", "E_1", "First saturation voltage point"},
              {Esdc1aParameters::Se1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
              {Esdc1aParameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
              {Esdc1aParameters::Se2, "p.u.", "S_E(E_2)", "Saturation coefficient at E2"},
              {Esdc1aParameters::UEL, "integer", "I_{\\mathrm{uel}}", "Under-excitation limiter input-routing selector"},
              {Esdc1aParameters::exclim, "boolean", "s_{\\mathrm{lim}}", "Exciter field-voltage-state lower-limit flag"},
              {Esdc1aParameters::SatFunc, "integer", "s_{\\mathrm{sat}}", "Saturation curve (1 scaled quadratic, 2 quadratic)"},
          }},
          .buses          = {{
              {Esdc1aBuses::bus, "Terminal bus voltage"},
          }},
          .inputs         = {{
              {Esdc1aSignalInputs::speed, "Machine speed deviation"},
              {Esdc1aSignalInputs::vref, "Voltage-control reference"},
              {Esdc1aSignalInputs::vs, "Stabilizer input signal"},
              {Esdc1aSignalInputs::vuel, "Under-excitation limiter input"},
          }},
          .outputs        = {{
              {Esdc1aSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Esdc1aMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Esdc1aMonitorableVariables::vc, "p.u.", "Filtered terminal-voltage magnitude"},
              {Esdc1aMonitorableVariables::vr, "p.u.", "Voltage-regulator output"},
              {Esdc1aMonitorableVariables::vf, "p.u.", "Stabilizing feedback state"},
              {Esdc1aMonitorableVariables::se, "p.u.", "Saturation contribution"},
              {Esdc1aMonitorableVariables::vfe, "p.u.", "Exciter feedback drive"},
          }},
          .initial_values = {{
              {Esdc1aInitialValues::efd, "p.u.", "Initial field voltage"},
              {Esdc1aInitialValues::speed, "p.u.", "Machine speed deviation"},
              {Esdc1aInitialValues::vs, "p.u.", "Stabilizer voltage"},
              {Esdc1aInitialValues::vuel, "p.u.", "Underexcitation limiter voltage"},
              {Esdc1aInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(ESDC1A_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
