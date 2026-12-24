/**
 * @file Exdc2geData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the EXDC2GE exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Parameter keys for the EXDC2GE exciter model.
      enum class Exdc2geParameters : size_t
      {
        Tr,    ///< \f$T_R\f$ Voltage transducer time constant
        Ka,    ///< \f$K_A\f$ Voltage-regulator gain
        Ta,    ///< \f$T_A\f$ Voltage-regulator time constant
        Tb,    ///< \f$T_B\f$ Lead-lag denominator time constant
        Tc,    ///< \f$T_C\f$ Lead-lag numerator time constant
        Vrmax, ///< \f$V_R^{\max}\f$ Maximum voltage-regulator output
        Vrmin, ///< \f$V_R^{\min}\f$ Minimum voltage-regulator output
        Ke,    ///< \f$K_E\f$ Exciter field resistance line slope margin
        Te,    ///< \f$T_E\f$ Exciter time constant
        Kf,    ///< \f$K_F\f$ Rate feedback gain
        Tf1,   ///< \f$T_\mathrm{F1}\f$ Rate feedback time constant
        Tf2,   ///< \f$T_\mathrm{F2}\f$ Second rate feedback time constant
        E1,    ///< \f$E_1\f$ First saturation voltage point
        SE1,   ///< \f$S_E(E_1)\f$ Saturation coefficient at E1
        E2,    ///< \f$E_2\f$ Second saturation voltage point
        SE2,   ///< \f$S_E(E_2)\f$ Saturation coefficient at E2
      };

      /// Buses for the EXDC2GE exciter model.
      enum class Exdc2geBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the EXDC2GE exciter model.
      enum class Exdc2geSignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        vref,  ///< Optional voltage-control reference signal ID
        vs,    ///< Optional stabilizer input signal signal ID
        vuel,  ///< Optional under-excitation limiter input signal ID
        voel,  ///< Optional over-excitation limiter input signal ID
      };

      /// Signal outputs for the EXDC2GE exciter model.
      enum class Exdc2geSignalOutputs : size_t
      {
        efd, ///< Required field-voltage output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Exdc2geMonitorableVariables : size_t
      {
        efd, ///< Field-voltage output
        vr,  ///< Limited voltage-regulator output
        vfe, ///< Exciter field-current feedback
      };

      /// Initial values for the EXDC2GE exciter model.
      enum class Exdc2geInitialValues : size_t
      {
        efd,   ///< Field-voltage output
        speed, ///< Machine speed deviation
        vs,    ///< Stabilizer input signal
        vuel,  ///< Under-excitation limiter input
        voel,  ///< Over-excitation limiter input
        vref,  ///< Voltage-control reference
      };

      /**
       * @brief Model data for EXDC2GE: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Exdc2ge
       */
      template <typename real_type, typename index_type>
      using Exdc2geData =
          ComponentData<real_type,
                        index_type,
                        Exdc2geParameters,
                        Exdc2geBuses,
                        Exdc2geSignalInputs,
                        Exdc2geSignalOutputs,
                        Exdc2geMonitorableVariables,
                        Exdc2geInitialValues>;

      /// Type of the manifest of the EXDC2GE data
      using Exdc2geManifest = ComponentManifest<Exdc2geParameters,
                                                Exdc2geBuses,
                                                Exdc2geSignalInputs,
                                                Exdc2geSignalOutputs,
                                                Exdc2geMonitorableVariables,
                                                Exdc2geInitialValues>;

      /// Units, symbols and descriptions of the EXDC2GE data
      inline constexpr Exdc2geManifest EXDC2GE_MANIFEST{
          .class_name     = "Exdc2ge",
          .description    = "IEEE type DC2 DC-commutator excitation-system model with two rate feedback lags",
          .parameters     = {{
              {Exdc2geParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Exdc2geParameters::Ka, "p.u.", "K_A", "Voltage-regulator gain"},
              {Exdc2geParameters::Ta, "s", "T_A", "Voltage-regulator time constant"},
              {Exdc2geParameters::Tb, "s", "T_B", "Lead-lag denominator time constant"},
              {Exdc2geParameters::Tc, "s", "T_C", "Lead-lag numerator time constant"},
              {Exdc2geParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum voltage-regulator output"},
              {Exdc2geParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum voltage-regulator output"},
              {Exdc2geParameters::Ke, "p.u.", "K_E", "Exciter field resistance line slope margin"},
              {Exdc2geParameters::Te, "s", "T_E", "Exciter time constant"},
              {Exdc2geParameters::Kf, "p.u.", "K_F", "Rate feedback gain"},
              {Exdc2geParameters::Tf1, "s", "T_\\mathrm{F1}", "Rate feedback time constant"},
              {Exdc2geParameters::Tf2, "s", "T_\\mathrm{F2}", "Second rate feedback time constant"},
              {Exdc2geParameters::E1, "p.u.", "E_1", "First saturation voltage point"},
              {Exdc2geParameters::SE1, "p.u.", "S_E(E_1)", "Saturation coefficient at E1"},
              {Exdc2geParameters::E2, "p.u.", "E_2", "Second saturation voltage point"},
              {Exdc2geParameters::SE2, "p.u.", "S_E(E_2)", "Saturation coefficient at E2"},
          }},
          .buses          = {{
              {Exdc2geBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Exdc2geSignalInputs::speed, "Machine speed deviation"},
              {Exdc2geSignalInputs::vref, "Voltage-control reference"},
              {Exdc2geSignalInputs::vs, "Stabilizer input signal"},
              {Exdc2geSignalInputs::vuel, "Under-excitation limiter input"},
              {Exdc2geSignalInputs::voel, "Over-excitation limiter input"},
          }},
          .outputs        = {{
              {Exdc2geSignalOutputs::efd, "Field-voltage output"},
          }},
          .monitors       = {{
              {Exdc2geMonitorableVariables::efd, "p.u.", "Field-voltage output"},
              {Exdc2geMonitorableVariables::vr, "p.u.", "Limited voltage-regulator output"},
              {Exdc2geMonitorableVariables::vfe, "p.u.", "Exciter field-current feedback"},
          }},
          .initial_values = {{
              {Exdc2geInitialValues::efd, "p.u.", "Field-voltage output"},
              {Exdc2geInitialValues::speed, "p.u.", "Machine speed deviation"},
              {Exdc2geInitialValues::vs, "p.u.", "Stabilizer input signal"},
              {Exdc2geInitialValues::vuel, "p.u.", "Under-excitation limiter input"},
              {Exdc2geInitialValues::voel, "p.u.", "Over-excitation limiter input"},
              {Exdc2geInitialValues::vref, "p.u.", "Voltage-control reference"},
          }},
      };

      static_assert(EXDC2GE_MANIFEST.complete());
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
