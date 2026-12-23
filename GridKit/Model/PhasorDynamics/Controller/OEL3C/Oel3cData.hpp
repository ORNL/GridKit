/**
 * @file Oel3cData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the OEL3C limiter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Parameter keys for the OEL3C limiter model.
      enum class Oel3cParameters : size_t
      {
        OELInput, ///< \f$I_\mathrm{in}\f$ Limited signal
        ITFpu,    ///< \f$I_\mathrm{TF}\f$ Pickup level
        Kscale,   ///< \f$K_\mathrm{SCALE}\f$ Input signal scaling factor
        TF,       ///< \f$T_F\f$ Measurement time constant
        K1,       ///< \f$K_1\f$ Exponent of the error calculation
        Koel,     ///< \f$K_\mathrm{OEL}\f$ Limiter gain
        Toel,     ///< \f$T_\mathrm{OEL}\f$ Integral time constant
        KPoel,    ///< \f$K_\mathrm{POEL}\f$ Proportional gain
        VOELmax1, ///< \f$V_{\mathrm{OEL}1}^{\max}\f$ Maximum integrator output
        VOELmin1, ///< \f$V_{\mathrm{OEL}1}^{\min}\f$ Minimum integrator output
        VOELmax2, ///< \f$V_{\mathrm{OEL}2}^{\max}\f$ Maximum limiter output
        VOELmin2, ///< \f$V_{\mathrm{OEL}2}^{\min}\f$ Minimum limiter output
      };

      /// Buses for the OEL3C limiter model.
      enum class Oel3cBuses : size_t
      {
      };

      /// Signal inputs for the OEL3C limiter model.
      enum class Oel3cSignalInputs : size_t
      {
        ifd, ///< Optional machine field current signal ID
        efd, ///< Optional machine field voltage signal ID
        vfe, ///< Optional exciter field-current signal signal ID
      };

      /// Signal outputs for the OEL3C limiter model.
      enum class Oel3cSignalOutputs : size_t
      {
        voel, ///< Required over-excitation limiter output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Oel3cMonitorableVariables : size_t
      {
        voel,  ///< Limiter output
        vioel, ///< Integrator output
        ef,    ///< Amplified field-signal error
      };

      /// Initial values for the OEL3C limiter model.
      enum class Oel3cInitialValues : size_t
      {
        voel, ///< Over-excitation limiter output
        ifd,  ///< Machine field current
        efd,  ///< Machine field voltage
        vfe,  ///< Exciter field-current signal
      };

      /**
       * @brief Model data for OEL3C: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Oel3c
       */
      template <typename real_type, typename index_type>
      using Oel3cData =
          ComponentData<real_type,
                        index_type,
                        Oel3cParameters,
                        Oel3cBuses,
                        Oel3cSignalInputs,
                        Oel3cSignalOutputs,
                        Oel3cMonitorableVariables,
                        Oel3cInitialValues>;

      /// Type of the manifest of the OEL3C data
      using Oel3cManifest = ComponentManifest<Oel3cParameters,
                                              Oel3cBuses,
                                              Oel3cSignalInputs,
                                              Oel3cSignalOutputs,
                                              Oel3cMonitorableVariables,
                                              Oel3cInitialValues>;

      /// Units, symbols and descriptions of the OEL3C data
      inline constexpr Oel3cManifest OEL3C_MANIFEST{
          .class_name     = "Oel3c",
          .description    = "IEEE OEL3C summation-point over-excitation limiter model",
          .parameters     = {{
              {Oel3cParameters::OELInput, "integer", "I_\\mathrm{in}", "Limited signal"},
              {Oel3cParameters::ITFpu, "p.u.", "I_\\mathrm{TF}", "Pickup level"},
              {Oel3cParameters::Kscale, "p.u.", "K_\\mathrm{SCALE}", "Input signal scaling factor"},
              {Oel3cParameters::TF, "s", "T_F", "Measurement time constant"},
              {Oel3cParameters::K1, "integer", "K_1", "Exponent of the error calculation"},
              {Oel3cParameters::Koel, "p.u.", "K_\\mathrm{OEL}", "Limiter gain"},
              {Oel3cParameters::Toel, "s", "T_\\mathrm{OEL}", "Integral time constant"},
              {Oel3cParameters::KPoel, "p.u.", "K_\\mathrm{POEL}", "Proportional gain"},
              {Oel3cParameters::VOELmax1, "p.u.", "V_{\\mathrm{OEL}1}^{\\max}", "Maximum integrator output"},
              {Oel3cParameters::VOELmin1, "p.u.", "V_{\\mathrm{OEL}1}^{\\min}", "Minimum integrator output"},
              {Oel3cParameters::VOELmax2, "p.u.", "V_{\\mathrm{OEL}2}^{\\max}", "Maximum limiter output"},
              {Oel3cParameters::VOELmin2, "p.u.", "V_{\\mathrm{OEL}2}^{\\min}", "Minimum limiter output"},
          }},
          .buses          = {},
          .inputs         = {{
              {Oel3cSignalInputs::ifd, "Machine field current"},
              {Oel3cSignalInputs::efd, "Machine field voltage"},
              {Oel3cSignalInputs::vfe, "Exciter field-current signal"},
          }},
          .outputs        = {{
              {Oel3cSignalOutputs::voel, "Over-excitation limiter output"},
          }},
          .monitors       = {{
              {Oel3cMonitorableVariables::voel, "p.u.", "Limiter output"},
              {Oel3cMonitorableVariables::vioel, "p.u.", "Integrator output"},
              {Oel3cMonitorableVariables::ef, "p.u.", "Amplified field-signal error"},
          }},
          .initial_values = {{
              {Oel3cInitialValues::voel, "p.u.", "Over-excitation limiter output"},
              {Oel3cInitialValues::ifd, "p.u.", "Machine field current"},
              {Oel3cInitialValues::efd, "p.u.", "Machine field voltage"},
              {Oel3cInitialValues::vfe, "p.u.", "Exciter field-current signal"},
          }},
      };

      static_assert(OEL3C_MANIFEST.complete());
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
