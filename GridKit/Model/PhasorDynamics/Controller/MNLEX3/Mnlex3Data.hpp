/**
 * @file Mnlex3Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the MNLEX3 limiter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Parameter keys for the MNLEX3 limiter model.
      enum class Mnlex3Parameters : size_t
      {
        mva,    ///< \f$S^\mathrm{rate}\f$ Machine power base
        Kf2,    ///< \f$K_\mathrm{F2}\f$ Rate feedback gain
        Tf2,    ///< \f$T_\mathrm{F2}\f$ Rate feedback time constant
        Km,     ///< \f$K_M\f$ Limiter gain
        Tm,     ///< \f$T_M\f$ Limiter time constant
        Melmax, ///< \f$V_M^{\max}\f$ Maximum limiter output
        Qo,     ///< \f$Q_o\f$ Reactive component on the line at zero active component
        B,      ///< \f$B\f$ Slope of the line
      };

      /// Buses for the MNLEX3 limiter model.
      enum class Mnlex3Buses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the MNLEX3 limiter model.
      enum class Mnlex3SignalInputs : size_t
      {
        ir,  ///< Required machine terminal current, real component signal ID
        ii,  ///< Required machine terminal current, imaginary component signal ID
        efd, ///< Optional machine field voltage signal ID
      };

      /// Signal outputs for the MNLEX3 limiter model.
      enum class Mnlex3SignalOutputs : size_t
      {
        vuel, ///< Required under-excitation limiter output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Mnlex3MonitorableVariables : size_t
      {
        vuel, ///< Limiter output
        eu,   ///< Limiter error
      };

      /// Initial values for the MNLEX3 limiter model.
      enum class Mnlex3InitialValues : size_t
      {
        vuel, ///< Under-excitation limiter output
        ir,   ///< Machine terminal current, real component
        ii,   ///< Machine terminal current, imaginary component
        efd,  ///< Machine field voltage
      };

      /**
       * @brief Model data for MNLEX3: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Mnlex3
       */
      template <typename real_type, typename index_type>
      using Mnlex3Data =
          ComponentData<real_type,
                        index_type,
                        Mnlex3Parameters,
                        Mnlex3Buses,
                        Mnlex3SignalInputs,
                        Mnlex3SignalOutputs,
                        Mnlex3MonitorableVariables,
                        Mnlex3InitialValues>;

      /// Type of the manifest of the MNLEX3 data
      using Mnlex3Manifest = ComponentManifest<Mnlex3Parameters,
                                               Mnlex3Buses,
                                               Mnlex3SignalInputs,
                                               Mnlex3SignalOutputs,
                                               Mnlex3MonitorableVariables,
                                               Mnlex3InitialValues>;

      /// Units, symbols and descriptions of the MNLEX3 data
      inline constexpr Mnlex3Manifest MNLEX3_MANIFEST{
          .class_name     = "Mnlex3",
          .description    = "Minimum-excitation limiter model with a straight-line characteristic",
          .parameters     = {{
              {Mnlex3Parameters::mva, "MVA", "S^\\mathrm{rate}", "Machine power base"},
              {Mnlex3Parameters::Kf2, "s", "K_\\mathrm{F2}", "Rate feedback gain"},
              {Mnlex3Parameters::Tf2, "s", "T_\\mathrm{F2}", "Rate feedback time constant"},
              {Mnlex3Parameters::Km, "p.u.", "K_M", "Limiter gain"},
              {Mnlex3Parameters::Tm, "s", "T_M", "Limiter time constant"},
              {Mnlex3Parameters::Melmax, "p.u.", "V_M^{\\max}", "Maximum limiter output"},
              {Mnlex3Parameters::Qo, "p.u.", "Q_o", "Reactive component on the line at zero active component"},
              {Mnlex3Parameters::B, "p.u.", "B", "Slope of the line"},
          }},
          .buses          = {{
              {Mnlex3Buses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Mnlex3SignalInputs::ir, "Machine terminal current, real component, system base"},
              {Mnlex3SignalInputs::ii, "Machine terminal current, imaginary component, system base"},
              {Mnlex3SignalInputs::efd, "Machine field voltage"},
          }},
          .outputs        = {{
              {Mnlex3SignalOutputs::vuel, "Under-excitation limiter output"},
          }},
          .monitors       = {{
              {Mnlex3MonitorableVariables::vuel, "p.u.", "Limiter output"},
              {Mnlex3MonitorableVariables::eu, "p.u.", "Limiter error"},
          }},
          .initial_values = {{
              {Mnlex3InitialValues::vuel, "p.u.", "Under-excitation limiter output"},
              {Mnlex3InitialValues::ir, "p.u.", "Machine terminal current, real component"},
              {Mnlex3InitialValues::ii, "p.u.", "Machine terminal current, imaginary component"},
              {Mnlex3InitialValues::efd, "p.u.", "Machine field voltage"},
          }},
      };

      static_assert(MNLEX3_MANIFEST.complete());
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
