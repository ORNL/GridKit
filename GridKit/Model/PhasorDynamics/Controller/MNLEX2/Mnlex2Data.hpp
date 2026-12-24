/**
 * @file Mnlex2Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the MNLEX2 limiter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Parameter keys for the MNLEX2 limiter model.
      enum class Mnlex2Parameters : size_t
      {
        mva,    ///< \f$S^\mathrm{rate}\f$ Machine power base
        Kf2,    ///< \f$K_\mathrm{F2}\f$ Rate feedback gain
        Tf2,    ///< \f$T_\mathrm{F2}\f$ Rate feedback time constant
        Km,     ///< \f$K_M\f$ Limiter gain
        Tm,     ///< \f$T_M\f$ Limiter time constant
        Melmax, ///< \f$V_M^{\max}\f$ Maximum limiter output
        Qo,     ///< \f$Q_o\f$ Reactive power at the center of the circle
        Radius, ///< \f$R\f$ Radius of the circle
      };

      /// Buses for the MNLEX2 limiter model.
      enum class Mnlex2Buses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the MNLEX2 limiter model.
      enum class Mnlex2SignalInputs : size_t
      {
        ir, ///< Required machine terminal current, real component signal ID
        ii, ///< Required machine terminal current, imaginary component signal ID
      };

      /// Signal outputs for the MNLEX2 limiter model.
      enum class Mnlex2SignalOutputs : size_t
      {
        vuel, ///< Required under-excitation limiter output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Mnlex2MonitorableVariables : size_t
      {
        vuel, ///< Limiter output
        xm,   ///< Limiter lag state
      };

      /// Initial values for the MNLEX2 limiter model.
      enum class Mnlex2InitialValues : size_t
      {
        vuel, ///< Under-excitation limiter output
        ir,   ///< Machine terminal current, real component
        ii,   ///< Machine terminal current, imaginary component
      };

      /**
       * @brief Model data for MNLEX2: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Mnlex2
       */
      template <typename real_type, typename index_type>
      using Mnlex2Data =
          ComponentData<real_type,
                        index_type,
                        Mnlex2Parameters,
                        Mnlex2Buses,
                        Mnlex2SignalInputs,
                        Mnlex2SignalOutputs,
                        Mnlex2MonitorableVariables,
                        Mnlex2InitialValues>;

      /// Type of the manifest of the MNLEX2 data
      using Mnlex2Manifest = ComponentManifest<Mnlex2Parameters,
                                               Mnlex2Buses,
                                               Mnlex2SignalInputs,
                                               Mnlex2SignalOutputs,
                                               Mnlex2MonitorableVariables,
                                               Mnlex2InitialValues>;

      /// Units, symbols and descriptions of the MNLEX2 data
      inline constexpr Mnlex2Manifest MNLEX2_MANIFEST{
          .class_name     = "Mnlex2",
          .description    = "Minimum-excitation limiter model with a circular characteristic",
          .parameters     = {{
              {Mnlex2Parameters::mva, "MVA", "S^\\mathrm{rate}", "Machine power base"},
              {Mnlex2Parameters::Kf2, "s", "K_\\mathrm{F2}", "Rate feedback gain"},
              {Mnlex2Parameters::Tf2, "s", "T_\\mathrm{F2}", "Rate feedback time constant"},
              {Mnlex2Parameters::Km, "p.u.", "K_M", "Limiter gain"},
              {Mnlex2Parameters::Tm, "s", "T_M", "Limiter time constant"},
              {Mnlex2Parameters::Melmax, "p.u.", "V_M^{\\max}", "Maximum limiter output"},
              {Mnlex2Parameters::Qo, "p.u.", "Q_o", "Reactive power at the center of the circle"},
              {Mnlex2Parameters::Radius, "p.u.", "R", "Radius of the circle"},
          }},
          .buses          = {{
              {Mnlex2Buses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Mnlex2SignalInputs::ir, "Machine terminal current, real component, system base"},
              {Mnlex2SignalInputs::ii, "Machine terminal current, imaginary component, system base"},
          }},
          .outputs        = {{
              {Mnlex2SignalOutputs::vuel, "Under-excitation limiter output"},
          }},
          .monitors       = {{
              {Mnlex2MonitorableVariables::vuel, "p.u.", "Limiter output"},
              {Mnlex2MonitorableVariables::xm, "p.u.", "Limiter lag state"},
          }},
          .initial_values = {{
              {Mnlex2InitialValues::vuel, "p.u.", "Under-excitation limiter output"},
              {Mnlex2InitialValues::ir, "p.u.", "Machine terminal current, real component"},
              {Mnlex2InitialValues::ii, "p.u.", "Machine terminal current, imaginary component"},
          }},
      };

      static_assert(MNLEX2_MANIFEST.complete());
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
