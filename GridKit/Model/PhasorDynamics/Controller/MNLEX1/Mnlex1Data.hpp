/**
 * @file Mnlex1Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the MNLEX1 limiter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Parameter keys for the MNLEX1 limiter model.
      enum class Mnlex1Parameters : size_t
      {
        mva,    ///< \f$S^\mathrm{rate}\f$ Machine power base
        Kf2,    ///< \f$K_\mathrm{F2}\f$ Rate feedback gain
        Tf2,    ///< \f$T_\mathrm{F2}\f$ Rate feedback time constant
        Km,     ///< \f$K_M\f$ Limiter gain
        Tm,     ///< \f$T_M\f$ Limiter time constant
        Melmax, ///< \f$V_M^{\max}\f$ Maximum limiter signal
        K,      ///< \f$K\f$ Slope of the field-current characteristic
      };

      /// Buses for the MNLEX1 limiter model.
      enum class Mnlex1Buses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the MNLEX1 limiter model.
      enum class Mnlex1SignalInputs : size_t
      {
        ir,  ///< Required machine terminal current, real component signal ID
        ii,  ///< Required machine terminal current, imaginary component signal ID
        ifd, ///< Required machine field current signal ID
        efd, ///< Optional machine field voltage signal ID
      };

      /// Signal outputs for the MNLEX1 limiter model.
      enum class Mnlex1SignalOutputs : size_t
      {
        vuel, ///< Required under-excitation limiter output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Mnlex1MonitorableVariables : size_t
      {
        vuel, ///< Limiter output
        eu,   ///< Limiter error
      };

      /// Initial values for the MNLEX1 limiter model.
      enum class Mnlex1InitialValues : size_t
      {
        vuel, ///< Under-excitation limiter output
        ir,   ///< Machine terminal current, real component
        ii,   ///< Machine terminal current, imaginary component
        ifd,  ///< Machine field current
        efd,  ///< Machine field voltage
      };

      /**
       * @brief Model data for MNLEX1: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Mnlex1
       */
      template <typename real_type, typename index_type>
      using Mnlex1Data =
          ComponentData<real_type,
                        index_type,
                        Mnlex1Parameters,
                        Mnlex1Buses,
                        Mnlex1SignalInputs,
                        Mnlex1SignalOutputs,
                        Mnlex1MonitorableVariables,
                        Mnlex1InitialValues>;

      /// Type of the manifest of the MNLEX1 data
      using Mnlex1Manifest = ComponentManifest<Mnlex1Parameters,
                                               Mnlex1Buses,
                                               Mnlex1SignalInputs,
                                               Mnlex1SignalOutputs,
                                               Mnlex1MonitorableVariables,
                                               Mnlex1InitialValues>;

      /// Units, symbols and descriptions of the MNLEX1 data
      inline constexpr Mnlex1Manifest MNLEX1_MANIFEST{
          .class_name     = "Mnlex1",
          .description    = "Minimum-excitation limiter model with a field-current characteristic",
          .parameters     = {{
              {Mnlex1Parameters::mva, "MVA", "S^\\mathrm{rate}", "Machine power base"},
              {Mnlex1Parameters::Kf2, "s", "K_\\mathrm{F2}", "Rate feedback gain"},
              {Mnlex1Parameters::Tf2, "s", "T_\\mathrm{F2}", "Rate feedback time constant"},
              {Mnlex1Parameters::Km, "p.u.", "K_M", "Limiter gain"},
              {Mnlex1Parameters::Tm, "s", "T_M", "Limiter time constant"},
              {Mnlex1Parameters::Melmax, "p.u.", "V_M^{\\max}", "Maximum limiter signal"},
              {Mnlex1Parameters::K, "p.u.", "K", "Slope of the field-current characteristic"},
          }},
          .buses          = {{
              {Mnlex1Buses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Mnlex1SignalInputs::ir, "Machine terminal current, real component, system base"},
              {Mnlex1SignalInputs::ii, "Machine terminal current, imaginary component, system base"},
              {Mnlex1SignalInputs::ifd, "Machine field current"},
              {Mnlex1SignalInputs::efd, "Machine field voltage"},
          }},
          .outputs        = {{
              {Mnlex1SignalOutputs::vuel, "Under-excitation limiter output"},
          }},
          .monitors       = {{
              {Mnlex1MonitorableVariables::vuel, "p.u.", "Limiter output"},
              {Mnlex1MonitorableVariables::eu, "p.u.", "Limiter error"},
          }},
          .initial_values = {{
              {Mnlex1InitialValues::vuel, "p.u.", "Under-excitation limiter output"},
              {Mnlex1InitialValues::ir, "p.u.", "Machine terminal current, real component"},
              {Mnlex1InitialValues::ii, "p.u.", "Machine terminal current, imaginary component"},
              {Mnlex1InitialValues::ifd, "p.u.", "Machine field current"},
              {Mnlex1InitialValues::efd, "p.u.", "Machine field voltage"},
          }},
      };

      static_assert(MNLEX1_MANIFEST.complete());
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
