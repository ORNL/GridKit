/**
 * @file Basoel2Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the BASOEL2 limiter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Parameter keys for the BASOEL2 limiter model.
      enum class Basoel2Parameters : size_t
      {
        OELFlag, ///< \f$I_\mathrm{OEL}\f$ Over-excitation limiter flag
        VHzFlag, ///< \f$I_\mathrm{VHz}\f$ Volts-per-hertz limiter flag
        OELIn,   ///< \f$I_\mathrm{in}\f$ Limited signal
        TRoel,   ///< \f$T_\mathrm{ROEL}\f$ Field signal filter time constant
        Kp,      ///< \f$K_P\f$ Proportional gain
        Ki,      ///< \f$K_I\f$ Integral gain
        OEL1,    ///< \f$I_{\mathrm{OEL}1}\f$ Short-time level
        OET1,    ///< \f$T_{\mathrm{OEL}1}\f$ Short-time duration
        OEL2,    ///< \f$I_{\mathrm{OEL}2}\f$ Medium-time level
        OET2,    ///< \f$T_{\mathrm{OEL}2}\f$ Medium-time duration
        OEL3,    ///< \f$I_{\mathrm{OEL}3}\f$ Continuous level
        OET3,    ///< \f$T_{\mathrm{OEL}3}\f$ Continuous-level duration
        TRVHz,   ///< \f$T_\mathrm{RVHz}\f$ Frequency filter time constant
        KVHz,    ///< \f$K_\mathrm{VHz}\f$ Volts-per-hertz limit
        VHzmin,  ///< \f$V_\mathrm{Hz}^{\min}\f$ Minimum voltage limit
      };

      /// Buses for the BASOEL2 limiter model.
      enum class Basoel2Buses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the BASOEL2 limiter model.
      enum class Basoel2SignalInputs : size_t
      {
        efd,  ///< Optional machine field voltage signal ID
        ifd,  ///< Optional machine field current signal ID
        vfe,  ///< Optional exciter field-current signal signal ID
        freq, ///< Optional bus frequency, absolute per unit signal ID
        vref, ///< Optional exciter voltage reference signal ID
      };

      /// Signal outputs for the BASOEL2 limiter model.
      enum class Basoel2SignalOutputs : size_t
      {
        voel, ///< Required limiter output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Basoel2MonitorableVariables : size_t
      {
        voel,      ///< Limiter output
        oelsens,   ///< Filtered field signal
        oel1timer, ///< Timer of the short-time level (per unit of $T_1$)
        oel2timer, ///< Timer of the medium-time level (per unit of $T_2$)
        oel3timer, ///< Timer of the continuous level (per unit of $T_3$)
      };

      /// Initial values for the BASOEL2 limiter model.
      enum class Basoel2InitialValues : size_t
      {
        voel, ///< Limiter output
        efd,  ///< Machine field voltage
        ifd,  ///< Machine field current
        vfe,  ///< Exciter field-current signal
        freq, ///< Bus frequency, absolute per unit
        vref, ///< Exciter voltage reference
      };

      /**
       * @brief Model data for BASOEL2: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Basoel2
       */
      template <typename real_type, typename index_type>
      using Basoel2Data =
          ComponentData<real_type,
                        index_type,
                        Basoel2Parameters,
                        Basoel2Buses,
                        Basoel2SignalInputs,
                        Basoel2SignalOutputs,
                        Basoel2MonitorableVariables,
                        Basoel2InitialValues>;

      /// Type of the manifest of the BASOEL2 data
      using Basoel2Manifest = ComponentManifest<Basoel2Parameters,
                                                Basoel2Buses,
                                                Basoel2SignalInputs,
                                                Basoel2SignalOutputs,
                                                Basoel2MonitorableVariables,
                                                Basoel2InitialValues>;

      /// Units, symbols and descriptions of the BASOEL2 data
      inline constexpr Basoel2Manifest BASOEL2_MANIFEST{
          .class_name     = "Basoel2",
          .description    = "Maximum excitation limiter model with three timed levels and a volts-per-hertz limit",
          .parameters     = {{
              {Basoel2Parameters::OELFlag, "integer", "I_\\mathrm{OEL}", "Over-excitation limiter flag"},
              {Basoel2Parameters::VHzFlag, "integer", "I_\\mathrm{VHz}", "Volts-per-hertz limiter flag"},
              {Basoel2Parameters::OELIn, "integer", "I_\\mathrm{in}", "Limited signal"},
              {Basoel2Parameters::TRoel, "s", "T_\\mathrm{ROEL}", "Field signal filter time constant"},
              {Basoel2Parameters::Kp, "p.u.", "K_P", "Proportional gain"},
              {Basoel2Parameters::Ki, "1/s", "K_I", "Integral gain"},
              {Basoel2Parameters::OEL1, "p.u.", "I_{\\mathrm{OEL}1}", "Short-time level"},
              {Basoel2Parameters::OET1, "s", "T_{\\mathrm{OEL}1}", "Short-time duration"},
              {Basoel2Parameters::OEL2, "p.u.", "I_{\\mathrm{OEL}2}", "Medium-time level"},
              {Basoel2Parameters::OET2, "s", "T_{\\mathrm{OEL}2}", "Medium-time duration"},
              {Basoel2Parameters::OEL3, "p.u.", "I_{\\mathrm{OEL}3}", "Continuous level"},
              {Basoel2Parameters::OET3, "s", "T_{\\mathrm{OEL}3}", "Continuous-level duration"},
              {Basoel2Parameters::TRVHz, "s", "T_\\mathrm{RVHz}", "Frequency filter time constant"},
              {Basoel2Parameters::KVHz, "p.u.", "K_\\mathrm{VHz}", "Volts-per-hertz limit"},
              {Basoel2Parameters::VHzmin, "p.u.", "V_\\mathrm{Hz}^{\\min}", "Minimum voltage limit"},
          }},
          .buses          = {{
              {Basoel2Buses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Basoel2SignalInputs::efd, "Machine field voltage"},
              {Basoel2SignalInputs::ifd, "Machine field current"},
              {Basoel2SignalInputs::vfe, "Exciter field-current signal"},
              {Basoel2SignalInputs::freq, "Bus frequency, absolute per unit"},
              {Basoel2SignalInputs::vref, "Exciter voltage reference"},
          }},
          .outputs        = {{
              {Basoel2SignalOutputs::voel, "Limiter output"},
          }},
          .monitors       = {{
              {Basoel2MonitorableVariables::voel, "p.u.", "Limiter output"},
              {Basoel2MonitorableVariables::oelsens, "p.u.", "Filtered field signal"},
              {Basoel2MonitorableVariables::oel1timer, "p.u.", "Timer of the short-time level, per unit of $T_1$"},
              {Basoel2MonitorableVariables::oel2timer, "p.u.", "Timer of the medium-time level, per unit of $T_2$"},
              {Basoel2MonitorableVariables::oel3timer, "p.u.", "Timer of the continuous level, per unit of $T_3$"},
          }},
          .initial_values = {{
              {Basoel2InitialValues::voel, "p.u.", "Limiter output"},
              {Basoel2InitialValues::efd, "p.u.", "Machine field voltage"},
              {Basoel2InitialValues::ifd, "p.u.", "Machine field current"},
              {Basoel2InitialValues::vfe, "p.u.", "Exciter field-current signal"},
              {Basoel2InitialValues::freq, "p.u.", "Bus frequency, absolute per unit"},
              {Basoel2InitialValues::vref, "p.u.", "Exciter voltage reference"},
          }},
      };

      static_assert(BASOEL2_MANIFEST.complete());
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
