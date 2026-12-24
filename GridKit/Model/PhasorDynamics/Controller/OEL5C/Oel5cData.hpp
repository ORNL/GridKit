/**
 * @file Oel5cData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the OEL5C limiter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Parameter keys for the OEL5C limiter model.
      enum class Oel5cParameters : size_t
      {
        OELInput, ///< \f$I_\mathrm{in}\f$ Limited signal
        IFDpu,    ///< \f$I_\mathrm{FDpu}\f$ Pickup level of the timer
        IFDlim,   ///< \f$I_\mathrm{FD}^{\lim}\f$ Timer level that lowers the reference
        VOELmax1, ///< \f$V_{\mathrm{OEL}1}^{\max}\f$ Maximum timer level
        Toel,     ///< \f$T_\mathrm{OEL}\f$ Timer time constant
        KIFDT,    ///< \f$K_\mathrm{IFDT}\f$ Timer leak gain
        K,        ///< \f$K\f$ Lead-lag gain
        TCoel,    ///< \f$T_\mathrm{C}\f$ Lead time constant
        TBoel,    ///< \f$T_\mathrm{B}\f$ Lag time constant
        IFDpulev, ///< \f$I_\mathrm{FDpulev}\f$ Activation level
        TIFDlev,  ///< \f$T_\mathrm{IFDlev}\f$ Activation delay
        TFDref1,  ///< \f$I_\mathrm{ref1}\f$ Instantaneous reference
        TFDref2,  ///< \f$I_\mathrm{ref2}\f$ Timed reference
        KPoel,    ///< \f$K_\mathrm{POEL}\f$ Proportional gain
        KIoel,    ///< \f$K_\mathrm{IOEL}\f$ Integral gain
        VOELmax,  ///< \f$V_\mathrm{OEL}^{\max}\f$ Maximum PI controller output
        VOELmin,  ///< \f$V_\mathrm{OEL}^{\min}\f$ Minimum PI controller output
        KPvfe,    ///< \f$K_\mathrm{PVFE}\f$ Regulator proportional gain
        KIvfe,    ///< \f$K_\mathrm{IVFE}\f$ Regulator integral gain
        VVFEmax,  ///< \f$V_\mathrm{VFE}^{\max}\f$ Maximum regulator output
        VVFEmin,  ///< \f$V_\mathrm{VFE}^{\min}\f$ Minimum regulator output
        Kscale1,  ///< \f$K_\mathrm{SCALE1}\f$ Input signal scaling factor
        TF1,      ///< \f$T_\mathrm{F1}\f$ Input signal time constant
        Kscale2,  ///< \f$K_\mathrm{SCALE2}\f$ Exciter field-current scaling factor
        TF2,      ///< \f$T_\mathrm{F2}\f$ Exciter field-current time constant
        VFEref,   ///< \f$V_\mathrm{FEref}\f$ Exciter field-current reference
        SW1,      ///< \f$I_\mathrm{SW1}\f$ Output of the inactive limiter
        Ibias,    ///< \f$I_\mathrm{bias}\f$ Bias of the inactive limiter
        K1,       ///< \f$K_1\f$ Exponent of the timer
      };

      /// Buses for the OEL5C limiter model.
      enum class Oel5cBuses : size_t
      {
      };

      /// Signal inputs for the OEL5C limiter model.
      enum class Oel5cSignalInputs : size_t
      {
        ifd, ///< Optional machine field current signal ID
        efd, ///< Optional machine field voltage signal ID
        vfe, ///< Optional exciter field-current signal signal ID
      };

      /// Signal outputs for the OEL5C limiter model.
      enum class Oel5cSignalOutputs : size_t
      {
        voel, ///< Required over-excitation limiter output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Oel5cMonitorableVariables : size_t
      {
        voel,  ///< Limiter output
        ipu,   ///< Filtered field signal
        timer, ///< Timer
      };

      /// Initial values for the OEL5C limiter model.
      enum class Oel5cInitialValues : size_t
      {
        voel, ///< Over-excitation limiter output
        ifd,  ///< Machine field current
        efd,  ///< Machine field voltage
        vfe,  ///< Exciter field-current signal
      };

      /**
       * @brief Model data for OEL5C: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Oel5c
       */
      template <typename real_type, typename index_type>
      using Oel5cData =
          ComponentData<real_type,
                        index_type,
                        Oel5cParameters,
                        Oel5cBuses,
                        Oel5cSignalInputs,
                        Oel5cSignalOutputs,
                        Oel5cMonitorableVariables,
                        Oel5cInitialValues>;

      /// Type of the manifest of the OEL5C data
      using Oel5cManifest = ComponentManifest<Oel5cParameters,
                                              Oel5cBuses,
                                              Oel5cSignalInputs,
                                              Oel5cSignalOutputs,
                                              Oel5cMonitorableVariables,
                                              Oel5cInitialValues>;

      /// Units, symbols and descriptions of the OEL5C data
      inline constexpr Oel5cManifest OEL5C_MANIFEST{
          .class_name     = "Oel5c",
          .description    = "IEEE OEL5C takeover over-excitation limiter model",
          .parameters     = {{
              {Oel5cParameters::OELInput, "integer", "I_\\mathrm{in}", "Limited signal"},
              {Oel5cParameters::IFDpu, "p.u.", "I_\\mathrm{FDpu}", "Pickup level of the timer"},
              {Oel5cParameters::IFDlim, "p.u.-s", "I_\\mathrm{FD}^{\\lim}", "Timer level that lowers the reference"},
              {Oel5cParameters::VOELmax1, "p.u.-s", "V_{\\mathrm{OEL}1}^{\\max}", "Maximum timer level"},
              {Oel5cParameters::Toel, "s", "T_\\mathrm{OEL}", "Timer time constant"},
              {Oel5cParameters::KIFDT, "p.u.", "K_\\mathrm{IFDT}", "Timer leak gain"},
              {Oel5cParameters::K, "p.u.", "K", "Lead-lag gain"},
              {Oel5cParameters::TCoel, "s", "T_\\mathrm{C}", "Lead time constant"},
              {Oel5cParameters::TBoel, "s", "T_\\mathrm{B}", "Lag time constant"},
              {Oel5cParameters::IFDpulev, "p.u.", "I_\\mathrm{FDpulev}", "Activation level"},
              {Oel5cParameters::TIFDlev, "s", "T_\\mathrm{IFDlev}", "Activation delay"},
              {Oel5cParameters::TFDref1, "p.u.", "I_\\mathrm{ref1}", "Instantaneous reference"},
              {Oel5cParameters::TFDref2, "p.u.", "I_\\mathrm{ref2}", "Timed reference"},
              {Oel5cParameters::KPoel, "p.u.", "K_\\mathrm{POEL}", "Proportional gain"},
              {Oel5cParameters::KIoel, "p.u./s", "K_\\mathrm{IOEL}", "Integral gain"},
              {Oel5cParameters::VOELmax, "p.u.", "V_\\mathrm{OEL}^{\\max}", "Maximum PI controller output"},
              {Oel5cParameters::VOELmin, "p.u.", "V_\\mathrm{OEL}^{\\min}", "Minimum PI controller output"},
              {Oel5cParameters::KPvfe, "p.u.", "K_\\mathrm{PVFE}", "Regulator proportional gain"},
              {Oel5cParameters::KIvfe, "p.u./s", "K_\\mathrm{IVFE}", "Regulator integral gain"},
              {Oel5cParameters::VVFEmax, "p.u.", "V_\\mathrm{VFE}^{\\max}", "Maximum regulator output"},
              {Oel5cParameters::VVFEmin, "p.u.", "V_\\mathrm{VFE}^{\\min}", "Minimum regulator output"},
              {Oel5cParameters::Kscale1, "p.u.", "K_\\mathrm{SCALE1}", "Input signal scaling factor"},
              {Oel5cParameters::TF1, "s", "T_\\mathrm{F1}", "Input signal time constant"},
              {Oel5cParameters::Kscale2, "p.u.", "K_\\mathrm{SCALE2}", "Exciter field-current scaling factor"},
              {Oel5cParameters::TF2, "s", "T_\\mathrm{F2}", "Exciter field-current time constant"},
              {Oel5cParameters::VFEref, "p.u.", "V_\\mathrm{FEref}", "Exciter field-current reference"},
              {Oel5cParameters::SW1, "integer", "I_\\mathrm{SW1}", "Output of the inactive limiter"},
              {Oel5cParameters::Ibias, "p.u.", "I_\\mathrm{bias}", "Bias of the inactive limiter"},
              {Oel5cParameters::K1, "integer", "K_1", "Exponent of the timer"},
          }},
          .buses          = {},
          .inputs         = {{
              {Oel5cSignalInputs::ifd, "Machine field current"},
              {Oel5cSignalInputs::efd, "Machine field voltage"},
              {Oel5cSignalInputs::vfe, "Exciter field-current signal"},
          }},
          .outputs        = {{
              {Oel5cSignalOutputs::voel, "Over-excitation limiter output"},
          }},
          .monitors       = {{
              {Oel5cMonitorableVariables::voel, "p.u.", "Limiter output"},
              {Oel5cMonitorableVariables::ipu, "p.u.", "Filtered field signal"},
              {Oel5cMonitorableVariables::timer, "p.u.-s", "Timer"},
          }},
          .initial_values = {{
              {Oel5cInitialValues::voel, "p.u.", "Over-excitation limiter output"},
              {Oel5cInitialValues::ifd, "p.u.", "Machine field current"},
              {Oel5cInitialValues::efd, "p.u.", "Machine field voltage"},
              {Oel5cInitialValues::vfe, "p.u.", "Exciter field-current signal"},
          }},
      };

      static_assert(OEL5C_MANIFEST.complete());
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
