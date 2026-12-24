/**
 * @file Oel2cData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the OEL2C limiter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Parameter keys for the OEL2C limiter model.
      enum class Oel2cParameters : size_t
      {
        OELInput, ///< \f$I_\mathrm{in}\f$ Limited signal
        TC1oel,   ///< \f$T_\mathrm{C1OEL}\f$ Lead time constant of the second lead-lag
        TB1oel,   ///< \f$T_\mathrm{B1OEL}\f$ Lag time constant of the second lead-lag
        TC2oel,   ///< \f$T_\mathrm{C2OEL}\f$ Lead time constant of the first lead-lag
        Tb2oel,   ///< \f$T_\mathrm{B2OEL}\f$ Lag time constant of the first lead-lag
        KPoel,    ///< \f$K_\mathrm{POEL}\f$ Proportional gain
        KIoel,    ///< \f$K_\mathrm{IOEL}\f$ Integral gain
        KDoel,    ///< \f$K_\mathrm{DOEL}\f$ Derivative gain
        TDoel,    ///< \f$T_\mathrm{DOEL}\f$ Derivative time constant
        VOELmax3, ///< \f$V_{\mathrm{OEL}3}^{\max}\f$ Maximum PID controller output
        VOELmin3, ///< \f$V_{\mathrm{OEL}3}^{\min}\f$ Minimum PID controller output
        VOELmax2, ///< \f$V_{\mathrm{OEL}2}^{\max}\f$ Maximum first lead-lag output
        VOELmin2, ///< \f$V_{\mathrm{OEL}2}^{\min}\f$ Minimum first lead-lag output
        VOELmax1, ///< \f$V_{\mathrm{OEL}1}^{\max}\f$ Maximum limiter output
        VOELmin1, ///< \f$V_{\mathrm{OEL}1}^{\min}\f$ Minimum limiter output
        Ireset,   ///< \f$I_\mathrm{reset}\f$ Reference bias of a disabled limiter
        Ten,      ///< \f$T_\mathrm{en}\f$ Activation delay
        Toff,     ///< \f$T_\mathrm{off}\f$ Deactivation delay
        ITHoff,   ///< \f$I_\mathrm{THoff}\f$ Deactivation threshold
        Kscale,   ///< \f$K_\mathrm{SCALE}\f$ Input signal scaling factor
        TRoel,    ///< \f$T_\mathrm{R}\f$ Input signal filter time constant
        Kact,     ///< \f$K_\mathrm{act}\f$ Actual value scaling factor
        ITFpu,    ///< \f$I_\mathrm{TF}\f$ Pickup level of the timer
        Iinst,    ///< \f$I_\mathrm{inst}\f$ Instantaneous limit
        Ilim,     ///< \f$I_\mathrm{lim}\f$ Thermal limit
        TAoel,    ///< \f$T_\mathrm{A}\f$ Reference filter time constant
        c1,       ///< \f$c_1\f$ Exponent of the ramp-rate characteristic
        K1,       ///< \f$K_1\f$ Gain of the ramp-rate characteristic
        c2,       ///< \f$c_2\f$ Exponent of the timer characteristic
        K2,       ///< \f$K_2\f$ Gain of the timer characteristic
        VINVmax,  ///< \f$V_\mathrm{INV}^{\max}\f$ Maximum inverse-time output
        VINVmin,  ///< \f$V_\mathrm{INV}^{\min}\f$ Minimum inverse-time output
        Fixedru,  ///< \f$F_\mathrm{RU}\f$ Fixed timer input at or below pickup
        Fixedrd,  ///< \f$F_\mathrm{RD}\f$ Fixed timer input above pickup
        TFCL,     ///< \f$T_\mathrm{FCL}\f$ Timer reference
        Tmax,     ///< \f$T^{\max}\f$ Maximum timer level
        Tmin,     ///< \f$T^{\min}\f$ Minimum timer level
        KFB,      ///< \f$K_\mathrm{FB}\f$ Timer feedback gain
        Krd,      ///< \f$K_\mathrm{RD}\f$ Ramp-down rate of the reference
        Kru,      ///< \f$K_\mathrm{RU}\f$ Ramp-up rate of the reference
        KZRU,     ///< \f$K_\mathrm{ZRU}\f$ Release threshold of the reference
        IFDrated, ///< \f$I_\mathrm{fd}^\mathrm{rate}\f$ Rated field current
        SW1,      ///< \f$I_\mathrm{SW1}\f$ Ramp-rate selector
      };

      /// Buses for the OEL2C limiter model.
      enum class Oel2cBuses : size_t
      {
      };

      /// Signal inputs for the OEL2C limiter model.
      enum class Oel2cSignalInputs : size_t
      {
        ifd, ///< Optional machine field current signal ID
        efd, ///< Optional machine field voltage signal ID
        vfe, ///< Optional exciter field-current signal signal ID
      };

      /// Signal outputs for the OEL2C limiter model.
      enum class Oel2cSignalOutputs : size_t
      {
        voel, ///< Required over-excitation limiter output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Oel2cMonitorableVariables : size_t
      {
        voel, ///< Limiter output
        ipu,  ///< Filtered field signal
        iref, ///< Filtered reference
        tlim, ///< Timer level
      };

      /// Initial values for the OEL2C limiter model.
      enum class Oel2cInitialValues : size_t
      {
        voel, ///< Over-excitation limiter output
        ifd,  ///< Machine field current
        efd,  ///< Machine field voltage
        vfe,  ///< Exciter field-current signal
      };

      /**
       * @brief Model data for OEL2C: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Oel2c
       */
      template <typename real_type, typename index_type>
      using Oel2cData =
          ComponentData<real_type,
                        index_type,
                        Oel2cParameters,
                        Oel2cBuses,
                        Oel2cSignalInputs,
                        Oel2cSignalOutputs,
                        Oel2cMonitorableVariables,
                        Oel2cInitialValues>;

      /// Type of the manifest of the OEL2C data
      using Oel2cManifest = ComponentManifest<Oel2cParameters,
                                              Oel2cBuses,
                                              Oel2cSignalInputs,
                                              Oel2cSignalOutputs,
                                              Oel2cMonitorableVariables,
                                              Oel2cInitialValues>;

      /// Units, symbols and descriptions of the OEL2C data
      inline constexpr Oel2cManifest OEL2C_MANIFEST{
          .class_name     = "Oel2c",
          .description    = "IEEE OEL2C over-excitation limiter model with selectable pickup and limiting characteristics",
          .parameters     = {{
              {Oel2cParameters::OELInput, "integer", "I_\\mathrm{in}", "Limited signal"},
              {Oel2cParameters::TC1oel, "s", "T_\\mathrm{C1OEL}", "Lead time constant of the second lead-lag"},
              {Oel2cParameters::TB1oel, "s", "T_\\mathrm{B1OEL}", "Lag time constant of the second lead-lag"},
              {Oel2cParameters::TC2oel, "s", "T_\\mathrm{C2OEL}", "Lead time constant of the first lead-lag"},
              {Oel2cParameters::Tb2oel, "s", "T_\\mathrm{B2OEL}", "Lag time constant of the first lead-lag"},
              {Oel2cParameters::KPoel, "p.u.", "K_\\mathrm{POEL}", "Proportional gain"},
              {Oel2cParameters::KIoel, "p.u./s", "K_\\mathrm{IOEL}", "Integral gain"},
              {Oel2cParameters::KDoel, "p.u.-s", "K_\\mathrm{DOEL}", "Derivative gain"},
              {Oel2cParameters::TDoel, "s", "T_\\mathrm{DOEL}", "Derivative time constant"},
              {Oel2cParameters::VOELmax3, "p.u.", "V_{\\mathrm{OEL}3}^{\\max}", "Maximum PID controller output"},
              {Oel2cParameters::VOELmin3, "p.u.", "V_{\\mathrm{OEL}3}^{\\min}", "Minimum PID controller output"},
              {Oel2cParameters::VOELmax2, "p.u.", "V_{\\mathrm{OEL}2}^{\\max}", "Maximum first lead-lag output"},
              {Oel2cParameters::VOELmin2, "p.u.", "V_{\\mathrm{OEL}2}^{\\min}", "Minimum first lead-lag output"},
              {Oel2cParameters::VOELmax1, "p.u.", "V_{\\mathrm{OEL}1}^{\\max}", "Maximum limiter output"},
              {Oel2cParameters::VOELmin1, "p.u.", "V_{\\mathrm{OEL}1}^{\\min}", "Minimum limiter output"},
              {Oel2cParameters::Ireset, "p.u.", "I_\\mathrm{reset}", "Reference bias of a disabled limiter"},
              {Oel2cParameters::Ten, "s", "T_\\mathrm{en}", "Activation delay"},
              {Oel2cParameters::Toff, "s", "T_\\mathrm{off}", "Deactivation delay"},
              {Oel2cParameters::ITHoff, "p.u.", "I_\\mathrm{THoff}", "Deactivation threshold"},
              {Oel2cParameters::Kscale, "p.u.", "K_\\mathrm{SCALE}", "Input signal scaling factor"},
              {Oel2cParameters::TRoel, "s", "T_\\mathrm{R}", "Input signal filter time constant"},
              {Oel2cParameters::Kact, "p.u.", "K_\\mathrm{act}", "Actual value scaling factor"},
              {Oel2cParameters::ITFpu, "p.u.", "I_\\mathrm{TF}", "Pickup level of the timer"},
              {Oel2cParameters::Iinst, "p.u.", "I_\\mathrm{inst}", "Instantaneous limit"},
              {Oel2cParameters::Ilim, "p.u.", "I_\\mathrm{lim}", "Thermal limit"},
              {Oel2cParameters::TAoel, "s", "T_\\mathrm{A}", "Reference filter time constant"},
              {Oel2cParameters::c1, "exponent", "c_1", "Exponent of the ramp-rate characteristic"},
              {Oel2cParameters::K1, "p.u./s", "K_1", "Gain of the ramp-rate characteristic"},
              {Oel2cParameters::c2, "exponent", "c_2", "Exponent of the timer characteristic"},
              {Oel2cParameters::K2, "p.u.", "K_2", "Gain of the timer characteristic"},
              {Oel2cParameters::VINVmax, "p.u.", "V_\\mathrm{INV}^{\\max}", "Maximum inverse-time output"},
              {Oel2cParameters::VINVmin, "p.u.", "V_\\mathrm{INV}^{\\min}", "Minimum inverse-time output"},
              {Oel2cParameters::Fixedru, "p.u.", "F_\\mathrm{RU}", "Fixed timer input at or below pickup"},
              {Oel2cParameters::Fixedrd, "p.u.", "F_\\mathrm{RD}", "Fixed timer input above pickup"},
              {Oel2cParameters::TFCL, "s", "T_\\mathrm{FCL}", "Timer reference"},
              {Oel2cParameters::Tmax, "s", "T^{\\max}", "Maximum timer level"},
              {Oel2cParameters::Tmin, "s", "T^{\\min}", "Minimum timer level"},
              {Oel2cParameters::KFB, "p.u.", "K_\\mathrm{FB}", "Timer feedback gain"},
              {Oel2cParameters::Krd, "p.u./s", "K_\\mathrm{RD}", "Ramp-down rate of the reference"},
              {Oel2cParameters::Kru, "p.u./s", "K_\\mathrm{RU}", "Ramp-up rate of the reference"},
              {Oel2cParameters::KZRU, "p.u.", "K_\\mathrm{ZRU}", "Release threshold of the reference"},
              {Oel2cParameters::IFDrated, "p.u.", "I_\\mathrm{fd}^\\mathrm{rate}", "Rated field current"},
              {Oel2cParameters::SW1, "integer", "I_\\mathrm{SW1}", "Ramp-rate selector"},
          }},
          .buses          = {},
          .inputs         = {{
              {Oel2cSignalInputs::ifd, "Machine field current"},
              {Oel2cSignalInputs::efd, "Machine field voltage"},
              {Oel2cSignalInputs::vfe, "Exciter field-current signal"},
          }},
          .outputs        = {{
              {Oel2cSignalOutputs::voel, "Over-excitation limiter output"},
          }},
          .monitors       = {{
              {Oel2cMonitorableVariables::voel, "p.u.", "Limiter output"},
              {Oel2cMonitorableVariables::ipu, "p.u.", "Filtered field signal"},
              {Oel2cMonitorableVariables::iref, "p.u.", "Filtered reference"},
              {Oel2cMonitorableVariables::tlim, "s", "Timer level"},
          }},
          .initial_values = {{
              {Oel2cInitialValues::voel, "p.u.", "Over-excitation limiter output"},
              {Oel2cInitialValues::ifd, "p.u.", "Machine field current"},
              {Oel2cInitialValues::efd, "p.u.", "Machine field voltage"},
              {Oel2cInitialValues::vfe, "p.u.", "Exciter field-current signal"},
          }},
      };

      static_assert(OEL2C_MANIFEST.complete());
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
