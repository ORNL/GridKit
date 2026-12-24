/**
 * @file Scl2cData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the SCL2C limiter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Parameter keys for the SCL2C limiter model.
      enum class Scl2cParameters : size_t
      {
        mva,      ///< \f$S^\mathrm{rate}\f$ Machine power base
        TB1oel,   ///< \f$T_\mathrm{B1OEL}\f$ Lag time constant of the second overexcited lead-lag
        TC1oel,   ///< \f$T_\mathrm{C1OEL}\f$ Lead time constant of the second overexcited lead-lag
        TB2oel,   ///< \f$T_\mathrm{B2OEL}\f$ Lag time constant of the first overexcited lead-lag
        TC2oel,   ///< \f$T_\mathrm{C2OEL}\f$ Lead time constant of the first overexcited lead-lag
        KPoel,    ///< \f$K_\mathrm{POEL}\f$ Overexcited proportional gain
        KIoel,    ///< \f$K_\mathrm{IOEL}\f$ Overexcited integral gain
        KDoel,    ///< \f$K_\mathrm{DOEL}\f$ Overexcited derivative gain
        TDoel,    ///< \f$T_\mathrm{DOEL}\f$ Overexcited derivative time constant
        VOELmax3, ///< \f$V_{\mathrm{OEL}3}^{\max}\f$ Maximum overexcited PID controller output
        VOELmin3, ///< \f$V_{\mathrm{OEL}3}^{\min}\f$ Minimum overexcited PID controller output
        VOELmax2, ///< \f$V_{\mathrm{OEL}2}^{\max}\f$ Maximum overexcited first lead-lag output
        VOELmin2, ///< \f$V_{\mathrm{OEL}2}^{\min}\f$ Minimum overexcited first lead-lag output
        VOELmax1, ///< \f$V_{\mathrm{OEL}1}^{\max}\f$ Maximum overexcited limiter output
        VOELmin1, ///< \f$V_{\mathrm{OEL}1}^{\min}\f$ Minimum overexcited limiter output
        TB1uel,   ///< \f$T_\mathrm{B1UEL}\f$ Lag time constant of the second underexcited lead-lag
        TC1uel,   ///< \f$T_\mathrm{C1UEL}\f$ Lead time constant of the second underexcited lead-lag
        TB2uel,   ///< \f$T_\mathrm{B2UEL}\f$ Lag time constant of the first underexcited lead-lag
        TC2uel,   ///< \f$T_\mathrm{C2UEL}\f$ Lead time constant of the first underexcited lead-lag
        KPuel,    ///< \f$K_\mathrm{PUEL}\f$ Underexcited proportional gain
        KIuel,    ///< \f$K_\mathrm{IUEL}\f$ Underexcited integral gain
        KDuel,    ///< \f$K_\mathrm{DUEL}\f$ Underexcited derivative gain
        TDuel,    ///< \f$T_\mathrm{DUEL}\f$ Underexcited derivative time constant
        VUELmax3, ///< \f$V_{\mathrm{UEL}3}^{\max}\f$ Maximum underexcited PID controller output
        VUELmin3, ///< \f$V_{\mathrm{UEL}3}^{\min}\f$ Minimum underexcited PID controller output
        VUELmax2, ///< \f$V_{\mathrm{UEL}2}^{\max}\f$ Maximum underexcited first lead-lag output
        VUELmin2, ///< \f$V_{\mathrm{UEL}2}^{\min}\f$ Minimum underexcited first lead-lag output
        VUELmax1, ///< \f$V_{\mathrm{UEL}1}^{\max}\f$ Maximum underexcited limiter output
        VUELmin1, ///< \f$V_{\mathrm{UEL}1}^{\min}\f$ Minimum underexcited limiter output
        Ireset,   ///< \f$I_\mathrm{reset}\f$ Reference bias of a disabled limiter
        TenOEL,   ///< \f$T_\mathrm{enO}\f$ Overexcited activation delay
        TenUEL,   ///< \f$T_\mathrm{enU}\f$ Underexcited activation delay
        Toff,     ///< \f$T_\mathrm{off}\f$ Deactivation delay
        ITHoff,   ///< \f$I_\mathrm{THoff}\f$ Deactivation threshold
        TIQoel,   ///< \f$T_\mathrm{IQOEL}\f$ Overexcited reactive-current time constant
        KIQoel,   ///< \f$K_\mathrm{IQOEL}\f$ Overexcited reactive-current scaling factor
        TIPoel,   ///< \f$T_\mathrm{IPOEL}\f$ Overexcited active-current time constant
        KIPoel,   ///< \f$K_\mathrm{IPOEL}\f$ Overexcited active-current scaling factor
        TIQuel,   ///< \f$T_\mathrm{IQUEL}\f$ Underexcited reactive-current time constant
        KIQuel,   ///< \f$K_\mathrm{IQUEL}\f$ Underexcited reactive-current scaling factor
        TIPuel,   ///< \f$T_\mathrm{IPUEL}\f$ Underexcited active-current time constant
        KIPuel,   ///< \f$K_\mathrm{IPUEL}\f$ Underexcited active-current scaling factor
        TITscl,   ///< \f$T_\mathrm{IT}\f$ Stator-current time constant
        ITFpu,    ///< \f$I_\mathrm{TF}\f$ Pickup level of the timer
        Iinst,    ///< \f$I_\mathrm{inst}\f$ Instantaneous limit
        IinstUEL, ///< \f$I_\mathrm{instU}\f$ Underexcited instantaneous limit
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
        TSCL,     ///< \f$T_\mathrm{SCL}\f$ Timer reference
        Tmax,     ///< \f$T^{\max}\f$ Maximum timer level
        Tmin,     ///< \f$T^{\min}\f$ Minimum timer level
        KFB,      ///< \f$K_\mathrm{FB}\f$ Timer feedback gain
        SW1,      ///< \f$I_\mathrm{SW1}\f$ Ramp-rate selector
        Krd,      ///< \f$K_\mathrm{RD}\f$ Ramp-down rate of the reference
        Kru,      ///< \f$K_\mathrm{RU}\f$ Ramp-up rate of the reference
        KZRU,     ///< \f$K_\mathrm{ZRU}\f$ Release threshold of the reference
        TVTscl,   ///< \f$T_\mathrm{VT}\f$ Terminal-voltage time constant
        VTmin,    ///< \f$V_\mathrm{Tmin}\f$ Minimum voltage of the overexcited branch
        VTreset,  ///< \f$V_\mathrm{Treset}\f$ Voltage that ramps the reference down
        IQminOEL, ///< \f$I_\mathrm{Qmin}\f$ Minimum reactive current of the overexcited branch
        IQmaxUEL, ///< \f$I_\mathrm{Qmax}\f$ Maximum reactive current of the underexcited branch
        KPref,    ///< \f$K_\mathrm{Pref}\f$ Active-current scaling factor of the reference
      };

      /// Buses for the SCL2C limiter model.
      enum class Scl2cBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the SCL2C limiter model.
      enum class Scl2cSignalInputs : size_t
      {
        ir, ///< Required machine terminal current, real component signal ID
        ii, ///< Required machine terminal current, imaginary component signal ID
      };

      /// Signal outputs for the SCL2C limiter model.
      enum class Scl2cSignalOutputs : size_t
      {
        vscl,    ///< Optional stator current limiter output signal ID
        vscluel, ///< Optional output of the underexcited branch signal ID
        vscloel, ///< Optional output of the overexcited branch signal ID
      };

      /// Variables available through the monitor interface.
      enum class Scl2cMonitorableVariables : size_t
      {
        vscl, ///< Limiter output
        eo,   ///< Error of the overexcited branch
        eu,   ///< Error of the underexcited branch
        ipu,  ///< Filtered stator current (component base)
        iref, ///< Filtered reference (component base)
        tlim, ///< Timer level
      };

      /// Initial values for the SCL2C limiter model.
      enum class Scl2cInitialValues : size_t
      {
        vscl,    ///< Stator current limiter output
        vscluel, ///< Output of the underexcited branch
        vscloel, ///< Output of the overexcited branch
        ir,      ///< Machine terminal current, real component
        ii,      ///< Machine terminal current, imaginary component
      };

      /**
       * @brief Model data for SCL2C: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Scl2c
       */
      template <typename real_type, typename index_type>
      using Scl2cData =
          ComponentData<real_type,
                        index_type,
                        Scl2cParameters,
                        Scl2cBuses,
                        Scl2cSignalInputs,
                        Scl2cSignalOutputs,
                        Scl2cMonitorableVariables,
                        Scl2cInitialValues>;

      /// Type of the manifest of the SCL2C data
      using Scl2cManifest = ComponentManifest<Scl2cParameters,
                                              Scl2cBuses,
                                              Scl2cSignalInputs,
                                              Scl2cSignalOutputs,
                                              Scl2cMonitorableVariables,
                                              Scl2cInitialValues>;

      /// Units, symbols and descriptions of the SCL2C data
      inline constexpr Scl2cManifest SCL2C_MANIFEST{
          .class_name     = "Scl2c",
          .description    = "IEEE SCL2C stator current limiter model with inverse-time and instantaneous limits",
          .parameters     = {{
              {Scl2cParameters::mva, "MVA", "S^\\mathrm{rate}", "Machine power base"},
              {Scl2cParameters::TB1oel, "s", "T_\\mathrm{B1OEL}", "Lag time constant of the second overexcited lead-lag"},
              {Scl2cParameters::TC1oel, "s", "T_\\mathrm{C1OEL}", "Lead time constant of the second overexcited lead-lag"},
              {Scl2cParameters::TB2oel, "s", "T_\\mathrm{B2OEL}", "Lag time constant of the first overexcited lead-lag"},
              {Scl2cParameters::TC2oel, "s", "T_\\mathrm{C2OEL}", "Lead time constant of the first overexcited lead-lag"},
              {Scl2cParameters::KPoel, "p.u.", "K_\\mathrm{POEL}", "Overexcited proportional gain"},
              {Scl2cParameters::KIoel, "p.u./s", "K_\\mathrm{IOEL}", "Overexcited integral gain"},
              {Scl2cParameters::KDoel, "p.u.-s", "K_\\mathrm{DOEL}", "Overexcited derivative gain"},
              {Scl2cParameters::TDoel, "s", "T_\\mathrm{DOEL}", "Overexcited derivative time constant"},
              {Scl2cParameters::VOELmax3, "p.u.", "V_{\\mathrm{OEL}3}^{\\max}", "Maximum overexcited PID controller output"},
              {Scl2cParameters::VOELmin3, "p.u.", "V_{\\mathrm{OEL}3}^{\\min}", "Minimum overexcited PID controller output"},
              {Scl2cParameters::VOELmax2, "p.u.", "V_{\\mathrm{OEL}2}^{\\max}", "Maximum overexcited first lead-lag output"},
              {Scl2cParameters::VOELmin2, "p.u.", "V_{\\mathrm{OEL}2}^{\\min}", "Minimum overexcited first lead-lag output"},
              {Scl2cParameters::VOELmax1, "p.u.", "V_{\\mathrm{OEL}1}^{\\max}", "Maximum overexcited limiter output"},
              {Scl2cParameters::VOELmin1, "p.u.", "V_{\\mathrm{OEL}1}^{\\min}", "Minimum overexcited limiter output"},
              {Scl2cParameters::TB1uel, "s", "T_\\mathrm{B1UEL}", "Lag time constant of the second underexcited lead-lag"},
              {Scl2cParameters::TC1uel, "s", "T_\\mathrm{C1UEL}", "Lead time constant of the second underexcited lead-lag"},
              {Scl2cParameters::TB2uel, "s", "T_\\mathrm{B2UEL}", "Lag time constant of the first underexcited lead-lag"},
              {Scl2cParameters::TC2uel, "s", "T_\\mathrm{C2UEL}", "Lead time constant of the first underexcited lead-lag"},
              {Scl2cParameters::KPuel, "p.u.", "K_\\mathrm{PUEL}", "Underexcited proportional gain"},
              {Scl2cParameters::KIuel, "p.u./s", "K_\\mathrm{IUEL}", "Underexcited integral gain"},
              {Scl2cParameters::KDuel, "p.u.-s", "K_\\mathrm{DUEL}", "Underexcited derivative gain"},
              {Scl2cParameters::TDuel, "s", "T_\\mathrm{DUEL}", "Underexcited derivative time constant"},
              {Scl2cParameters::VUELmax3, "p.u.", "V_{\\mathrm{UEL}3}^{\\max}", "Maximum underexcited PID controller output"},
              {Scl2cParameters::VUELmin3, "p.u.", "V_{\\mathrm{UEL}3}^{\\min}", "Minimum underexcited PID controller output"},
              {Scl2cParameters::VUELmax2, "p.u.", "V_{\\mathrm{UEL}2}^{\\max}", "Maximum underexcited first lead-lag output"},
              {Scl2cParameters::VUELmin2, "p.u.", "V_{\\mathrm{UEL}2}^{\\min}", "Minimum underexcited first lead-lag output"},
              {Scl2cParameters::VUELmax1, "p.u.", "V_{\\mathrm{UEL}1}^{\\max}", "Maximum underexcited limiter output"},
              {Scl2cParameters::VUELmin1, "p.u.", "V_{\\mathrm{UEL}1}^{\\min}", "Minimum underexcited limiter output"},
              {Scl2cParameters::Ireset, "p.u.", "I_\\mathrm{reset}", "Reference bias of a disabled limiter"},
              {Scl2cParameters::TenOEL, "s", "T_\\mathrm{enO}", "Overexcited activation delay"},
              {Scl2cParameters::TenUEL, "s", "T_\\mathrm{enU}", "Underexcited activation delay"},
              {Scl2cParameters::Toff, "s", "T_\\mathrm{off}", "Deactivation delay"},
              {Scl2cParameters::ITHoff, "p.u.", "I_\\mathrm{THoff}", "Deactivation threshold"},
              {Scl2cParameters::TIQoel, "s", "T_\\mathrm{IQOEL}", "Overexcited reactive-current time constant"},
              {Scl2cParameters::KIQoel, "p.u.", "K_\\mathrm{IQOEL}", "Overexcited reactive-current scaling factor"},
              {Scl2cParameters::TIPoel, "s", "T_\\mathrm{IPOEL}", "Overexcited active-current time constant"},
              {Scl2cParameters::KIPoel, "p.u.", "K_\\mathrm{IPOEL}", "Overexcited active-current scaling factor"},
              {Scl2cParameters::TIQuel, "s", "T_\\mathrm{IQUEL}", "Underexcited reactive-current time constant"},
              {Scl2cParameters::KIQuel, "p.u.", "K_\\mathrm{IQUEL}", "Underexcited reactive-current scaling factor"},
              {Scl2cParameters::TIPuel, "s", "T_\\mathrm{IPUEL}", "Underexcited active-current time constant"},
              {Scl2cParameters::KIPuel, "p.u.", "K_\\mathrm{IPUEL}", "Underexcited active-current scaling factor"},
              {Scl2cParameters::TITscl, "s", "T_\\mathrm{IT}", "Stator-current time constant"},
              {Scl2cParameters::ITFpu, "p.u.", "I_\\mathrm{TF}", "Pickup level of the timer"},
              {Scl2cParameters::Iinst, "p.u.", "I_\\mathrm{inst}", "Instantaneous limit"},
              {Scl2cParameters::IinstUEL, "p.u.", "I_\\mathrm{instU}", "Underexcited instantaneous limit"},
              {Scl2cParameters::Ilim, "p.u.", "I_\\mathrm{lim}", "Thermal limit"},
              {Scl2cParameters::TAoel, "s", "T_\\mathrm{A}", "Reference filter time constant"},
              {Scl2cParameters::c1, "exponent", "c_1", "Exponent of the ramp-rate characteristic"},
              {Scl2cParameters::K1, "p.u./s", "K_1", "Gain of the ramp-rate characteristic"},
              {Scl2cParameters::c2, "exponent", "c_2", "Exponent of the timer characteristic"},
              {Scl2cParameters::K2, "p.u.", "K_2", "Gain of the timer characteristic"},
              {Scl2cParameters::VINVmax, "p.u.", "V_\\mathrm{INV}^{\\max}", "Maximum inverse-time output"},
              {Scl2cParameters::VINVmin, "p.u.", "V_\\mathrm{INV}^{\\min}", "Minimum inverse-time output"},
              {Scl2cParameters::Fixedru, "p.u.", "F_\\mathrm{RU}", "Fixed timer input at or below pickup"},
              {Scl2cParameters::Fixedrd, "p.u.", "F_\\mathrm{RD}", "Fixed timer input above pickup"},
              {Scl2cParameters::TSCL, "s", "T_\\mathrm{SCL}", "Timer reference"},
              {Scl2cParameters::Tmax, "s", "T^{\\max}", "Maximum timer level"},
              {Scl2cParameters::Tmin, "s", "T^{\\min}", "Minimum timer level"},
              {Scl2cParameters::KFB, "p.u.", "K_\\mathrm{FB}", "Timer feedback gain"},
              {Scl2cParameters::SW1, "integer", "I_\\mathrm{SW1}", "Ramp-rate selector"},
              {Scl2cParameters::Krd, "p.u./s", "K_\\mathrm{RD}", "Ramp-down rate of the reference"},
              {Scl2cParameters::Kru, "p.u./s", "K_\\mathrm{RU}", "Ramp-up rate of the reference"},
              {Scl2cParameters::KZRU, "p.u.", "K_\\mathrm{ZRU}", "Release threshold of the reference"},
              {Scl2cParameters::TVTscl, "s", "T_\\mathrm{VT}", "Terminal-voltage time constant"},
              {Scl2cParameters::VTmin, "p.u.", "V_\\mathrm{Tmin}", "Minimum voltage of the overexcited branch"},
              {Scl2cParameters::VTreset, "p.u.", "V_\\mathrm{Treset}", "Voltage that ramps the reference down"},
              {Scl2cParameters::IQminOEL, "p.u.", "I_\\mathrm{Qmin}", "Minimum reactive current of the overexcited branch"},
              {Scl2cParameters::IQmaxUEL, "p.u.", "I_\\mathrm{Qmax}", "Maximum reactive current of the underexcited branch"},
              {Scl2cParameters::KPref, "p.u.", "K_\\mathrm{Pref}", "Active-current scaling factor of the reference"},
          }},
          .buses          = {{
              {Scl2cBuses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Scl2cSignalInputs::ir, "Machine terminal current, real component, system base"},
              {Scl2cSignalInputs::ii, "Machine terminal current, imaginary component, system base"},
          }},
          .outputs        = {{
              {Scl2cSignalOutputs::vscl, "Stator current limiter output"},
              {Scl2cSignalOutputs::vscluel, "Output of the underexcited branch"},
              {Scl2cSignalOutputs::vscloel, "Output of the overexcited branch"},
          }},
          .monitors       = {{
              {Scl2cMonitorableVariables::vscl, "p.u.", "Limiter output"},
              {Scl2cMonitorableVariables::eo, "p.u.", "Error of the overexcited branch"},
              {Scl2cMonitorableVariables::eu, "p.u.", "Error of the underexcited branch"},
              {Scl2cMonitorableVariables::ipu, "p.u.", "Filtered stator current, component base"},
              {Scl2cMonitorableVariables::iref, "p.u.", "Filtered reference, component base"},
              {Scl2cMonitorableVariables::tlim, "s", "Timer level"},
          }},
          .initial_values = {{
              {Scl2cInitialValues::vscl, "p.u.", "Stator current limiter output"},
              {Scl2cInitialValues::vscluel, "p.u.", "Output of the underexcited branch"},
              {Scl2cInitialValues::vscloel, "p.u.", "Output of the overexcited branch"},
              {Scl2cInitialValues::ir, "p.u.", "Machine terminal current, real component"},
              {Scl2cInitialValues::ii, "p.u.", "Machine terminal current, imaginary component"},
          }},
      };

      static_assert(SCL2C_MANIFEST.complete());
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
