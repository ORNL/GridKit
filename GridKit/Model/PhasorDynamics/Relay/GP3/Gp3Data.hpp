/**
 * @file Gp3Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the GP3 relay model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Relay
    {
      /// Parameter keys for the GP3 relay model.
      enum class Gp3Parameters : size_t
      {
        flag1, ///< \f$n_\mathrm{flag}\f$ Trip flag
        flag2, ///< \f$n_\mathrm{mon}\f$ Monitored generators
        mva,   ///< \f$S^\mathrm{base}\f$ Component power base
        vhz,   ///< \f$V_\mathrm{vhz}\f$ Volts per hertz pickup
        tvhz,  ///< \f$T_\mathrm{vhz}\f$ Volts per hertz trip time
        vuv,   ///< \f$V_\mathrm{uv}\f$ Undervoltage pickup
        tvuv,  ///< \f$T_\mathrm{uv}\f$ Undervoltage trip time
        vov,   ///< \f$V_\mathrm{ov}\f$ Overvoltage pickup
        tvov,  ///< \f$T_\mathrm{ov}\f$ Overvoltage trip time
        pmtr,  ///< \f$P_\mathrm{mtr}\f$ Reverse power pickup
        tpmr,  ///< \f$T_\mathrm{mtr}\f$ Reverse power trip time
        Xz1,   ///< \f$X_\mathrm{z1}\f$ Loss-of-field zone 1 diameter
        Xz2,   ///< \f$X_\mathrm{z2}\f$ Loss-of-field zone 2 diameter
        Xoff,  ///< \f$X_\mathrm{off}\f$ Loss-of-field offset
        tz1,   ///< \f$T_\mathrm{z1}\f$ Loss-of-field zone 1 trip time
        tz2,   ///< \f$T_\mathrm{z2}\f$ Loss-of-field zone 2 trip time
        ioc,   ///< \f$I_\mathrm{soc}\f$ Stator overcurrent pickup at 1 p.u. voltage
        koc,   ///< \f$K_\mathrm{soc}\f$ Stator overcurrent time factor
        boc,   ///< \f$B_\mathrm{soc}\f$ Stator overcurrent time offset
        poc,   ///< \f$\alpha_\mathrm{soc}\f$ Stator overcurrent exponent
        troc,  ///< \f$T_\mathrm{soc}\f$ Stator overcurrent reset time
        fof,   ///< \f$F_\mathrm{of}\f$ Overfrequency pickup
        tof,   ///< \f$T_\mathrm{of}\f$ Overfrequency trip time
        fuf,   ///< \f$F_\mathrm{uf}\f$ Underfrequency pickup
        tuf,   ///< \f$T_\mathrm{uf}\f$ Underfrequency trip time
        delp,  ///< \f$P_\mathrm{plu}\f$ Power/load unbalance pickup
        tdelp, ///< \f$T_\mathrm{plu}\f$ Power/load unbalance trip time
        ifoc,  ///< \f$I_\mathrm{foc}\f$ Field overcurrent pickup
        tfoc,  ///< \f$T_\mathrm{foc}\f$ Field overcurrent trip time
      };

      /// Buses for the GP3 relay model.
      enum class Gp3Buses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the GP3 relay model.
      enum class Gp3SignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        pmech, ///< Optional mechanical power signal ID
        pelec, ///< Optional machine electrical power signal ID
        ir,    ///< Optional machine terminal current, real component signal ID
        ii,    ///< Optional machine terminal current, imaginary component signal ID
        ifd,   ///< Optional machine field current signal ID
      };

      /// Signal outputs for the GP3 relay model.
      enum class Gp3SignalOutputs : size_t
      {
        trip, ///< Required trip command signal ID
      };

      /// Variables available through the monitor interface.
      enum class Gp3MonitorableVariables : size_t
      {
        trip,  ///< Trip command
        alarm, ///< Trip command before the trip flag
        xvhz,  ///< Normalized volts per hertz timer
        xuv,   ///< Normalized undervoltage timer
        xov,   ///< Normalized overvoltage timer
        xmtr,  ///< Normalized reverse power timer
        xz1,   ///< Normalized loss-of-field zone 1 timer
        xz2,   ///< Normalized loss-of-field zone 2 timer
        xsoc,  ///< Normalized stator overcurrent timer
        xof,   ///< Normalized overfrequency timer
        xuf,   ///< Normalized underfrequency timer
        xplu,  ///< Normalized power/load unbalance timer
        xfoc,  ///< Normalized field overcurrent timer
      };

      /// Initial values for the GP3 relay model.
      enum class Gp3InitialValues : size_t
      {
        trip,  ///< Trip command
        speed, ///< Machine speed deviation
        pmech, ///< Mechanical power
        pelec, ///< Machine electrical power
        ir,    ///< Machine terminal current, real component
        ii,    ///< Machine terminal current, imaginary component
        ifd,   ///< Machine field current
      };

      /**
       * @brief Model data for GP3: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Gp3
       */
      template <typename real_type, typename index_type>
      using Gp3Data =
          ComponentData<real_type,
                        index_type,
                        Gp3Parameters,
                        Gp3Buses,
                        Gp3SignalInputs,
                        Gp3SignalOutputs,
                        Gp3MonitorableVariables,
                        Gp3InitialValues>;

      /// Type of the manifest of the GP3 data
      using Gp3Manifest = ComponentManifest<Gp3Parameters,
                                            Gp3Buses,
                                            Gp3SignalInputs,
                                            Gp3SignalOutputs,
                                            Gp3MonitorableVariables,
                                            Gp3InitialValues>;

      /// Units, symbols and descriptions of the GP3 data
      inline constexpr Gp3Manifest GP3_MANIFEST{
          .class_name     = "Gp3",
          .description    = "GP3 is the NERC generic generator protection relay",
          .parameters     = {{
              {Gp3Parameters::flag1, "integer", "n_\\mathrm{flag}", "Trip flag"},
              {Gp3Parameters::flag2, "integer", "n_\\mathrm{mon}", "Monitored generators"},
              {Gp3Parameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {Gp3Parameters::vhz, "p.u.", "V_\\mathrm{vhz}", "Volts per hertz pickup"},
              {Gp3Parameters::tvhz, "s", "T_\\mathrm{vhz}", "Volts per hertz trip time"},
              {Gp3Parameters::vuv, "p.u.", "V_\\mathrm{uv}", "Undervoltage pickup"},
              {Gp3Parameters::tvuv, "s", "T_\\mathrm{uv}", "Undervoltage trip time"},
              {Gp3Parameters::vov, "p.u.", "V_\\mathrm{ov}", "Overvoltage pickup"},
              {Gp3Parameters::tvov, "s", "T_\\mathrm{ov}", "Overvoltage trip time"},
              {Gp3Parameters::pmtr, "p.u.", "P_\\mathrm{mtr}", "Reverse power pickup"},
              {Gp3Parameters::tpmr, "s", "T_\\mathrm{mtr}", "Reverse power trip time"},
              {Gp3Parameters::Xz1, "p.u.", "X_\\mathrm{z1}", "Loss-of-field zone 1 diameter"},
              {Gp3Parameters::Xz2, "p.u.", "X_\\mathrm{z2}", "Loss-of-field zone 2 diameter"},
              {Gp3Parameters::Xoff, "p.u.", "X_\\mathrm{off}", "Loss-of-field offset"},
              {Gp3Parameters::tz1, "s", "T_\\mathrm{z1}", "Loss-of-field zone 1 trip time"},
              {Gp3Parameters::tz2, "s", "T_\\mathrm{z2}", "Loss-of-field zone 2 trip time"},
              {Gp3Parameters::ioc, "p.u.", "I_\\mathrm{soc}", "Stator overcurrent pickup at 1 p.u. voltage"},
              {Gp3Parameters::koc, "s", "K_\\mathrm{soc}", "Stator overcurrent time factor"},
              {Gp3Parameters::boc, "s", "B_\\mathrm{soc}", "Stator overcurrent time offset"},
              {Gp3Parameters::poc, "-", "\\alpha_\\mathrm{soc}", "Stator overcurrent exponent"},
              {Gp3Parameters::troc, "s", "T_\\mathrm{soc}", "Stator overcurrent reset time"},
              {Gp3Parameters::fof, "p.u.", "F_\\mathrm{of}", "Overfrequency pickup"},
              {Gp3Parameters::tof, "s", "T_\\mathrm{of}", "Overfrequency trip time"},
              {Gp3Parameters::fuf, "p.u.", "F_\\mathrm{uf}", "Underfrequency pickup"},
              {Gp3Parameters::tuf, "s", "T_\\mathrm{uf}", "Underfrequency trip time"},
              {Gp3Parameters::delp, "p.u.", "P_\\mathrm{plu}", "Power/load unbalance pickup"},
              {Gp3Parameters::tdelp, "s", "T_\\mathrm{plu}", "Power/load unbalance trip time"},
              {Gp3Parameters::ifoc, "p.u.", "I_\\mathrm{foc}", "Field overcurrent pickup"},
              {Gp3Parameters::tfoc, "s", "T_\\mathrm{foc}", "Field overcurrent trip time"},
          }},
          .buses          = {{
              {Gp3Buses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Gp3SignalInputs::speed, "Machine speed deviation"},
              {Gp3SignalInputs::pmech, "Mechanical power, system base"},
              {Gp3SignalInputs::pelec, "Machine electrical power, system base"},
              {Gp3SignalInputs::ir, "Machine terminal current, real component, system base"},
              {Gp3SignalInputs::ii, "Machine terminal current, imaginary component, system base"},
              {Gp3SignalInputs::ifd, "Machine field current"},
          }},
          .outputs        = {{
              {Gp3SignalOutputs::trip, "Trip command"},
          }},
          .monitors       = {{
              {Gp3MonitorableVariables::trip, "-", "Trip command"},
              {Gp3MonitorableVariables::alarm, "-", "Trip command before the trip flag"},
              {Gp3MonitorableVariables::xvhz, "-", "Normalized volts per hertz timer"},
              {Gp3MonitorableVariables::xuv, "-", "Normalized undervoltage timer"},
              {Gp3MonitorableVariables::xov, "-", "Normalized overvoltage timer"},
              {Gp3MonitorableVariables::xmtr, "-", "Normalized reverse power timer"},
              {Gp3MonitorableVariables::xz1, "-", "Normalized loss-of-field zone 1 timer"},
              {Gp3MonitorableVariables::xz2, "-", "Normalized loss-of-field zone 2 timer"},
              {Gp3MonitorableVariables::xsoc, "-", "Normalized stator overcurrent timer"},
              {Gp3MonitorableVariables::xof, "-", "Normalized overfrequency timer"},
              {Gp3MonitorableVariables::xuf, "-", "Normalized underfrequency timer"},
              {Gp3MonitorableVariables::xplu, "-", "Normalized power/load unbalance timer"},
              {Gp3MonitorableVariables::xfoc, "-", "Normalized field overcurrent timer"},
          }},
          .initial_values = {{
              {Gp3InitialValues::trip, "-", "Trip command"},
              {Gp3InitialValues::speed, "p.u.", "Machine speed deviation"},
              {Gp3InitialValues::pmech, "p.u.", "Mechanical power"},
              {Gp3InitialValues::pelec, "p.u.", "Machine electrical power"},
              {Gp3InitialValues::ir, "p.u.", "Machine terminal current, real component"},
              {Gp3InitialValues::ii, "p.u.", "Machine terminal current, imaginary component"},
              {Gp3InitialValues::ifd, "p.u.", "Machine field current"},
          }},
      };

      static_assert(GP3_MANIFEST.complete());
    } // namespace Relay
  } // namespace PhasorDynamics
} // namespace GridKit
