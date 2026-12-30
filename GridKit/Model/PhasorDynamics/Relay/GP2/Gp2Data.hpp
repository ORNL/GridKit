/**
 * @file Gp2Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the GP2 relay model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Relay
    {
      /// Parameter keys for the GP2 relay model.
      enum class Gp2Parameters : size_t
      {
        flag, ///< \f$n_\mathrm{flag}\f$ Trip flag
        mva,  ///< \f$S^\mathrm{base}\f$ Component power base
        vuv,  ///< \f$V_\mathrm{uv}\f$ Undervoltage pickup
        tuv,  ///< \f$T_\mathrm{uv}\f$ Undervoltage trip time
        vov,  ///< \f$V_\mathrm{ov}\f$ Overvoltage pickup
        tov,  ///< \f$T_\mathrm{ov}\f$ Overvoltage trip time
        ifoc, ///< \f$I_\mathrm{foc}\f$ Field overcurrent pickup
        kfoc, ///< \f$K_\mathrm{foc}\f$ Field overcurrent time factor
        afoc, ///< \f$A_\mathrm{foc}\f$ Field overcurrent time offset
        fof,  ///< \f$F_\mathrm{of}\f$ Overfrequency pickup
        tof,  ///< \f$T_\mathrm{of}\f$ Overfrequency trip time
        fuf,  ///< \f$F_\mathrm{uf}\f$ Underfrequency pickup
        tuf,  ///< \f$T_\mathrm{uf}\f$ Underfrequency trip time
        isoc, ///< \f$I_\mathrm{soc}\f$ Stator overcurrent pickup
        ksoc, ///< \f$K_\mathrm{soc}\f$ Stator overcurrent time factor
        asoc, ///< \f$A_\mathrm{soc}\f$ Stator overcurrent time offset
        pmtr, ///< \f$P_\mathrm{mtr}\f$ Reverse power pickup
        tmtr, ///< \f$T_\mathrm{mtr}\f$ Reverse power trip time
        affl, ///< \f$I_\mathrm{affl}\f$ Rated field current
      };

      /// Buses for the GP2 relay model.
      enum class Gp2Buses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the GP2 relay model.
      enum class Gp2SignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        pelec, ///< Optional machine electrical power signal ID
        ir,    ///< Optional machine terminal current, real component signal ID
        ii,    ///< Optional machine terminal current, imaginary component signal ID
        ifd,   ///< Optional machine field current signal ID
      };

      /// Signal outputs for the GP2 relay model.
      enum class Gp2SignalOutputs : size_t
      {
        trip, ///< Required trip command signal ID
      };

      /// Variables available through the monitor interface.
      enum class Gp2MonitorableVariables : size_t
      {
        trip,  ///< Trip command
        alarm, ///< Trip command before the trip flag
        xuv,   ///< Normalized undervoltage timer
        xov,   ///< Normalized overvoltage timer
        xfoc,  ///< Normalized field overcurrent timer
        xof,   ///< Normalized overfrequency timer
        xuf,   ///< Normalized underfrequency timer
        xsoc,  ///< Normalized stator overcurrent timer
        xmtr,  ///< Normalized reverse power timer
      };

      /// Initial values for the GP2 relay model.
      enum class Gp2InitialValues : size_t
      {
        trip,  ///< Trip command
        speed, ///< Machine speed deviation
        pelec, ///< Machine electrical power
        ir,    ///< Machine terminal current, real component
        ii,    ///< Machine terminal current, imaginary component
        ifd,   ///< Machine field current
      };

      /**
       * @brief Model data for GP2: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Gp2
       */
      template <typename real_type, typename index_type>
      using Gp2Data =
          ComponentData<real_type,
                        index_type,
                        Gp2Parameters,
                        Gp2Buses,
                        Gp2SignalInputs,
                        Gp2SignalOutputs,
                        Gp2MonitorableVariables,
                        Gp2InitialValues>;

      /// Type of the manifest of the GP2 data
      using Gp2Manifest = ComponentManifest<Gp2Parameters,
                                            Gp2Buses,
                                            Gp2SignalInputs,
                                            Gp2SignalOutputs,
                                            Gp2MonitorableVariables,
                                            Gp2InitialValues>;

      /// Units, symbols and descriptions of the GP2 data
      inline constexpr Gp2Manifest GP2_MANIFEST{
          .class_name     = "Gp2",
          .description    = "GP2 is the generator protection relay [GP1](../GP1/README.md) with an alarm-only option",
          .parameters     = {{
              {Gp2Parameters::flag, "integer", "n_\\mathrm{flag}", "Trip flag"},
              {Gp2Parameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {Gp2Parameters::vuv, "p.u.", "V_\\mathrm{uv}", "Undervoltage pickup"},
              {Gp2Parameters::tuv, "s", "T_\\mathrm{uv}", "Undervoltage trip time"},
              {Gp2Parameters::vov, "p.u.", "V_\\mathrm{ov}", "Overvoltage pickup"},
              {Gp2Parameters::tov, "s", "T_\\mathrm{ov}", "Overvoltage trip time"},
              {Gp2Parameters::ifoc, "p.u.", "I_\\mathrm{foc}", "Field overcurrent pickup"},
              {Gp2Parameters::kfoc, "s", "K_\\mathrm{foc}", "Field overcurrent time factor"},
              {Gp2Parameters::afoc, "-", "A_\\mathrm{foc}", "Field overcurrent time offset"},
              {Gp2Parameters::fof, "p.u.", "F_\\mathrm{of}", "Overfrequency pickup"},
              {Gp2Parameters::tof, "s", "T_\\mathrm{of}", "Overfrequency trip time"},
              {Gp2Parameters::fuf, "p.u.", "F_\\mathrm{uf}", "Underfrequency pickup"},
              {Gp2Parameters::tuf, "s", "T_\\mathrm{uf}", "Underfrequency trip time"},
              {Gp2Parameters::isoc, "p.u.", "I_\\mathrm{soc}", "Stator overcurrent pickup"},
              {Gp2Parameters::ksoc, "s", "K_\\mathrm{soc}", "Stator overcurrent time factor"},
              {Gp2Parameters::asoc, "-", "A_\\mathrm{soc}", "Stator overcurrent time offset"},
              {Gp2Parameters::pmtr, "p.u.", "P_\\mathrm{mtr}", "Reverse power pickup"},
              {Gp2Parameters::tmtr, "s", "T_\\mathrm{mtr}", "Reverse power trip time"},
              {Gp2Parameters::affl, "p.u.", "I_\\mathrm{affl}", "Rated field current"},
          }},
          .buses          = {{
              {Gp2Buses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Gp2SignalInputs::speed, "Machine speed deviation"},
              {Gp2SignalInputs::pelec, "Machine electrical power, system base"},
              {Gp2SignalInputs::ir, "Machine terminal current, real component, system base"},
              {Gp2SignalInputs::ii, "Machine terminal current, imaginary component, system base"},
              {Gp2SignalInputs::ifd, "Machine field current"},
          }},
          .outputs        = {{
              {Gp2SignalOutputs::trip, "Trip command"},
          }},
          .monitors       = {{
              {Gp2MonitorableVariables::trip, "-", "Trip command"},
              {Gp2MonitorableVariables::alarm, "-", "Trip command before the trip flag"},
              {Gp2MonitorableVariables::xuv, "-", "Normalized undervoltage timer"},
              {Gp2MonitorableVariables::xov, "-", "Normalized overvoltage timer"},
              {Gp2MonitorableVariables::xfoc, "-", "Normalized field overcurrent timer"},
              {Gp2MonitorableVariables::xof, "-", "Normalized overfrequency timer"},
              {Gp2MonitorableVariables::xuf, "-", "Normalized underfrequency timer"},
              {Gp2MonitorableVariables::xsoc, "-", "Normalized stator overcurrent timer"},
              {Gp2MonitorableVariables::xmtr, "-", "Normalized reverse power timer"},
          }},
          .initial_values = {{
              {Gp2InitialValues::trip, "-", "Trip command"},
              {Gp2InitialValues::speed, "p.u.", "Machine speed deviation"},
              {Gp2InitialValues::pelec, "p.u.", "Machine electrical power"},
              {Gp2InitialValues::ir, "p.u.", "Machine terminal current, real component"},
              {Gp2InitialValues::ii, "p.u.", "Machine terminal current, imaginary component"},
              {Gp2InitialValues::ifd, "p.u.", "Machine field current"},
          }},
      };

      static_assert(GP2_MANIFEST.complete());
    } // namespace Relay
  } // namespace PhasorDynamics
} // namespace GridKit
