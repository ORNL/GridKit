/**
 * @file Gp1Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the GP1 relay model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Relay
    {
      /// Parameter keys for the GP1 relay model.
      enum class Gp1Parameters : size_t
      {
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

      /// Buses for the GP1 relay model.
      enum class Gp1Buses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the GP1 relay model.
      enum class Gp1SignalInputs : size_t
      {
        speed, ///< Optional machine speed deviation signal ID
        pelec, ///< Optional machine electrical power signal ID
        ir,    ///< Optional machine terminal current, real component signal ID
        ii,    ///< Optional machine terminal current, imaginary component signal ID
        ifd,   ///< Optional machine field current signal ID
      };

      /// Signal outputs for the GP1 relay model.
      enum class Gp1SignalOutputs : size_t
      {
        trip, ///< Required trip command signal ID
      };

      /// Variables available through the monitor interface.
      enum class Gp1MonitorableVariables : size_t
      {
        trip, ///< Trip command
        xuv,  ///< Normalized undervoltage timer
        xov,  ///< Normalized overvoltage timer
        xfoc, ///< Normalized field overcurrent timer
        xof,  ///< Normalized overfrequency timer
        xuf,  ///< Normalized underfrequency timer
        xsoc, ///< Normalized stator overcurrent timer
        xmtr, ///< Normalized reverse power timer
      };

      /// Initial values for the GP1 relay model.
      enum class Gp1InitialValues : size_t
      {
        trip,  ///< Trip command
        speed, ///< Machine speed deviation
        pelec, ///< Machine electrical power
        ir,    ///< Machine terminal current, real component
        ii,    ///< Machine terminal current, imaginary component
        ifd,   ///< Machine field current
      };

      /**
       * @brief Model data for GP1: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Gp1
       */
      template <typename real_type, typename index_type>
      using Gp1Data =
          ComponentData<real_type,
                        index_type,
                        Gp1Parameters,
                        Gp1Buses,
                        Gp1SignalInputs,
                        Gp1SignalOutputs,
                        Gp1MonitorableVariables,
                        Gp1InitialValues>;

      /// Type of the manifest of the GP1 data
      using Gp1Manifest = ComponentManifest<Gp1Parameters,
                                            Gp1Buses,
                                            Gp1SignalInputs,
                                            Gp1SignalOutputs,
                                            Gp1MonitorableVariables,
                                            Gp1InitialValues>;

      /// Units, symbols and descriptions of the GP1 data
      inline constexpr Gp1Manifest GP1_MANIFEST{
          .class_name     = "Gp1",
          .description    = "GP1 is a generic generator protection relay with undervoltage, overvoltage, field overcurrent, overfrequency, underfrequency, stator overcurrent, and reverse power elements",
          .parameters     = {{
              {Gp1Parameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {Gp1Parameters::vuv, "p.u.", "V_\\mathrm{uv}", "Undervoltage pickup"},
              {Gp1Parameters::tuv, "s", "T_\\mathrm{uv}", "Undervoltage trip time"},
              {Gp1Parameters::vov, "p.u.", "V_\\mathrm{ov}", "Overvoltage pickup"},
              {Gp1Parameters::tov, "s", "T_\\mathrm{ov}", "Overvoltage trip time"},
              {Gp1Parameters::ifoc, "p.u.", "I_\\mathrm{foc}", "Field overcurrent pickup"},
              {Gp1Parameters::kfoc, "s", "K_\\mathrm{foc}", "Field overcurrent time factor"},
              {Gp1Parameters::afoc, "-", "A_\\mathrm{foc}", "Field overcurrent time offset"},
              {Gp1Parameters::fof, "p.u.", "F_\\mathrm{of}", "Overfrequency pickup"},
              {Gp1Parameters::tof, "s", "T_\\mathrm{of}", "Overfrequency trip time"},
              {Gp1Parameters::fuf, "p.u.", "F_\\mathrm{uf}", "Underfrequency pickup"},
              {Gp1Parameters::tuf, "s", "T_\\mathrm{uf}", "Underfrequency trip time"},
              {Gp1Parameters::isoc, "p.u.", "I_\\mathrm{soc}", "Stator overcurrent pickup"},
              {Gp1Parameters::ksoc, "s", "K_\\mathrm{soc}", "Stator overcurrent time factor"},
              {Gp1Parameters::asoc, "-", "A_\\mathrm{soc}", "Stator overcurrent time offset"},
              {Gp1Parameters::pmtr, "p.u.", "P_\\mathrm{mtr}", "Reverse power pickup"},
              {Gp1Parameters::tmtr, "s", "T_\\mathrm{mtr}", "Reverse power trip time"},
              {Gp1Parameters::affl, "p.u.", "I_\\mathrm{affl}", "Rated field current"},
          }},
          .buses          = {{
              {Gp1Buses::bus, "Terminal bus"},
          }},
          .inputs         = {{
              {Gp1SignalInputs::speed, "Machine speed deviation"},
              {Gp1SignalInputs::pelec, "Machine electrical power, system base"},
              {Gp1SignalInputs::ir, "Machine terminal current, real component, system base"},
              {Gp1SignalInputs::ii, "Machine terminal current, imaginary component, system base"},
              {Gp1SignalInputs::ifd, "Machine field current"},
          }},
          .outputs        = {{
              {Gp1SignalOutputs::trip, "Trip command"},
          }},
          .monitors       = {{
              {Gp1MonitorableVariables::trip, "-", "Trip command"},
              {Gp1MonitorableVariables::xuv, "-", "Normalized undervoltage timer"},
              {Gp1MonitorableVariables::xov, "-", "Normalized overvoltage timer"},
              {Gp1MonitorableVariables::xfoc, "-", "Normalized field overcurrent timer"},
              {Gp1MonitorableVariables::xof, "-", "Normalized overfrequency timer"},
              {Gp1MonitorableVariables::xuf, "-", "Normalized underfrequency timer"},
              {Gp1MonitorableVariables::xsoc, "-", "Normalized stator overcurrent timer"},
              {Gp1MonitorableVariables::xmtr, "-", "Normalized reverse power timer"},
          }},
          .initial_values = {{
              {Gp1InitialValues::trip, "-", "Trip command"},
              {Gp1InitialValues::speed, "p.u.", "Machine speed deviation"},
              {Gp1InitialValues::pelec, "p.u.", "Machine electrical power"},
              {Gp1InitialValues::ir, "p.u.", "Machine terminal current, real component"},
              {Gp1InitialValues::ii, "p.u.", "Machine terminal current, imaginary component"},
              {Gp1InitialValues::ifd, "p.u.", "Machine field current"},
          }},
      };

      static_assert(GP1_MANIFEST.complete());
    } // namespace Relay
  } // namespace PhasorDynamics
} // namespace GridKit
