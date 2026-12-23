/**
 * @file Wt12t1Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the WT12T1 drive-train model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the WT12T1 drive-train model.
      enum class Wt12t1Parameters : size_t
      {
        mva,    ///< \f$S^\mathrm{base}\f$ Component power base
        H,      ///< \f$H\f$ Total inertia constant
        Damp,   ///< \f$D\f$ Damping factor of the generator mass
        Htfrac, ///< \f$h_t\f$ Turbine inertia fraction
        Freq1,  ///< \f$f_1\f$ First shaft torsional resonant frequency
        DShaft, ///< \f$D_\mathrm{shaft}\f$ Shaft damping factor
      };

      /// Buses for the WT12T1 drive-train model.
      enum class Wt12t1Buses : size_t
      {
      };

      /// Signal inputs for the WT12T1 drive-train model.
      enum class Wt12t1SignalInputs : size_t
      {
        pmech, ///< Optional mechanical power signal ID
        pelec, ///< Required electrical power signal ID
      };

      /// Signal outputs for the WT12T1 drive-train model.
      enum class Wt12t1SignalOutputs : size_t
      {
        speedt, ///< Optional turbine speed deviation signal ID
        speedg, ///< Optional generator speed deviation signal ID
      };

      /// Variables available through the monitor interface.
      enum class Wt12t1MonitorableVariables : size_t
      {
        speedt, ///< Turbine speed deviation
        speedg, ///< Generator speed deviation
        twist,  ///< Shaft angle
        deltag, ///< Generator angle deviation
      };

      /// Initial values for the WT12T1 drive-train model.
      enum class Wt12t1InitialValues : size_t
      {
        speedt, ///< Turbine speed deviation
        speedg, ///< Generator speed deviation
        pelec,  ///< Electrical power
        pmech,  ///< Mechanical power
      };

      /**
       * @brief Model data for WT12T1: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Wt12t1
       */
      template <typename real_type, typename index_type>
      using Wt12t1Data =
          ComponentData<real_type,
                        index_type,
                        Wt12t1Parameters,
                        Wt12t1Buses,
                        Wt12t1SignalInputs,
                        Wt12t1SignalOutputs,
                        Wt12t1MonitorableVariables,
                        Wt12t1InitialValues>;

      /// Type of the manifest of the WT12T1 data
      using Wt12t1Manifest = ComponentManifest<Wt12t1Parameters,
                                               Wt12t1Buses,
                                               Wt12t1SignalInputs,
                                               Wt12t1SignalOutputs,
                                               Wt12t1MonitorableVariables,
                                               Wt12t1InitialValues>;

      /// Units, symbols and descriptions of the WT12T1 data
      inline constexpr Wt12t1Manifest WT12T1_MANIFEST{
          .class_name     = "Wt12t1",
          .description    = "Two-mass drive-train model of type 1 and type 2 wind turbines",
          .parameters     = {{
              {Wt12t1Parameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {Wt12t1Parameters::H, "s", "H", "Total inertia constant"},
              {Wt12t1Parameters::Damp, "p.u.", "D", "Damping factor of the generator mass"},
              {Wt12t1Parameters::Htfrac, "-", "h_t", "Turbine inertia fraction"},
              {Wt12t1Parameters::Freq1, "Hz", "f_1", "First shaft torsional resonant frequency"},
              {Wt12t1Parameters::DShaft, "p.u.", "D_\\mathrm{shaft}", "Shaft damping factor"},
          }},
          .buses          = {},
          .inputs         = {{
              {Wt12t1SignalInputs::pmech, "Mechanical power, system base"},
              {Wt12t1SignalInputs::pelec, "Electrical power, system base"},
          }},
          .outputs        = {{
              {Wt12t1SignalOutputs::speedt, "Turbine speed deviation"},
              {Wt12t1SignalOutputs::speedg, "Generator speed deviation"},
          }},
          .monitors       = {{
              {Wt12t1MonitorableVariables::speedt, "p.u.", "Turbine speed deviation"},
              {Wt12t1MonitorableVariables::speedg, "p.u.", "Generator speed deviation"},
              {Wt12t1MonitorableVariables::twist, "rad", "Shaft angle"},
              {Wt12t1MonitorableVariables::deltag, "rad", "Generator angle deviation"},
          }},
          .initial_values = {{
              {Wt12t1InitialValues::speedt, "p.u.", "Turbine speed deviation"},
              {Wt12t1InitialValues::speedg, "p.u.", "Generator speed deviation"},
              {Wt12t1InitialValues::pelec, "p.u.", "Electrical power"},
              {Wt12t1InitialValues::pmech, "p.u.", "Mechanical power"},
          }},
      };

      static_assert(WT12T1_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
