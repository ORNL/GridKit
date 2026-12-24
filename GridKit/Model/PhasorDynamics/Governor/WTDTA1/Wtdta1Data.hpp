/**
 * @file Wtdta1Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the WTDTA1 drive-train model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Parameter keys for the WTDTA1 drive-train model.
      enum class Wtdta1Parameters : size_t
      {
        mva,    ///< \f$S^\mathrm{base}\f$ Component power base
        H,      ///< \f$H\f$ Total inertia constant
        Damp,   ///< \f$D\f$ Damping factor of the generator mass
        Htfrac, ///< \f$h_t\f$ Turbine inertia fraction
        Freq1,  ///< \f$f_1\f$ First shaft torsional resonant frequency
        Dshaft, ///< \f$D_\mathrm{shaft}\f$ Shaft damping factor
        W0,     ///< \f$\omega_0\f$ Initial speed
      };

      /// Buses for the WTDTA1 drive-train model.
      enum class Wtdta1Buses : size_t
      {
      };

      /// Signal inputs for the WTDTA1 drive-train model.
      enum class Wtdta1SignalInputs : size_t
      {
        pmech, ///< Optional mechanical power signal ID
        pelec, ///< Required electrical power signal ID
      };

      /// Signal outputs for the WTDTA1 drive-train model.
      enum class Wtdta1SignalOutputs : size_t
      {
        speedt, ///< Optional turbine speed output, absolute per unit signal ID
        speedg, ///< Optional generator speed output, absolute per unit signal ID
      };

      /// Variables available through the monitor interface.
      enum class Wtdta1MonitorableVariables : size_t
      {
        speedt, ///< Turbine speed (absolute)
        speedg, ///< Generator speed (absolute)
        twist,  ///< Shaft angle
        deltag, ///< Generator angle
      };

      /// Initial values for the WTDTA1 drive-train model.
      enum class Wtdta1InitialValues : size_t
      {
        speedt, ///< Turbine speed output, absolute per unit
        speedg, ///< Generator speed output, absolute per unit
        pelec,  ///< Electrical power
        pmech,  ///< Mechanical power
      };

      /**
       * @brief Model data for WTDTA1: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Wtdta1
       */
      template <typename real_type, typename index_type>
      using Wtdta1Data =
          ComponentData<real_type,
                        index_type,
                        Wtdta1Parameters,
                        Wtdta1Buses,
                        Wtdta1SignalInputs,
                        Wtdta1SignalOutputs,
                        Wtdta1MonitorableVariables,
                        Wtdta1InitialValues>;

      /// Type of the manifest of the WTDTA1 data
      using Wtdta1Manifest = ComponentManifest<Wtdta1Parameters,
                                               Wtdta1Buses,
                                               Wtdta1SignalInputs,
                                               Wtdta1SignalOutputs,
                                               Wtdta1MonitorableVariables,
                                               Wtdta1InitialValues>;

      /// Units, symbols and descriptions of the WTDTA1 data
      inline constexpr Wtdta1Manifest WTDTA1_MANIFEST{
          .class_name     = "Wtdta1",
          .description    = "Two-mass wind-turbine drive-train model with generator damping",
          .parameters     = {{
              {Wtdta1Parameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {Wtdta1Parameters::H, "s", "H", "Total inertia constant"},
              {Wtdta1Parameters::Damp, "p.u.", "D", "Damping factor of the generator mass"},
              {Wtdta1Parameters::Htfrac, "p.u.", "h_t", "Turbine inertia fraction"},
              {Wtdta1Parameters::Freq1, "Hz", "f_1", "First shaft torsional resonant frequency"},
              {Wtdta1Parameters::Dshaft, "p.u.", "D_\\mathrm{shaft}", "Shaft damping factor"},
              {Wtdta1Parameters::W0, "p.u.", "\\omega_0", "Initial speed"},
          }},
          .buses          = {},
          .inputs         = {{
              {Wtdta1SignalInputs::pmech, "Mechanical power, system base"},
              {Wtdta1SignalInputs::pelec, "Electrical power, system base"},
          }},
          .outputs        = {{
              {Wtdta1SignalOutputs::speedt, "Turbine speed output, absolute per unit"},
              {Wtdta1SignalOutputs::speedg, "Generator speed output, absolute per unit"},
          }},
          .monitors       = {{
              {Wtdta1MonitorableVariables::speedt, "p.u.", "Turbine speed, absolute"},
              {Wtdta1MonitorableVariables::speedg, "p.u.", "Generator speed, absolute"},
              {Wtdta1MonitorableVariables::twist, "rad", "Shaft angle"},
              {Wtdta1MonitorableVariables::deltag, "rad", "Generator angle"},
          }},
          .initial_values = {{
              {Wtdta1InitialValues::speedt, "p.u.", "Turbine speed output, absolute per unit"},
              {Wtdta1InitialValues::speedg, "p.u.", "Generator speed output, absolute per unit"},
              {Wtdta1InitialValues::pelec, "p.u.", "Electrical power"},
              {Wtdta1InitialValues::pmech, "p.u.", "Mechanical power"},
          }},
      };

      static_assert(WTDTA1_MANIFEST.complete());
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
