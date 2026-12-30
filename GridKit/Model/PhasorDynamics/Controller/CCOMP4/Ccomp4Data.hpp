/**
 * @file Ccomp4Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the CCOMP4 controller model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Parameter keys for the CCOMP4 controller model.
      enum class Ccomp4Parameters : size_t
      {
        mva,  ///< \f$S^\mathrm{base}\f$ Component power base
        K1,   ///< \f$K_1\f$ Compensation constant of unit 1
        K2,   ///< \f$K_2\f$ Compensation constant of unit 2
        K3,   ///< \f$K_3\f$ Compensation constant of unit 3
        K4,   ///< \f$K_4\f$ Compensation constant of unit 4
        Kc,   ///< \f$K_c\f$ Overall gain
        T,    ///< \f$T\f$ Time constant
        Vmax, ///< \f$V^{\max}\f$ Maximum compensation voltage
        Vmin, ///< \f$V^{\min}\f$ Minimum compensation voltage
      };

      /// Buses for the CCOMP4 controller model.
      enum class Ccomp4Buses : size_t
      {
        bus,  ///< Terminal bus ID
        bus2, ///< Optional terminal bus ID of unit 2
        bus3, ///< Optional terminal bus ID of unit 3
        bus4, ///< Optional terminal bus ID of unit 4
      };

      /// Signal inputs for the CCOMP4 controller model.
      enum class Ccomp4SignalInputs : size_t
      {
        ir,  ///< Required machine terminal current, real component signal ID
        ii,  ///< Required machine terminal current, imaginary component signal ID
        ir2, ///< Optional terminal current of unit 2, real component signal ID
        ii2, ///< Optional terminal current of unit 2, imaginary component signal ID
        ir3, ///< Optional terminal current of unit 3, real component signal ID
        ii3, ///< Optional terminal current of unit 3, imaginary component signal ID
        ir4, ///< Optional terminal current of unit 4, real component signal ID
        ii4, ///< Optional terminal current of unit 4, imaginary component signal ID
      };

      /// Signal outputs for the CCOMP4 controller model.
      enum class Ccomp4SignalOutputs : size_t
      {
        ec, ///< Required compensated terminal voltage magnitude signal ID
      };

      /// Variables available through the monitor interface.
      enum class Ccomp4MonitorableVariables : size_t
      {
        ec, ///< Compensated terminal voltage magnitude
        vc, ///< Compensation voltage
      };

      /// Initial values for the CCOMP4 controller model.
      enum class Ccomp4InitialValues : size_t
      {
        ec,  ///< Compensated terminal voltage magnitude
        ir,  ///< Machine terminal current, real component
        ii,  ///< Machine terminal current, imaginary component
        ir2, ///< Terminal current of unit 2, real component
        ii2, ///< Terminal current of unit 2, imaginary component
        ir3, ///< Terminal current of unit 3, real component
        ii3, ///< Terminal current of unit 3, imaginary component
        ir4, ///< Terminal current of unit 4, real component
        ii4, ///< Terminal current of unit 4, imaginary component
      };

      /**
       * @brief Model data for CCOMP4: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Ccomp4
       */
      template <typename real_type, typename index_type>
      using Ccomp4Data =
          ComponentData<real_type,
                        index_type,
                        Ccomp4Parameters,
                        Ccomp4Buses,
                        Ccomp4SignalInputs,
                        Ccomp4SignalOutputs,
                        Ccomp4MonitorableVariables,
                        Ccomp4InitialValues>;

      /// Type of the manifest of the CCOMP4 data
      using Ccomp4Manifest = ComponentManifest<Ccomp4Parameters,
                                               Ccomp4Buses,
                                               Ccomp4SignalInputs,
                                               Ccomp4SignalOutputs,
                                               Ccomp4MonitorableVariables,
                                               Ccomp4InitialValues>;

      /// Units, symbols and descriptions of the CCOMP4 data
      inline constexpr Ccomp4Manifest CCOMP4_MANIFEST{
          .class_name     = "Ccomp4",
          .description    = "CCOMP4 is the voltage compensator of a machine that shares its terminal bus with up to three sister units",
          .parameters     = {{
              {Ccomp4Parameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {Ccomp4Parameters::K1, "p.u.", "K_1", "Compensation constant of unit 1"},
              {Ccomp4Parameters::K2, "p.u.", "K_2", "Compensation constant of unit 2"},
              {Ccomp4Parameters::K3, "p.u.", "K_3", "Compensation constant of unit 3"},
              {Ccomp4Parameters::K4, "p.u.", "K_4", "Compensation constant of unit 4"},
              {Ccomp4Parameters::Kc, "p.u.", "K_c", "Overall gain"},
              {Ccomp4Parameters::T, "s", "T", "Time constant"},
              {Ccomp4Parameters::Vmax, "p.u.", "V^{\\max}", "Maximum compensation voltage"},
              {Ccomp4Parameters::Vmin, "p.u.", "V^{\\min}", "Minimum compensation voltage"},
          }},
          .buses          = {{
              {Ccomp4Buses::bus, "Terminal bus"},
              {Ccomp4Buses::bus2, "Terminal bus of unit 2, `bus` when unattached"},
              {Ccomp4Buses::bus3, "Terminal bus of unit 3, `bus` when unattached"},
              {Ccomp4Buses::bus4, "Terminal bus of unit 4, `bus` when unattached"},
          }},
          .inputs         = {{
              {Ccomp4SignalInputs::ir, "Machine terminal current, real component, system base"},
              {Ccomp4SignalInputs::ii, "Machine terminal current, imaginary component, system base"},
              {Ccomp4SignalInputs::ir2, "Terminal current of unit 2, real component, system base"},
              {Ccomp4SignalInputs::ii2, "Terminal current of unit 2, imaginary component, system base"},
              {Ccomp4SignalInputs::ir3, "Terminal current of unit 3, real component, system base"},
              {Ccomp4SignalInputs::ii3, "Terminal current of unit 3, imaginary component, system base"},
              {Ccomp4SignalInputs::ir4, "Terminal current of unit 4, real component, system base"},
              {Ccomp4SignalInputs::ii4, "Terminal current of unit 4, imaginary component, system base"},
          }},
          .outputs        = {{
              {Ccomp4SignalOutputs::ec, "Compensated terminal voltage magnitude"},
          }},
          .monitors       = {{
              {Ccomp4MonitorableVariables::ec, "p.u.", "Compensated terminal voltage magnitude"},
              {Ccomp4MonitorableVariables::vc, "p.u.", "Compensation voltage"},
          }},
          .initial_values = {{
              {Ccomp4InitialValues::ec, "p.u.", "Compensated terminal voltage magnitude"},
              {Ccomp4InitialValues::ir, "p.u.", "Machine terminal current, real component"},
              {Ccomp4InitialValues::ii, "p.u.", "Machine terminal current, imaginary component"},
              {Ccomp4InitialValues::ir2, "p.u.", "Terminal current of unit 2, real component"},
              {Ccomp4InitialValues::ii2, "p.u.", "Terminal current of unit 2, imaginary component"},
              {Ccomp4InitialValues::ir3, "p.u.", "Terminal current of unit 3, real component"},
              {Ccomp4InitialValues::ii3, "p.u.", "Terminal current of unit 3, imaginary component"},
              {Ccomp4InitialValues::ir4, "p.u.", "Terminal current of unit 4, real component"},
              {Ccomp4InitialValues::ii4, "p.u.", "Terminal current of unit 4, imaginary component"},
          }},
      };

      static_assert(CCOMP4_MANIFEST.complete());
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
