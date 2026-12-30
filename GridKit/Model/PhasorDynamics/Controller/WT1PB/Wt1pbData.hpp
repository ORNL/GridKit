/**
 * @file Wt1pbData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the WT1PB controller model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Parameter keys for the WT1PB controller model.
      enum class Wt1pbParameters : size_t
      {
        mva,  ///< \f$S^\mathrm{base}\f$ Component power base
        Tr,   ///< \f$T_R\f$ Voltage transducer time constant
        Rmax, ///< \f$r^{\max}\f$ Rate limit for increasing power
        Rmin, ///< \f$r^{\min}\f$ Rate limit for decreasing power
        T,    ///< \f$T_\mathrm{lag}\f$ Lag time constant
        Pmin, ///< \f$P^{\min}\f$ Minimum power setting
        Pset, ///< \f$P_\mathrm{set}\f$ Initial power that enables the reduction
        Vt1,  ///< \f$V_1\f$ Voltage point 1
        T1,   ///< \f$T_1\f$ Duration at voltage point 1
        Vt2,  ///< \f$V_2\f$ Voltage point 2
        T2,   ///< \f$T_2\f$ Duration at voltage point 2
        Vt3,  ///< \f$V_3\f$ Voltage point 3
        T3,   ///< \f$T_3\f$ Duration at voltage point 3
        Vt4,  ///< \f$V_4\f$ Voltage point 4
        T4,   ///< \f$T_4\f$ Duration at voltage point 4
      };

      /// Buses for the WT1PB controller model.
      enum class Wt1pbBuses : size_t
      {
        bus, ///< Terminal bus ID
      };

      /// Signal inputs for the WT1PB controller model.
      enum class Wt1pbSignalInputs : size_t
      {
      };

      /// Signal outputs for the WT1PB controller model.
      enum class Wt1pbSignalOutputs : size_t
      {
        pmech, ///< Required mechanical power output signal ID
      };

      /// Variables available through the monitor interface.
      enum class Wt1pbMonitorableVariables : size_t
      {
        pmech,  ///< Mechanical power output (system base)
        flag,   ///< Power reduction flag
        vtfilt, ///< Filtered terminal voltage
      };

      /// Initial values for the WT1PB controller model.
      enum class Wt1pbInitialValues : size_t
      {
        pmech, ///< Mechanical power output
      };

      /**
       * @brief Model data for WT1PB: parameters, ports, and monitored variables.
       *
       * @tparam real_type Real parameter value type.
       * @tparam index_type Integer index type.
       *
       * @see Wt1pb
       */
      template <typename real_type, typename index_type>
      using Wt1pbData =
          ComponentData<real_type,
                        index_type,
                        Wt1pbParameters,
                        Wt1pbBuses,
                        Wt1pbSignalInputs,
                        Wt1pbSignalOutputs,
                        Wt1pbMonitorableVariables,
                        Wt1pbInitialValues>;

      /// Type of the manifest of the WT1PB data
      using Wt1pbManifest = ComponentManifest<Wt1pbParameters,
                                              Wt1pbBuses,
                                              Wt1pbSignalInputs,
                                              Wt1pbSignalOutputs,
                                              Wt1pbMonitorableVariables,
                                              Wt1pbInitialValues>;

      /// Units, symbols and descriptions of the WT1PB data
      inline constexpr Wt1pbManifest WT1PB_MANIFEST{
          .class_name     = "Wt1pb",
          .description    = "WT1PB is the WECC pitch-control model WT1P_B of type 1 and type 2 wind turbines with active stall",
          .parameters     = {{
              {Wt1pbParameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
              {Wt1pbParameters::Tr, "s", "T_R", "Voltage transducer time constant"},
              {Wt1pbParameters::Rmax, "p.u./s", "r^{\\max}", "Rate limit for increasing power"},
              {Wt1pbParameters::Rmin, "p.u./s", "r^{\\min}", "Rate limit for decreasing power"},
              {Wt1pbParameters::T, "s", "T_\\mathrm{lag}", "Lag time constant"},
              {Wt1pbParameters::Pmin, "p.u.", "P^{\\min}", "Minimum power setting"},
              {Wt1pbParameters::Pset, "p.u.", "P_\\mathrm{set}", "Initial power that enables the reduction"},
              {Wt1pbParameters::Vt1, "p.u.", "V_1", "Voltage point 1"},
              {Wt1pbParameters::T1, "s", "T_1", "Duration at voltage point 1"},
              {Wt1pbParameters::Vt2, "p.u.", "V_2", "Voltage point 2"},
              {Wt1pbParameters::T2, "s", "T_2", "Duration at voltage point 2"},
              {Wt1pbParameters::Vt3, "p.u.", "V_3", "Voltage point 3"},
              {Wt1pbParameters::T3, "s", "T_3", "Duration at voltage point 3"},
              {Wt1pbParameters::Vt4, "p.u.", "V_4", "Voltage point 4"},
              {Wt1pbParameters::T4, "s", "T_4", "Duration at voltage point 4"},
          }},
          .buses          = {{
              {Wt1pbBuses::bus, "Terminal bus"},
          }},
          .inputs         = {},
          .outputs        = {{
              {Wt1pbSignalOutputs::pmech, "Mechanical power output"},
          }},
          .monitors       = {{
              {Wt1pbMonitorableVariables::pmech, "p.u.", "Mechanical power output, system base"},
              {Wt1pbMonitorableVariables::flag, "-", "Power reduction flag"},
              {Wt1pbMonitorableVariables::vtfilt, "p.u.", "Filtered terminal voltage"},
          }},
          .initial_values = {{
              {Wt1pbInitialValues::pmech, "p.u.", "Mechanical power output"},
          }},
      };

      static_assert(WT1PB_MANIFEST.complete());
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
