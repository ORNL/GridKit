/**
 * @file MmcAverageData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the average model of EMT modular multilevel converters.
 */

#pragma once

#include <cstddef>
#include <tuple>

#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Buses of an `MmcAverage`
    enum class MmcAverageBuses : size_t
    {
      bus,  ///< Bus of the phase inductors, phases a, b and c
      vpos, ///< Positive rail of the DC link
      vneg, ///< Negative rail of the DC link
    };

    /// Parameters of an `MmcAverage`
    enum class MmcAverageParameters : size_t
    {
      Varm, ///< Sum of the cell voltages of an arm [V]
      Ls,   ///< Inductance between each leg and the bus [H]
      Rs,   ///< Resistance between each leg and the bus [ohm]
      Lo,   ///< Arm inductance [H]
      Ro,   ///< Arm resistance [ohm]
    };

    /// Signal inputs of an `MmcAverage`
    enum class MmcAverageSignalInputs : size_t
    {
      theta, ///< Angle of the d axis [rad]
      mdq,   ///< Modulation signals, d then q
      ppv,   ///< Photovoltaic power into the cells on the system base [p.u.]
      pess,  ///< Storage power into the cells on the system base [p.u.]
    };

    /// Signal outputs of an `MmcAverage`
    enum class MmcAverageSignalOutputs : size_t
    {
      i,   ///< Phase currents into the bus [A]
      idq, ///< Phase currents, d then q [A]
      vdq, ///< Bus voltages, d then q [V]
    };

    /// Monitorable variables of an `MmcAverage`
    enum class MmcAverageMonitorableVariables : size_t
    {
      i,   ///< Phase currents into the bus [A]
      idc, ///< Current that the positive rail supplies [A]
      idq, ///< Phase currents, d then q [A]
      vdq, ///< Bus voltages, d then q [V]
    };

    /// Initial values of an `MmcAverage`
    enum class MmcAverageInitialValues : size_t
    {
      theta, ///< Angle of the d axis
      mdq,   ///< Modulation signals, d then q
      ppv,   ///< Photovoltaic power into the cells on the system base
      pess,  ///< Storage power into the cells on the system base
      i,     ///< Phase currents into the bus
      idq,   ///< Phase currents, d then q
      vdq,   ///< Bus voltages, d then q
    };

    /// Data of an `MmcAverage`
    template <typename RealT, typename IdxT>
    struct MmcAverageData
    {
      using Parameters    = MmcAverageParameters;
      using InitialValues = MmcAverageInitialValues;

      static constexpr size_t PHASES{3};

      RealT Varm{ZERO<RealT>};
      RealT Ls{ZERO<RealT>};
      RealT Rs{ZERO<RealT>};
      RealT Lo{ZERO<RealT>};
      RealT Ro{ZERO<RealT>};

      std::map<InitialValues, InitialValue<RealT>> initial_values;

      void validateInitialValues(const decltype(initial_values)& values) const
      {
        requireInitialScalar(values, InitialValues::theta);
        requireInitialValue(values, InitialValues::mdq, 2);
        requireInitialScalar(values, InitialValues::ppv);
        requireInitialScalar(values, InitialValues::pess);
        requireInitialValue(values, InitialValues::i, PHASES);
        requireInitialValue(values, InitialValues::idq, 2);
        requireInitialValue(values, InitialValues::vdq, 2);
      }

      static constexpr std::tuple PARAMETERS{Parameter{Parameters::Varm, &MmcAverageData::Varm},
                                             Parameter{Parameters::Ls, &MmcAverageData::Ls},
                                             Parameter{Parameters::Rs, &MmcAverageData::Rs},
                                             Parameter{Parameters::Lo, &MmcAverageData::Lo},
                                             Parameter{Parameters::Ro, &MmcAverageData::Ro}};
    };

    /// Type of the manifest of an `MmcAverage`
    using MmcAverageManifest = ComponentManifest<MmcAverageParameters, MmcAverageBuses, MmcAverageSignalInputs, MmcAverageSignalOutputs, MmcAverageMonitorableVariables, MmcAverageInitialValues>;

    /// Units, symbols and descriptions of an `MmcAverage`
    inline constexpr MmcAverageManifest MMCAVERAGE_MANIFEST{
        .class_name     = "MmcAverage",
        .description    = "Modular multilevel converter with constant cell voltages",
        .parameters     = {{
            {MmcAverageParameters::Varm, "V", "V_{\\mathrm{arm}}", "Sum of the cell voltages of an arm"},
            {MmcAverageParameters::Ls, "H", "L_s", "Inductance between each leg and the bus"},
            {MmcAverageParameters::Rs, "ohm", "R_s", "Resistance between each leg and the bus"},
            {MmcAverageParameters::Lo, "H", "L_o", "Arm inductance"},
            {MmcAverageParameters::Ro, "ohm", "R_o", "Arm resistance"},
        }},
        .buses          = {{
            {MmcAverageBuses::bus, "Bus of the phase inductors, phases a, b and c"},
            {MmcAverageBuses::vpos, "Positive rail of the DC link"},
            {MmcAverageBuses::vneg, "Negative rail of the DC link"},
        }},
        .inputs         = {{
            {MmcAverageSignalInputs::theta, "Angle of the d axis"},
            {MmcAverageSignalInputs::mdq, "Modulation signals, d then q"},
            {MmcAverageSignalInputs::ppv, "Photovoltaic power into the cells on the system base"},
            {MmcAverageSignalInputs::pess, "Storage power into the cells on the system base"},
        }},
        .outputs        = {{
            {MmcAverageSignalOutputs::i, "Phase currents into the bus"},
            {MmcAverageSignalOutputs::idq, "Phase currents, d then q"},
            {MmcAverageSignalOutputs::vdq, "Bus voltages, d then q"},
        }},
        .monitors       = {{
            {MmcAverageMonitorableVariables::i, "A", "Phase currents into the bus"},
            {MmcAverageMonitorableVariables::idc, "A", "Current that the positive rail supplies"},
            {MmcAverageMonitorableVariables::idq, "A", "Phase currents, d then q"},
            {MmcAverageMonitorableVariables::vdq, "V", "Bus voltages, d then q"},
        }},
        .initial_values = {{
            {MmcAverageInitialValues::theta, "rad", "Angle of the d axis"},
            {MmcAverageInitialValues::mdq, "-", "Modulation signals, d then q"},
            {MmcAverageInitialValues::ppv, "p.u.", "Photovoltaic power into the cells on the system base"},
            {MmcAverageInitialValues::pess, "p.u.", "Storage power into the cells on the system base"},
            {MmcAverageInitialValues::i, "A", "Phase currents into the bus"},
            {MmcAverageInitialValues::idq, "A", "Phase currents, d then q"},
            {MmcAverageInitialValues::vdq, "V", "Bus voltages, d then q"},
        }},
    };

    static_assert(MMCAVERAGE_MANIFEST.complete());
  } // namespace EMT
} // namespace GridKit
