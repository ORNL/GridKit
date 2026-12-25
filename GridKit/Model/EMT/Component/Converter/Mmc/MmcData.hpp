/**
 * @file MmcData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for EMT modular multilevel converters.
 */

#pragma once

#include <cstddef>
#include <tuple>

#include <GridKit/Model/EMT/ComponentData.hpp>
#include <GridKit/Model/EMT/Operators/Modulation/PWM/PwmData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Buses of an `Mmc`
    enum class MmcBuses : size_t
    {
      bus,  ///< Bus of the phase inductors, phases a, b and c
      vpos, ///< Positive rail of the DC link
      vneg, ///< Negative rail of the DC link
    };

    /// Parameters of an `Mmc`
    enum class MmcParameters : size_t
    {
      Nnormal, ///< Number of cells without a supply in each arm
      Npv,     ///< Number of photovoltaic cells in each arm
      Ness,    ///< Number of storage cells in each arm
      grouped, ///< Whether the equal cells of an arm share one set of variables
      Vsm,     ///< Rated cell voltage [V]
      Csm,     ///< Cell capacitance [F]
      Ls,      ///< Inductance between each leg and the bus [H]
      Rs,      ///< Resistance between each leg and the bus [ohm]
      Lo,      ///< Arm inductance [H]
      Ro,      ///< Arm resistance [ohm]
      Kcirc,   ///< Circulating current gain [ohm]
      Ke,      ///< Arm voltage gain [A/V]
      Kb,      ///< Insertion gain that balances the cells of an arm
      Kbal,    ///< Gain of the circulating current that balances the cells of an arm [A/V]
      Vpv,     ///< Voltage reference of a photovoltaic cell supply [V]
      Vess,    ///< Open-circuit voltage of a storage cell supply [V]
      Ress,    ///< Resistance of a storage cell supply [ohm]
      Ldc,     ///< Inductance of a cell supply [H]
      Cdc,     ///< Input capacitance of a cell supply [F]
      Kdc,     ///< Current gain of a cell supply [ohm]
      Kpv,     ///< Voltage gain of a photovoltaic cell supply [S]
      Ti,      ///< Reset time of the current control of a cell supply [s]
      Tv,      ///< Reset time of the voltage or power control of a cell supply [s]
      pwm,     ///< Pulse-width modulation of the cell supplies
    };

    /// Signal inputs of an `Mmc`
    enum class MmcSignalInputs : size_t
    {
      theta, ///< Angle of the d axis [rad]
      mdq,   ///< Modulation signals, d then q
      ppv,   ///< Photovoltaic power into the cells on the system base [p.u.]
      pess,  ///< Storage power into the cells on the system base [p.u.]
    };

    /// Signal outputs of an `Mmc`
    enum class MmcSignalOutputs : size_t
    {
      i,   ///< Phase currents into the bus [A]
      idq, ///< Phase currents, d then q [A]
      vdq, ///< Bus voltages, d then q [V]
    };

    /// Monitorable variables of an `Mmc`
    enum class MmcMonitorableVariables : size_t
    {
      i,    ///< Phase currents into the bus [A]
      idc,  ///< Current that the positive rail supplies [A]
      idq,  ///< Phase currents, d then q [A]
      vdq,  ///< Bus voltages, d then q [V]
      n,    ///< Insertion fraction of each arm
      ic,   ///< Circulating current of each leg [A]
      vavg, ///< Mean cell voltage of each arm [V]
      ibal, ///< Amplitude of the circulating current that balances the cells of an arm [A]
      vc,   ///< Cell voltages of each arm, photovoltaic, storage, then the others [V]
      vlow, ///< Input voltage of each cell supply [V]
      il,   ///< Inductor current of each cell supply [A]
    };

    /// Initial values of an `Mmc`
    enum class MmcInitialValues : size_t
    {
      theta, ///< Angle of the d axis
      mdq,   ///< Modulation signals, d then q
      ppv,   ///< Photovoltaic power into the cells on the system base
      pess,  ///< Storage power into the cells on the system base
      i,     ///< Phase currents into the bus
      idq,   ///< Phase currents, d then q
      vdq,   ///< Bus voltages, d then q
    };

    /// Data of an `Mmc`
    template <typename RealT, typename IdxT>
    struct MmcData
    {
      using Parameters    = MmcParameters;
      using InitialValues = MmcInitialValues;

      static constexpr size_t PHASES{3};

      IdxT                 Nnormal{0};
      IdxT                 Npv{0};
      IdxT                 Ness{0};
      bool                 grouped{true};
      RealT                Vsm{ZERO<RealT>};
      RealT                Csm{ZERO<RealT>};
      RealT                Ls{ZERO<RealT>};
      RealT                Rs{ZERO<RealT>};
      RealT                Lo{ZERO<RealT>};
      RealT                Ro{ZERO<RealT>};
      RealT                Kcirc{ZERO<RealT>};
      RealT                Ke{ZERO<RealT>};
      RealT                Kb{ZERO<RealT>};
      RealT                Kbal{ZERO<RealT>};
      RealT                Vpv{ZERO<RealT>};
      RealT                Vess{ZERO<RealT>};
      RealT                Ress{ZERO<RealT>};
      RealT                Ldc{ZERO<RealT>};
      RealT                Cdc{ZERO<RealT>};
      RealT                Kdc{ZERO<RealT>};
      RealT                Kpv{ZERO<RealT>};
      RealT                Ti{ZERO<RealT>};
      RealT                Tv{ZERO<RealT>};
      PwmData<RealT, IdxT> pwm;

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

      static constexpr std::tuple PARAMETERS{Parameter{Parameters::Nnormal, &MmcData::Nnormal},
                                             Parameter{Parameters::Npv, &MmcData::Npv},
                                             Parameter{Parameters::Ness, &MmcData::Ness},
                                             Parameter{Parameters::grouped, &MmcData::grouped},
                                             Parameter{Parameters::Vsm, &MmcData::Vsm},
                                             Parameter{Parameters::Csm, &MmcData::Csm},
                                             Parameter{Parameters::Ls, &MmcData::Ls},
                                             Parameter{Parameters::Rs, &MmcData::Rs},
                                             Parameter{Parameters::Lo, &MmcData::Lo},
                                             Parameter{Parameters::Ro, &MmcData::Ro},
                                             Parameter{Parameters::Kcirc, &MmcData::Kcirc},
                                             Parameter{Parameters::Ke, &MmcData::Ke},
                                             Parameter{Parameters::Kb, &MmcData::Kb},
                                             Parameter{Parameters::Kbal, &MmcData::Kbal},
                                             Parameter{Parameters::Vpv, &MmcData::Vpv},
                                             Parameter{Parameters::Vess, &MmcData::Vess},
                                             Parameter{Parameters::Ress, &MmcData::Ress},
                                             Parameter{Parameters::Ldc, &MmcData::Ldc},
                                             Parameter{Parameters::Cdc, &MmcData::Cdc},
                                             Parameter{Parameters::Kdc, &MmcData::Kdc},
                                             Parameter{Parameters::Kpv, &MmcData::Kpv},
                                             Parameter{Parameters::Ti, &MmcData::Ti},
                                             Parameter{Parameters::Tv, &MmcData::Tv},
                                             Parameter{Parameters::pwm, &MmcData::pwm}};
    };

    /// Type of the manifest of an `Mmc`
    using MmcManifest = ComponentManifest<MmcParameters, MmcBuses, MmcSignalInputs, MmcSignalOutputs, MmcMonitorableVariables, MmcInitialValues>;

    /// Units, symbols and descriptions of an `Mmc`
    inline constexpr MmcManifest MMC_MANIFEST{
        .class_name     = "Mmc",
        .description    = "Modular multilevel converter with photovoltaic and storage cells",
        .parameters     = {{
            {MmcParameters::Nnormal, "-", "N_{\\mathrm{normal}}", "Number of cells without a supply in each arm"},
            {MmcParameters::Npv, "-", "N_{\\mathrm{pv}}", "Number of photovoltaic cells in each arm"},
            {MmcParameters::Ness, "-", "N_{\\mathrm{ess}}", "Number of storage cells in each arm"},
            {MmcParameters::grouped, "-", "-", "Whether the equal cells of an arm share one set of variables"},
            {MmcParameters::Vsm, "V", "V_{\\mathrm{sm}}", "Rated cell voltage"},
            {MmcParameters::Csm, "F", "C_{\\mathrm{sm}}", "Cell capacitance"},
            {MmcParameters::Ls, "H", "L_s", "Inductance between each leg and the bus"},
            {MmcParameters::Rs, "ohm", "R_s", "Resistance between each leg and the bus"},
            {MmcParameters::Lo, "H", "L_o", "Arm inductance"},
            {MmcParameters::Ro, "ohm", "R_o", "Arm resistance"},
            {MmcParameters::Kcirc, "ohm", "K_{\\mathrm{circ}}", "Circulating current gain"},
            {MmcParameters::Ke, "A/V", "K_e", "Arm voltage gain"},
            {MmcParameters::Kb, "-", "K_b", "Insertion gain that balances the cells of an arm"},
            {MmcParameters::Kbal, "A/V", "K_{\\mathrm{bal}}", "Gain of the circulating current that balances the cells of an arm"},
            {MmcParameters::Vpv, "V", "V_{\\mathrm{pv}}", "Voltage reference of a photovoltaic cell supply"},
            {MmcParameters::Vess, "V", "V_{\\mathrm{ess}}", "Open-circuit voltage of a storage cell supply"},
            {MmcParameters::Ress, "ohm", "R_{\\mathrm{ess}}", "Resistance of a storage cell supply"},
            {MmcParameters::Ldc, "H", "L_{\\mathrm{dc}}", "Inductance of a cell supply"},
            {MmcParameters::Cdc, "F", "C_{\\mathrm{dc}}", "Input capacitance of a cell supply"},
            {MmcParameters::Kdc, "ohm", "K_{\\mathrm{dc}}", "Current gain of a cell supply"},
            {MmcParameters::Kpv, "S", "K_{\\mathrm{pv}}", "Voltage gain of a photovoltaic cell supply"},
            {MmcParameters::Ti, "s", "T_i", "Reset time of the current control of a cell supply"},
            {MmcParameters::Tv, "s", "T_v", "Reset time of the voltage or power control of a cell supply"},
            {MmcParameters::pwm, "-", "\\mathbf{p}", "Pulse-width modulation of the cell supplies"},
        }},
        .buses          = {{
            {MmcBuses::bus, "Bus of the phase inductors, phases a, b and c"},
            {MmcBuses::vpos, "Positive rail of the DC link"},
            {MmcBuses::vneg, "Negative rail of the DC link"},
        }},
        .inputs         = {{
            {MmcSignalInputs::theta, "Angle of the d axis"},
            {MmcSignalInputs::mdq, "Modulation signals, d then q"},
            {MmcSignalInputs::ppv, "Photovoltaic power into the cells on the system base"},
            {MmcSignalInputs::pess, "Storage power into the cells on the system base"},
        }},
        .outputs        = {{
            {MmcSignalOutputs::i, "Phase currents into the bus"},
            {MmcSignalOutputs::idq, "Phase currents, d then q"},
            {MmcSignalOutputs::vdq, "Bus voltages, d then q"},
        }},
        .monitors       = {{
            {MmcMonitorableVariables::i, "A", "Phase currents into the bus"},
            {MmcMonitorableVariables::idc, "A", "Current that the positive rail supplies"},
            {MmcMonitorableVariables::idq, "A", "Phase currents, d then q"},
            {MmcMonitorableVariables::vdq, "V", "Bus voltages, d then q"},
            {MmcMonitorableVariables::n, "-", "Insertion fraction of each arm"},
            {MmcMonitorableVariables::ic, "A", "Circulating current of each leg"},
            {MmcMonitorableVariables::vavg, "V", "Mean cell voltage of each arm"},
            {MmcMonitorableVariables::ibal, "A", "Amplitude of the circulating current that balances the cells of an arm"},
            {MmcMonitorableVariables::vc, "V", "Cell voltages of each arm, photovoltaic, storage, then the others"},
            {MmcMonitorableVariables::vlow, "V", "Input voltage of each cell supply"},
            {MmcMonitorableVariables::il, "A", "Inductor current of each cell supply"},
        }},
        .initial_values = {{
            {MmcInitialValues::theta, "rad", "Angle of the d axis"},
            {MmcInitialValues::mdq, "-", "Modulation signals, d then q"},
            {MmcInitialValues::ppv, "p.u.", "Photovoltaic power into the cells on the system base"},
            {MmcInitialValues::pess, "p.u.", "Storage power into the cells on the system base"},
            {MmcInitialValues::i, "A", "Phase currents into the bus"},
            {MmcInitialValues::idq, "A", "Phase currents, d then q"},
            {MmcInitialValues::vdq, "V", "Bus voltages, d then q"},
        }},
    };

    static_assert(MMC_MANIFEST.complete());
  } // namespace EMT
} // namespace GridKit
