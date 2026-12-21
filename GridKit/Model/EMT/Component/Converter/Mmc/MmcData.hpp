/**
 * @file MmcData.hpp
 * @brief Modular multilevel converter with PV and storage cells.
 */

#pragma once

#include <tuple>

#include <GridKit/Model/EMT/ComponentData.hpp>
#include <GridKit/Model/EMT/Operators/Modulation/PWM/PwmData.hpp>

namespace GridKit
{
  namespace EMT
  {
    enum class MmcParameters : size_t
    {
      Nnormal,
      Npv,
      Ness,
      Vsm,
      Ls,
      Rs,
      Lo,
      Ro,
      Csm,
      grouped,
      Kcirc,
      Ke,
      Kb,
      Kbal,
      Vpv,
      Vess,
      Ress,
      Ldc,
      Cdc,
      Kdc,
      Kpv,
      Ti,
      Tv,
      Tmeas,
      pwm,
    };

    enum class MmcBuses : size_t
    {
      bus,
      vpos,
      vneg,
    };

    enum class MmcInputs : size_t
    {
      theta,
      mdq,
      ppv,
      pess,
    };

    enum class MmcInternalVariables : size_t
    {
      i,
      idc,
      idq,
      vdq,
      n,
      ic,
      vavg,
      ibal,
      vc,
      vlow,
      il,
      outer,
      inner,
    };

    enum class MmcInitialValues : size_t
    {
      i,
      theta,
      mdq,
      ppv,
      pess,
    };

    using MmcManifest = ComponentManifest<MmcParameters, MmcBuses, MmcInputs, Utilities::EmptyEnum, MmcInternalVariables, MmcInitialValues>;

    inline constexpr MmcManifest MMC_MANIFEST{
        .class_name     = "Mmc",
        .description    = "Modular multilevel converter with PV and storage cells",
        .parameters     = {{
            {MmcParameters::Nnormal, "-", "N_n", "Normal cells per arm"},
            {MmcParameters::Npv, "-", "N_{pv}", "PV cells per arm"},
            {MmcParameters::Ness, "-", "N_{ess}", "Storage cells per arm"},
            {MmcParameters::Vsm, "V", "V_{sm}", "Nominal cell voltage"},
            {MmcParameters::Ls, "H", "L_s", "Grid inductance"},
            {MmcParameters::Rs, "ohm", "R_s", "Grid resistance"},
            {MmcParameters::Lo, "H", "L_o", "Arm inductance"},
            {MmcParameters::Ro, "ohm", "R_o", "Arm resistance"},
            {MmcParameters::Csm, "F", "C_{sm}", "Cell capacitance, zero for fixed voltage"},
            {MmcParameters::grouped, "-", "grouped", "Combine identical cells within each arm and type"},
            {MmcParameters::Kcirc, "ohm", "K_c", "Circulating current gain"},
            {MmcParameters::Ke, "A/V", "K_e", "Arm energy feedback gain"},
            {MmcParameters::Kb, "-", "K_b", "Cell voltage balancing gain"},
            {MmcParameters::Kbal, "A/V", "K_{bal}", "Fundamental circulating current per RMS cell voltage deviation"},
            {MmcParameters::Vpv, "V", "V_{pv}", "PV input voltage reference"},
            {MmcParameters::Vess, "V", "V_{ess}", "Storage terminal voltage reference"},
            {MmcParameters::Ress, "ohm", "R_{ess}", "Storage series resistance"},
            {MmcParameters::Ldc, "H", "L_{dc}", "Cell converter inductance"},
            {MmcParameters::Cdc, "F", "C_{dc}", "Cell input capacitance"},
            {MmcParameters::Kdc, "ohm", "K_{dc}", "Cell current control gain"},
            {MmcParameters::Kpv, "S", "K_{pv}", "PV voltage control gain"},
            {MmcParameters::Ti, "s", "T_i", "Current reset time"},
            {MmcParameters::Tv, "s", "T_v", "Voltage and power reset time"},
            {MmcParameters::Tmeas, "s", "T_m", "AC voltage measurement time constant"},
            {MmcParameters::pwm, "-", "PWM", "Cell DC-DC modulation"},
        }},
        .buses          = {{
            {MmcBuses::bus, "Three-phase AC terminal"},
            {MmcBuses::vpos, "Positive DC terminal"},
            {MmcBuses::vneg, "Negative DC terminal"},
        }},
        .inputs         = {{
            {MmcInputs::theta, "Rotating frame angle [rad]"},
            {MmcInputs::mdq, "Modulation signals, d then q"},
            {MmcInputs::ppv, "PV power on the system base"},
            {MmcInputs::pess, "Storage power on the system base"},
        }},
        .outputs        = {},
        .variables      = {{
            {MmcInternalVariables::i, "A", "AC current injection"},
            {MmcInternalVariables::idc, "A", "Positive rail current into the converter"},
            {MmcInternalVariables::idq, "A", "AC current in dq"},
            {MmcInternalVariables::vdq, "V", "AC voltage in dq"},
            {MmcInternalVariables::n, "-", "Arm insertion fractions"},
            {MmcInternalVariables::ic, "A", "Circulating currents"},
            {MmcInternalVariables::vavg, "V", "Mean capacitor voltage per arm"},
            {MmcInternalVariables::ibal, "A", "Balancing current amplitude"},
            {MmcInternalVariables::vc, "V", "Cell capacitor voltages"},
            {MmcInternalVariables::vlow, "V", "Cell input voltages"},
            {MmcInternalVariables::il, "A", "Cell converter inductor currents"},
            {MmcInternalVariables::outer, "A", "Cell voltage or power PI states"},
            {MmcInternalVariables::inner, "V", "Cell current PI states"},
        }},
        .initial_values = {{
            {MmcInitialValues::i, "A", "AC current injection"},
            {MmcInitialValues::theta, "rad", "Rotating frame angle"},
            {MmcInitialValues::mdq, "-", "Modulation signals"},
            {MmcInitialValues::ppv, "p.u.", "PV power"},
            {MmcInitialValues::pess, "p.u.", "Storage power"},
        }},
    };
    static_assert(MMC_MANIFEST.complete());

    template <typename RealT, typename IdxT>
    struct MmcData
    {
      using Parameters = MmcParameters;

      using InitialValues = MmcInitialValues;
      std::map<InitialValues, InitialValue<RealT>> initial_values;

      IdxT                 Nnormal{};
      IdxT                 Npv{};
      IdxT                 Ness{};
      RealT                Vsm{};
      RealT                Ls{};
      RealT                Rs{};
      RealT                Lo{};
      RealT                Ro{};
      RealT                Csm{};
      bool                 grouped{true};
      RealT                Kcirc{};
      RealT                Ke{};
      RealT                Kb{};
      RealT                Kbal{};
      RealT                Vpv{};
      RealT                Vess{};
      RealT                Ress{};
      RealT                Ldc{};
      RealT                Cdc{};
      RealT                Kdc{};
      RealT                Kpv{};
      RealT                Ti{};
      RealT                Tv{};
      RealT                Tmeas{};
      PwmData<RealT, IdxT> pwm{};

      static constexpr std::tuple PARAMETERS{Parameter{Parameters::Nnormal, &MmcData::Nnormal},
                                             Parameter{Parameters::Npv, &MmcData::Npv},
                                             Parameter{Parameters::Ness, &MmcData::Ness},
                                             Parameter{Parameters::Vsm, &MmcData::Vsm},
                                             Parameter{Parameters::Ls, &MmcData::Ls},
                                             Parameter{Parameters::Rs, &MmcData::Rs},
                                             Parameter{Parameters::Lo, &MmcData::Lo},
                                             Parameter{Parameters::Ro, &MmcData::Ro},
                                             Parameter{Parameters::Csm, &MmcData::Csm},
                                             Parameter{Parameters::grouped, &MmcData::grouped},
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
                                             Parameter{Parameters::Tmeas, &MmcData::Tmeas},
                                             Parameter{Parameters::pwm, &MmcData::pwm}};
    };

  } // namespace EMT
} // namespace GridKit
