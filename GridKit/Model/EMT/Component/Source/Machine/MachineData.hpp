/**
 * @file MachineData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for EMT synchronous machines.
 */

#pragma once

#include <cstddef>
#include <tuple>

#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Buses of a `Machine`
    enum class MachineBuses : size_t
    {
      bus, ///< Bus of the machine, phases a, b and c
    };

    /// Parameters of a `Machine`
    enum class MachineParameters : size_t
    {
      S,    ///< Rated three-phase apparent power [VA]
      V,    ///< Rated line-to-line RMS voltage [V]
      f,    ///< Rated electrical frequency [Hz]
      H,    ///< Inertia constant [s]
      F,    ///< Friction torque factor [p.u.]
      Rs,   ///< Stator winding resistance [p.u.]
      Ll,   ///< Stator leakage inductance [p.u.]
      Lmd,  ///< Unsaturated d-axis magnetizing inductance [p.u.]
      Lmq,  ///< Unsaturated q-axis magnetizing inductance [p.u.]
      L0,   ///< Zero-sequence inductance [p.u.]
      Rfd,  ///< Field winding resistance [p.u.]
      Llfd, ///< Field leakage inductance [p.u.]
      R1d,  ///< d-axis damper resistance [p.u.]
      Ll1d, ///< d-axis damper leakage inductance [p.u.]
      R1q,  ///< q-axis damper 1 resistance [p.u.]
      Ll1q, ///< q-axis damper 1 leakage inductance [p.u.]
      R2q,  ///< q-axis damper 2 resistance [p.u.]
      Ll2q, ///< q-axis damper 2 leakage inductance [p.u.]
      S10,  ///< Saturation factor at 1.0 per-unit flux
      S12,  ///< Saturation factor at 1.2 per-unit flux
      Rfe,  ///< Iron-loss resistance [p.u.]
    };

    /// Signal inputs of a `Machine`, in per unit and of size 1
    enum class MachineSignalInputs : size_t
    {
      efd, ///< Field voltage on the exciter base
      pm,  ///< Mechanical power on the system base
    };

    /// Signal outputs of a `Machine`
    enum class MachineSignalOutputs : size_t
    {
      omega, ///< Rotor speed [p.u.]
      ifd,   ///< Field current on the exciter base [p.u.]
      i,     ///< Currents into the bus, size 3 [A]
    };

    /// Monitorable variables of a `Machine`, in per unit and of size 1 unless noted
    enum class MachineMonitorableVariables : size_t
    {
      theta, ///< Electrical rotor angle [rad]
      omega, ///< Rotor speed
      psid,  ///< d-axis stator flux linkage
      psiq,  ///< q-axis stator flux linkage
      psi0,  ///< Zero-sequence stator flux linkage
      psifd, ///< Field flux linkage
      psi1d, ///< d-axis damper flux linkage
      psi1q, ///< q-axis damper 1 flux linkage
      psi2q, ///< q-axis damper 2 flux linkage
      psiad, ///< d-axis air-gap flux linkage
      psiaq, ///< q-axis air-gap flux linkage
      id,    ///< d-axis stator current on the system base
      iq,    ///< q-axis stator current on the system base
      i0,    ///< Zero-sequence stator current on the system base
      ifd,   ///< Field current on the exciter base
      i1d,   ///< d-axis damper current on the system base
      i1q,   ///< q-axis damper 1 current on the system base
      i2q,   ///< q-axis damper 2 current on the system base
      te,    ///< Electrical torque on the system base
      i,     ///< Currents into the bus, size 3 [A]
    };

    /// Initial values of a `Machine`
    enum class MachineInitialValues : size_t
    {
      theta, ///< Electrical rotor angle
      omega, ///< Rotor speed
      pm,    ///< Mechanical power
      efd,   ///< Field voltage
      i,     ///< Currents into the bus
      ifd,   ///< Field current
    };

    /// Data of a `Machine`
    template <typename RealT, typename IdxT>
    struct MachineData
    {
      using Parameters    = MachineParameters;
      using InitialValues = MachineInitialValues;

      static constexpr size_t PHASES{3}; ///< Number of phases

      RealT S{ZERO<RealT>};
      RealT V{ZERO<RealT>};
      RealT f{ZERO<RealT>};
      RealT H{ZERO<RealT>};
      RealT F{ZERO<RealT>};
      RealT Rs{ZERO<RealT>};
      RealT Ll{ZERO<RealT>};
      RealT Lmd{ZERO<RealT>};
      RealT Lmq{ZERO<RealT>};
      RealT L0{ZERO<RealT>}; ///< Zero selects Ll
      RealT Rfd{ZERO<RealT>};
      RealT Llfd{ZERO<RealT>};
      RealT R1d{ZERO<RealT>};
      RealT Ll1d{ZERO<RealT>};
      RealT R1q{ZERO<RealT>};
      RealT Ll1q{ZERO<RealT>};
      RealT R2q{ZERO<RealT>};
      RealT Ll2q{ZERO<RealT>};
      RealT S10{ZERO<RealT>};
      RealT S12{ZERO<RealT>};
      RealT Rfe{ZERO<RealT>};

      std::map<InitialValues, InitialValue<RealT>> initial_values;

      void validateInitialValues(const decltype(initial_values)& values) const
      {
        requireInitialScalar(values, InitialValues::theta);
        requireInitialScalar(values, InitialValues::omega);
        requireInitialScalar(values, InitialValues::pm);
        requireInitialScalar(values, InitialValues::efd);
        requireInitialValue(values, InitialValues::i, PHASES);
        requireInitialScalar(values, InitialValues::ifd);
      }

      static constexpr std::tuple PARAMETERS{Parameter{Parameters::S, &MachineData::S},
                                             Parameter{Parameters::V, &MachineData::V},
                                             Parameter{Parameters::f, &MachineData::f},
                                             Parameter{Parameters::H, &MachineData::H},
                                             Parameter{Parameters::F, &MachineData::F},
                                             Parameter{Parameters::Rs, &MachineData::Rs},
                                             Parameter{Parameters::Ll, &MachineData::Ll},
                                             Parameter{Parameters::Lmd, &MachineData::Lmd},
                                             Parameter{Parameters::Lmq, &MachineData::Lmq},
                                             Parameter{Parameters::L0, &MachineData::L0},
                                             Parameter{Parameters::Rfd, &MachineData::Rfd},
                                             Parameter{Parameters::Llfd, &MachineData::Llfd},
                                             Parameter{Parameters::R1d, &MachineData::R1d},
                                             Parameter{Parameters::Ll1d, &MachineData::Ll1d},
                                             Parameter{Parameters::R1q, &MachineData::R1q},
                                             Parameter{Parameters::Ll1q, &MachineData::Ll1q},
                                             Parameter{Parameters::R2q, &MachineData::R2q},
                                             Parameter{Parameters::Ll2q, &MachineData::Ll2q},
                                             Parameter{Parameters::S10, &MachineData::S10},
                                             Parameter{Parameters::S12, &MachineData::S12},
                                             Parameter{Parameters::Rfe, &MachineData::Rfe}};
    };

    /// Type of the manifest of a `Machine`
    using MachineManifest = ComponentManifest<MachineParameters, MachineBuses, MachineSignalInputs, MachineSignalOutputs, MachineMonitorableVariables, MachineInitialValues>;

    /// Units, symbols and descriptions of a `Machine`
    inline constexpr MachineManifest MACHINE_MANIFEST{
        .class_name     = "Machine",
        .description    = "Three-phase round-rotor synchronous machine in phase coordinates",
        .parameters     = {{
            {MachineParameters::S, "VA", "S_\\mathrm{b}", "Rated three-phase apparent power"},
            {MachineParameters::V, "V", "V_\\mathrm{b}", "Rated line-to-line RMS voltage"},
            {MachineParameters::f, "Hz", "f_\\mathrm{b}", "Rated electrical frequency"},
            {MachineParameters::H, "s", "H", "Inertia constant"},
            {MachineParameters::F, "p.u.", "F", "Friction torque factor"},
            {MachineParameters::Rs, "p.u.", "R_s", "Stator winding resistance"},
            {MachineParameters::Ll, "p.u.", "L_l", "Stator leakage inductance"},
            {MachineParameters::Lmd, "p.u.", "L_\\mathrm{md}", "Unsaturated d-axis magnetizing inductance"},
            {MachineParameters::Lmq, "p.u.", "L_\\mathrm{mq}", "Unsaturated q-axis magnetizing inductance"},
            {MachineParameters::L0, "p.u.", "L_0", "Zero-sequence inductance"},
            {MachineParameters::Rfd, "p.u.", "R_\\mathrm{fd}", "Field winding resistance"},
            {MachineParameters::Llfd, "p.u.", "L_\\mathrm{lfd}", "Field leakage inductance"},
            {MachineParameters::R1d, "p.u.", "R_\\mathrm{1d}", "d-axis damper resistance"},
            {MachineParameters::Ll1d, "p.u.", "L_\\mathrm{l1d}", "d-axis damper leakage inductance"},
            {MachineParameters::R1q, "p.u.", "R_\\mathrm{1q}", "q-axis damper 1 resistance"},
            {MachineParameters::Ll1q, "p.u.", "L_\\mathrm{l1q}", "q-axis damper 1 leakage inductance"},
            {MachineParameters::R2q, "p.u.", "R_\\mathrm{2q}", "q-axis damper 2 resistance"},
            {MachineParameters::Ll2q, "p.u.", "L_\\mathrm{l2q}", "q-axis damper 2 leakage inductance"},
            {MachineParameters::S10, "p.u.", "S(1.0)", "Saturation factor at 1.0 per-unit flux"},
            {MachineParameters::S12, "p.u.", "S(1.2)", "Saturation factor at 1.2 per-unit flux"},
            {MachineParameters::Rfe, "p.u.", "R_\\mathrm{fe}", "Iron-loss resistance"},
        }},
        .buses          = {{
            {MachineBuses::bus, "Bus of the machine, phases a, b and c"},
        }},
        .inputs         = {{
            {MachineSignalInputs::efd, "Field voltage on the exciter base"},
            {MachineSignalInputs::pm, "Mechanical power on the system base"},
        }},
        .outputs        = {{
            {MachineSignalOutputs::omega, "Rotor speed"},
            {MachineSignalOutputs::ifd, "Field current on the exciter base"},
            {MachineSignalOutputs::i, "Currents into the bus"},
        }},
        .monitors       = {{
            {MachineMonitorableVariables::theta, "rad", "Electrical rotor angle"},
            {MachineMonitorableVariables::omega, "p.u.", "Rotor speed"},
            {MachineMonitorableVariables::psid, "p.u.", "d-axis stator flux linkage"},
            {MachineMonitorableVariables::psiq, "p.u.", "q-axis stator flux linkage"},
            {MachineMonitorableVariables::psi0, "p.u.", "Zero-sequence stator flux linkage"},
            {MachineMonitorableVariables::psifd, "p.u.", "Field flux linkage"},
            {MachineMonitorableVariables::psi1d, "p.u.", "d-axis damper flux linkage"},
            {MachineMonitorableVariables::psi1q, "p.u.", "q-axis damper 1 flux linkage"},
            {MachineMonitorableVariables::psi2q, "p.u.", "q-axis damper 2 flux linkage"},
            {MachineMonitorableVariables::psiad, "p.u.", "d-axis air-gap flux linkage"},
            {MachineMonitorableVariables::psiaq, "p.u.", "q-axis air-gap flux linkage"},
            {MachineMonitorableVariables::id, "p.u.", "d-axis stator current on the system base"},
            {MachineMonitorableVariables::iq, "p.u.", "q-axis stator current on the system base"},
            {MachineMonitorableVariables::i0, "p.u.", "Zero-sequence stator current on the system base"},
            {MachineMonitorableVariables::ifd, "p.u.", "Field current on the exciter base"},
            {MachineMonitorableVariables::i1d, "p.u.", "d-axis damper current on the system base"},
            {MachineMonitorableVariables::i1q, "p.u.", "q-axis damper 1 current on the system base"},
            {MachineMonitorableVariables::i2q, "p.u.", "q-axis damper 2 current on the system base"},
            {MachineMonitorableVariables::te, "p.u.", "Electrical torque on the system base"},
            {MachineMonitorableVariables::i, "A", "Currents into the bus"},
        }},
        .initial_values = {{
            {MachineInitialValues::theta, "rad", "Electrical rotor angle"},
            {MachineInitialValues::omega, "p.u.", "Rotor speed"},
            {MachineInitialValues::pm, "p.u.", "Mechanical power on the system base"},
            {MachineInitialValues::efd, "p.u.", "Field voltage on the exciter base"},
            {MachineInitialValues::i, "A", "Currents into the bus"},
            {MachineInitialValues::ifd, "p.u.", "Field current on the exciter base"},
        }},
    };

    static_assert(MACHINE_MANIFEST.complete());
  } // namespace EMT
} // namespace GridKit
