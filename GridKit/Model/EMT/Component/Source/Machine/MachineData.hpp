/**
 * @file MachineData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for EMT synchronous machines.
 */

#pragma once

#include <cstddef>

#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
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
      S10,  ///< Saturation factor at 1.0 per-unit flux [p.u.]
      S12,  ///< Saturation factor at 1.2 per-unit flux [p.u.]
      Rfe,  ///< Iron-loss resistance [p.u.]
    };

    /// Buses of a `Machine`
    enum class MachineBuses : size_t
    {
      bus, ///< Bus of the machine, phases a, b and c
    };

    /// Signal inputs of a `Machine`
    enum class MachineSignalInputs : size_t
    {
      pmech, ///< Mechanical power on the system base [p.u.]
      efd,   ///< Field voltage on the exciter base [p.u.]
    };

    /// Signal outputs of a `Machine`
    enum class MachineSignalOutputs : size_t
    {
      speed, ///< Machine speed deviation [p.u.]
      ifd,   ///< Field current on the exciter base [p.u.]
      i,     ///< Current injection into the bus, phases a, b and c [A]
    };

    /// Monitorable variables of a `Machine`
    enum class MachineMonitorableVariables : size_t
    {
      theta, ///< Electrical rotor angle [rad]
      omega, ///< Machine speed deviation [p.u.]
      speed, ///< Per-unit machine speed [p.u.]
      psid,  ///< d-axis stator flux linkage [p.u.]
      psiq,  ///< q-axis stator flux linkage [p.u.]
      psi0,  ///< Zero-sequence stator flux linkage [p.u.]
      psifd, ///< Field flux linkage [p.u.]
      psi1d, ///< d-axis damper flux linkage [p.u.]
      psi1q, ///< q-axis damper 1 flux linkage [p.u.]
      psi2q, ///< q-axis damper 2 flux linkage [p.u.]
      psiad, ///< d-axis air-gap flux linkage [p.u.]
      psiaq, ///< q-axis air-gap flux linkage [p.u.]
      id,    ///< d-axis stator current on the system base [p.u.]
      iq,    ///< q-axis stator current on the system base [p.u.]
      i0,    ///< Zero-sequence stator current on the system base [p.u.]
      ifd,   ///< Field current on the exciter base [p.u.]
      i1d,   ///< d-axis damper current on the system base [p.u.]
      i1q,   ///< q-axis damper 1 current on the system base [p.u.]
      i2q,   ///< q-axis damper 2 current on the system base [p.u.]
      te,    ///< Electrical torque on the system base [p.u.]
      i,     ///< Current injection into the bus [A]
    };

    /// Initial values of a `Machine`
    enum class MachineInitialValues : size_t
    {
      pmech, ///< Mechanical power
      efd,   ///< Field voltage
      speed, ///< Machine speed deviation
      ifd,   ///< Field current
      i,     ///< Current injection into the bus
      theta, ///< Electrical rotor angle
    };

    /// Contains modeling data for a `Machine`
    template <typename real_type, typename index_type>
    using MachineData =
        ComponentData<real_type,
                      index_type,
                      MachineParameters,
                      MachineBuses,
                      MachineSignalInputs,
                      MachineSignalOutputs,
                      MachineMonitorableVariables,
                      MachineInitialValues>;

    /// Type of the manifest of a `Machine`
    using MachineManifest = ComponentManifest<MachineParameters,
                                              MachineBuses,
                                              MachineSignalInputs,
                                              MachineSignalOutputs,
                                              MachineMonitorableVariables,
                                              MachineInitialValues>;

    /// Units, symbols and descriptions of a `Machine`
    inline constexpr MachineManifest MACHINE_MANIFEST{
        .class_name     = "Machine",
        .description    = "Three-phase round-rotor synchronous machine",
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
            {MachineSignalInputs::pmech, "Mechanical power on the system base"},
            {MachineSignalInputs::efd, "Field voltage on the exciter base"},
        }},
        .outputs        = {{
            {MachineSignalOutputs::speed, "Machine speed deviation"},
            {MachineSignalOutputs::ifd, "Field current on the exciter base"},
            {MachineSignalOutputs::i, "Current injection into the bus, phases a, b and c"},
        }},
        .monitors       = {{
            {MachineMonitorableVariables::theta, "rad", "Electrical rotor angle"},
            {MachineMonitorableVariables::omega, "p.u.", "Machine speed deviation"},
            {MachineMonitorableVariables::speed, "p.u.", "Per-unit machine speed"},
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
            {MachineMonitorableVariables::i, "A", "Current injection into the bus"},
        }},
        .initial_values = {{
            {MachineInitialValues::pmech, "p.u.", "Mechanical power on the system base"},
            {MachineInitialValues::efd, "p.u.", "Field voltage on the exciter base"},
            {MachineInitialValues::speed, "p.u.", "Machine speed deviation"},
            {MachineInitialValues::ifd, "p.u.", "Field current on the exciter base"},
            {MachineInitialValues::i, "A", "Current injection into the bus"},
            {MachineInitialValues::theta, "rad", "Electrical rotor angle"},
        }},
    };

    static_assert(MACHINE_MANIFEST.complete() && MACHINE_MANIFEST.signalsComplete());
  } // namespace EMT
} // namespace GridKit
