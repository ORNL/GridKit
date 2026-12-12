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

    /// Inputs of a `Machine`, in per unit and of size 1
    enum class MachineInputs : size_t
    {
      efd, ///< \f$E_\mathrm{fd}\f$ Field voltage on the exciter base
      pm,  ///< \f$P_m\f$ Mechanical power on the system base
    };

    /// Outputs of a `Machine`, in per unit and of size 1 unless noted
    enum class MachineOutputs : size_t
    {
      id,  ///< \f$i_d\f$ d-axis stator current
      iq,  ///< \f$i_q\f$ q-axis stator current
      i0,  ///< \f$i_0\f$ Zero-sequence stator current
      ifd, ///< \f$L_\mathrm{md} i_\mathrm{fd}\f$ Field current on the exciter base
      i1d, ///< \f$i_\mathrm{1d}\f$ d-axis damper current
      i1q, ///< \f$i_\mathrm{1q}\f$ q-axis damper 1 current
      i2q, ///< \f$i_\mathrm{2q}\f$ q-axis damper 2 current
      te,  ///< \f$T_e\f$ Electrical torque
      i,   ///< \f$\mathbf{i}\f$ Currents into the bus, size 3 [A]
    };

    /// Parameters of a `Machine`
    enum class MachineParameters : size_t
    {
      S,    ///< \f$S_\mathrm{b}\f$ Rated three-phase apparent power [VA]
      V,    ///< \f$V_\mathrm{b}\f$ Rated line-to-line RMS voltage [V]
      f,    ///< \f$f_\mathrm{b}\f$ Rated electrical frequency [Hz]
      H,    ///< \f$H\f$ Inertia constant [s]
      F,    ///< \f$F\f$ Friction torque factor [p.u.]
      Rs,   ///< \f$R_s\f$ Stator winding resistance [p.u.]
      Ll,   ///< \f$L_l\f$ Stator leakage inductance [p.u.]
      Lmd,  ///< \f$L_\mathrm{md}\f$ Unsaturated d-axis magnetizing inductance [p.u.]
      Lmq,  ///< \f$L_\mathrm{mq}\f$ Unsaturated q-axis magnetizing inductance [p.u.]
      L0,   ///< \f$L_0\f$ Zero-sequence inductance [p.u.]
      Rfd,  ///< \f$R_\mathrm{fd}\f$ Field winding resistance [p.u.]
      Llfd, ///< \f$L_\mathrm{lfd}\f$ Field leakage inductance [p.u.]
      R1d,  ///< \f$R_\mathrm{1d}\f$ d-axis damper resistance [p.u.]
      Ll1d, ///< \f$L_\mathrm{l1d}\f$ d-axis damper leakage inductance [p.u.]
      R1q,  ///< \f$R_\mathrm{1q}\f$ q-axis damper 1 resistance [p.u.]
      Ll1q, ///< \f$L_\mathrm{l1q}\f$ q-axis damper 1 leakage inductance [p.u.]
      R2q,  ///< \f$R_\mathrm{2q}\f$ q-axis damper 2 resistance [p.u.]
      Ll2q, ///< \f$L_\mathrm{l2q}\f$ q-axis damper 2 leakage inductance [p.u.]
      S10,  ///< \f$S(1.0)\f$ Saturation factor at 1.0 per-unit flux
      S12,  ///< \f$S(1.2)\f$ Saturation factor at 1.2 per-unit flux
      Rfe,  ///< \f$R_\mathrm{fe}\f$ Iron-loss resistance [p.u.]
    };

    /// Internal variables of a `Machine`, in per unit and of size 1
    enum class MachineInternalVariables : size_t
    {
      theta, ///< \f$\theta\f$ Electrical rotor angle [rad]
      omega, ///< \f$\omega_r\f$ Rotor speed
      psid,  ///< \f$\psi_d\f$ d-axis stator flux linkage
      psiq,  ///< \f$\psi_q\f$ q-axis stator flux linkage
      psi0,  ///< \f$\psi_0\f$ Zero-sequence stator flux linkage
      psifd, ///< \f$\psi_\mathrm{fd}\f$ Field flux linkage
      psi1d, ///< \f$\psi_\mathrm{1d}\f$ d-axis damper flux linkage
      psi1q, ///< \f$\psi_\mathrm{1q}\f$ q-axis damper 1 flux linkage
      psi2q, ///< \f$\psi_\mathrm{2q}\f$ q-axis damper 2 flux linkage
      psiad, ///< \f$\psi_\mathrm{ad}\f$ d-axis air-gap flux linkage
      psiaq, ///< \f$\psi_\mathrm{aq}\f$ q-axis air-gap flux linkage
    };

    /// Data of a `Machine`
    template <typename RealT, typename IdxT>
    struct MachineData
    {
      using Parameters = MachineParameters;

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
    using MachineManifest = ComponentManifest<MachineParameters, MachineBuses, MachineInputs, MachineOutputs, MachineInternalVariables>;

    /// Units, symbols and descriptions of a `Machine`
    inline constexpr MachineManifest MACHINE_MANIFEST{
        .class_name  = "Machine",
        .description = "Three-phase round-rotor synchronous machine in phase coordinates",
        .parameters  = {{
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
        .buses       = {{
            {MachineBuses::bus, "Bus of the machine, phases a, b and c"},
        }},
        .inputs      = {{
            {MachineInputs::efd, "Field voltage on the exciter base"},
            {MachineInputs::pm, "Mechanical power on the system base"},
        }},
        .outputs     = {{
            {MachineOutputs::id, "d-axis stator current"},
            {MachineOutputs::iq, "q-axis stator current"},
            {MachineOutputs::i0, "Zero-sequence stator current"},
            {MachineOutputs::ifd, "Field current on the exciter base"},
            {MachineOutputs::i1d, "d-axis damper current"},
            {MachineOutputs::i1q, "q-axis damper 1 current"},
            {MachineOutputs::i2q, "q-axis damper 2 current"},
            {MachineOutputs::te, "Electrical torque"},
            {MachineOutputs::i, "Currents into the bus"},
        }},
        .variables   = {{
            {MachineInternalVariables::theta, "rad", "Electrical rotor angle"},
            {MachineInternalVariables::omega, "p.u.", "Rotor speed"},
            {MachineInternalVariables::psid, "p.u.", "d-axis stator flux linkage"},
            {MachineInternalVariables::psiq, "p.u.", "q-axis stator flux linkage"},
            {MachineInternalVariables::psi0, "p.u.", "Zero-sequence stator flux linkage"},
            {MachineInternalVariables::psifd, "p.u.", "Field flux linkage"},
            {MachineInternalVariables::psi1d, "p.u.", "d-axis damper flux linkage"},
            {MachineInternalVariables::psi1q, "p.u.", "q-axis damper 1 flux linkage"},
            {MachineInternalVariables::psi2q, "p.u.", "q-axis damper 2 flux linkage"},
            {MachineInternalVariables::psiad, "p.u.", "d-axis air-gap flux linkage"},
            {MachineInternalVariables::psiaq, "p.u.", "q-axis air-gap flux linkage"},
        }},
    };

    static_assert(MACHINE_MANIFEST.complete());
  } // namespace EMT
} // namespace GridKit
