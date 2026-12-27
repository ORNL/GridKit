/**
 * @file Machine.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT synchronous machine.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/EMT/Component/Source/Machine/MachineData.hpp>
#include <GridKit/Model/EMT/Device.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Internal variables of a `Machine`
    enum class MachineInternalVariables : size_t
    {
      THETA, ///< Electrical rotor angle [rad]
      OMEGA, ///< Machine speed deviation [p.u.]
      PSID,  ///< d-axis stator flux linkage [p.u.]
      PSIQ,  ///< q-axis stator flux linkage [p.u.]
      PSI0,  ///< Zero-sequence stator flux linkage [p.u.]
      PSIFD, ///< Field flux linkage [p.u.]
      PSI1D, ///< d-axis damper flux linkage [p.u.]
      PSI1Q, ///< q-axis damper 1 flux linkage [p.u.]
      PSI2Q, ///< q-axis damper 2 flux linkage [p.u.]
      PSIAD, ///< d-axis air-gap flux linkage [p.u.]
      PSIAQ, ///< q-axis air-gap flux linkage [p.u.]
      IFD,   ///< Field current on the exciter base [p.u.]
      IA,    ///< Current injection into the bus, phase a [A]
      IB,    ///< Current injection into the bus, phase b [A]
      IC,    ///< Current injection into the bus, phase c [A]
    };

    /// External variables of a `Machine`
    enum class MachineExternalVariables : size_t
    {
      VA,    ///< Bus voltage, phase a [V]
      VB,    ///< Bus voltage, phase b [V]
      VC,    ///< Bus voltage, phase c [V]
      PMECH, ///< Mechanical power on the system base [p.u.]
      EFD,   ///< Field voltage on the exciter base [p.u.]
    };

    /// Coupling terms of a `Machine`
    enum class MachineCouplingTerms : size_t
    {
      IA, ///< Current injected into phase a of the bus [A]
      IB, ///< Current injected into phase b of the bus [A]
      IC, ///< Current injected into phase c of the bus [A]
    };

    /// Three-phase round-rotor synchronous machine
    template <typename scalar_type, typename index_type>
    class Machine final : public Device<scalar_type, index_type, Machine, MachineData>
    {
      using Component<scalar_type, index_type>::y_;
      using Component<scalar_type, index_type>::yp_;
      using Component<scalar_type, index_type>::w_;
      using Component<scalar_type, index_type>::abs_tol_;
      using Device<scalar_type, index_type, Machine, MachineData>::bus_ports_;

      using ScalarT = scalar_type;
      using IdxT    = index_type;
      using RealT   = typename Component<ScalarT, IdxT>::RealT;

    public:
      using ModelDataT         = MachineData<RealT, IdxT>;
      using InternalVariablesT = MachineInternalVariables;
      using ExternalVariablesT = MachineExternalVariables;
      using CouplingTermsT     = MachineCouplingTerms;

      static constexpr const auto& MANIFEST = MACHINE_MANIFEST;

    private:
      using MonitorT = Model::VariableMonitor<Machine, MachineData>;

      static constexpr auto THETA = static_cast<size_t>(MachineInternalVariables::THETA);
      static constexpr auto OMEGA = static_cast<size_t>(MachineInternalVariables::OMEGA);
      static constexpr auto PSID  = static_cast<size_t>(MachineInternalVariables::PSID);
      static constexpr auto PSIQ  = static_cast<size_t>(MachineInternalVariables::PSIQ);
      static constexpr auto PSI0  = static_cast<size_t>(MachineInternalVariables::PSI0);
      static constexpr auto PSIFD = static_cast<size_t>(MachineInternalVariables::PSIFD);
      static constexpr auto PSI1D = static_cast<size_t>(MachineInternalVariables::PSI1D);
      static constexpr auto PSI1Q = static_cast<size_t>(MachineInternalVariables::PSI1Q);
      static constexpr auto PSI2Q = static_cast<size_t>(MachineInternalVariables::PSI2Q);
      static constexpr auto PSIAD = static_cast<size_t>(MachineInternalVariables::PSIAD);
      static constexpr auto PSIAQ = static_cast<size_t>(MachineInternalVariables::PSIAQ);
      static constexpr auto IFD   = static_cast<size_t>(MachineInternalVariables::IFD);
      static constexpr auto IA    = static_cast<size_t>(MachineInternalVariables::IA);
      static constexpr auto IB    = static_cast<size_t>(MachineInternalVariables::IB);
      static constexpr auto IC    = static_cast<size_t>(MachineInternalVariables::IC);

      static constexpr auto VA    = static_cast<size_t>(MachineExternalVariables::VA);
      static constexpr auto VB    = static_cast<size_t>(MachineExternalVariables::VB);
      static constexpr auto VC    = static_cast<size_t>(MachineExternalVariables::VC);
      static constexpr auto PMECH = static_cast<size_t>(MachineExternalVariables::PMECH);
      static constexpr auto EFD   = static_cast<size_t>(MachineExternalVariables::EFD);

      static constexpr auto H_IA = static_cast<size_t>(MachineCouplingTerms::IA);
      static constexpr auto H_IB = static_cast<size_t>(MachineCouplingTerms::IB);
      static constexpr auto H_IC = static_cast<size_t>(MachineCouplingTerms::IC);

    public:
      explicit Machine(const ModelDataT& data);
      ~Machine() override;

      Model::ConfigurationChecks verify() const override;

      int initialize() override;
      int setAbsoluteTolerance(RealT rel_tol) override;
      int evaluateJacobian() override;

      template <typename T>
      [[gnu::always_inline]] inline int evaluateInternalResidual(const T* y, const T* yp, const T* w, T* f) const;

      template <typename T>
      [[gnu::always_inline]] inline int evaluateCouplingResidual(const T* y, const T* yp, const T* w, T* h) const;

    private:
      void initializeParameters(const ModelDataT& data);
      void setDerivedParameters();
      void initializeMonitor();

      const Model::VariableMonitorBase* getMonitor() const override;

      RealT S_{0.0};    ///< Rated three-phase apparent power [VA]
      RealT V_{0.0};    ///< Rated line-to-line RMS voltage [V]
      RealT f_b_{0.0};  ///< Rated electrical frequency [Hz]
      RealT H_{0.0};    ///< Inertia constant [s]
      RealT F_{0.0};    ///< Friction torque factor [p.u.]
      RealT Rs_{0.0};   ///< Stator winding resistance [p.u.]
      RealT Ll_{0.0};   ///< Stator leakage inductance [p.u.]
      RealT Lmd_{0.0};  ///< Unsaturated d-axis magnetizing inductance [p.u.]
      RealT Lmq_{0.0};  ///< Unsaturated q-axis magnetizing inductance [p.u.]
      RealT L0_{0.0};   ///< Zero-sequence inductance [p.u.]
      RealT Rfd_{0.0};  ///< Field winding resistance [p.u.]
      RealT Llfd_{0.0}; ///< Field leakage inductance [p.u.]
      RealT R1d_{0.0};  ///< d-axis damper resistance [p.u.]
      RealT Ll1d_{0.0}; ///< d-axis damper leakage inductance [p.u.]
      RealT R1q_{0.0};  ///< q-axis damper 1 resistance [p.u.]
      RealT Ll1q_{0.0}; ///< q-axis damper 1 leakage inductance [p.u.]
      RealT R2q_{0.0};  ///< q-axis damper 2 resistance [p.u.]
      RealT Ll2q_{0.0}; ///< q-axis damper 2 leakage inductance [p.u.]
      RealT S10_{0.0};  ///< Saturation factor at 1.0 per-unit flux [p.u.]
      RealT S12_{0.0};  ///< Saturation factor at 1.2 per-unit flux [p.u.]
      RealT Rfe_{0.0};  ///< Iron-loss resistance [p.u.]

      RealT               pmech_{0.0};
      RealT               efd_{0.0};
      RealT               speed_{0.0};
      RealT               ifd_{0.0};
      InitialValue<RealT> i_;
      RealT               theta_{0.0};

      RealT omega_b_{0.0}; ///< Rated electrical angular frequency [rad/s]
      RealT Vpk_{0.0};     ///< Peak phase voltage base [V]
      RealT Ipk_{0.0};     ///< Peak phase current base [A]
      RealT SA_{0.0};      ///< Flux linkage from which the machine saturates [p.u.]
      RealT SB_{0.0};      ///< Quadratic saturation coefficient [p.u.]
      RealT Gfe_{0.0};     ///< Iron-loss conductance of a phase [S]

      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace EMT
} // namespace GridKit
