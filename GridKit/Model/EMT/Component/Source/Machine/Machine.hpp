/**
 * @file Machine.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT synchronous machine.
 */

#pragma once

#include <array>
#include <cstddef>
#include <string_view>

#include <GridKit/Model/EMT/Bus/Bus.hpp>
#include <GridKit/Model/EMT/Component.hpp>
#include <GridKit/Model/EMT/Component/Source/Machine/MachineData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Internal variables of a `Machine`, in per unit and of size 1 unless noted
    enum class MachineInternalVariables : size_t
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
      ifd,   ///< Field current on the exciter base
      i,     ///< Currents into the bus, size 3 [A]
    };

    /// Three-phase round-rotor synchronous machine in phase coordinates
    template <typename scalar_type, typename index_type>
    class Machine final : public Component<scalar_type, index_type>
    {
      using ComponentT = Component<scalar_type, index_type>;
      using ScalarT    = scalar_type;
      using IdxT       = index_type;
      using RealT      = typename ComponentT::RealT;

    public:
      using ModelDataT            = MachineData<RealT, IdxT>;
      using InternalVariablesT    = MachineInternalVariables;
      using BusesT                = MachineBuses;
      using SignalInputsT         = MachineSignalInputs;
      using SignalOutputsT        = MachineSignalOutputs;
      using MonitorableVariablesT = MachineMonitorableVariables;

      static constexpr const auto&      MANIFEST   = MACHINE_MANIFEST;
      static constexpr std::string_view CLASS_NAME = MANIFEST.class_name;
      static constexpr std::array       SIGNAL_OUTPUTS{InternalVariablesT::omega, InternalVariablesT::ifd, InternalVariablesT::i};

      static constexpr size_t PHASES{ModelDataT::PHASES};

      static constexpr std::array<IdxT, Utilities::enum_size<InternalVariablesT>()> NUM_INTERNAL_VARIABLES{1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, PHASES};
      static constexpr std::array<IdxT, Utilities::enum_size<BusesT>()>             NUM_BUS_VARIABLES{PHASES};
      static constexpr std::array<IdxT, Utilities::enum_size<SignalInputsT>()>      NUM_INPUT_VARIABLES{1, 1};

      explicit Machine(const ModelDataT& data);

      Model::ConfigurationChecks verify() const override;
      int                        initialize() override;
      int                        tagDifferentiable() override;
      int                        setAbsoluteTolerance(RealT rel_tol) override;

      int evaluateResidual() override;
      int evaluateJacobian() override;

      template <typename T>
      [[gnu::always_inline]] void internalResidual(const T* y, const T* yp, const T* w, const T* wp, T* f) const;

      template <typename T>
      [[gnu::always_inline]] void externalResidual(const T* y, const T* yp, const T* w, const T* wp, T* f) const;

    private:
      using InitialState = typename ComponentT::InitialState;
      int checkInitialState(std::span<InitialState> state) override;

      void initializeMonitor();
      void setInitialValues(const ModelDataT& data);

      RealT               theta_{ZERO<RealT>};
      RealT               omega_{ZERO<RealT>};
      RealT               ifd_{ZERO<RealT>};
      InitialValue<RealT> i_;

      // First local index of each internal variable, in MachineInternalVariables order
      enum : size_t
      {
        THETA = static_cast<IdxT>(InternalVariablesT::theta),
        OMEGA = static_cast<IdxT>(InternalVariablesT::omega),
        PSID  = static_cast<IdxT>(InternalVariablesT::psid),
        PSIQ  = static_cast<IdxT>(InternalVariablesT::psiq),
        PSI0  = static_cast<IdxT>(InternalVariablesT::psi0),
        PSIFD = static_cast<IdxT>(InternalVariablesT::psifd),
        PSI1D = static_cast<IdxT>(InternalVariablesT::psi1d),
        PSI1Q = static_cast<IdxT>(InternalVariablesT::psi1q),
        PSI2Q = static_cast<IdxT>(InternalVariablesT::psi2q),
        PSIAD = static_cast<IdxT>(InternalVariablesT::psiad),
        PSIAQ = static_cast<IdxT>(InternalVariablesT::psiaq),
        IFD   = static_cast<IdxT>(InternalVariablesT::ifd),
        I     = static_cast<IdxT>(InternalVariablesT::i),
      };

      // Offsets of the external values: bus `bus`, then signal inputs `efd` and `pm`
      enum : size_t
      {
        BUS = 0,
        EFD = BUS + NUM_BUS_VARIABLES[static_cast<IdxT>(BusesT::bus)],
        PM  = EFD + NUM_INPUT_VARIABLES[static_cast<IdxT>(SignalInputsT::efd)],
      };

      /// Winding currents and electrical torque, in per unit of the machine unless noted
      template <typename T>
      struct WindingValues
      {
        T id;  ///< d-axis stator current
        T iq;  ///< q-axis stator current
        T i0;  ///< Zero-sequence stator current
        T ifd; ///< Field current on the exciter base
        T i1d; ///< d-axis damper current
        T i1q; ///< q-axis damper 1 current
        T i2q; ///< q-axis damper 2 current
        T te;  ///< Electrical torque
      };

      /// Reciprocal inductances of one rotor axis, zero for invalid data
      struct Axis
      {
        RealT inv_Lm{ZERO<RealT>};          ///< 1 / magnetizing inductance
        RealT inv_Ll{ZERO<RealT>};          ///< 1 / stator leakage inductance
        RealT inv_L1{ZERO<RealT>};          ///< 1 / leakage inductance of the first rotor winding
        RealT inv_L2{ZERO<RealT>};          ///< 1 / leakage inductance of the second rotor winding
        RealT inv_leakage_sum{ZERO<RealT>}; ///< inv_Ll + inv_L1 + inv_L2

        /// Air-gap flux linkage of the axis from its stator and rotor flux linkages
        template <typename T>
        [[gnu::always_inline]] T airGapFlux(T psi, T psi1, T psi2, T inv_ks) const
        {
          return (inv_Ll * psi + inv_L1 * psi1 + inv_L2 * psi2) / (inv_Lm * inv_ks + inv_leakage_sum);
        }
      };

      template <typename T>
      [[gnu::always_inline]] T inverseSaturation(T psi) const;

      template <typename T>
      [[gnu::always_inline]] static std::array<T, PHASES> phaseCurrents(T theta, T id, T iq, T i0);

      template <typename T>
      [[gnu::always_inline]] WindingValues<T> windingValues(const T* y) const;

      RealT S_{ZERO<RealT>};    ///< Rated three-phase apparent power [VA]
      RealT V_{ZERO<RealT>};    ///< Rated line-to-line RMS voltage [V]
      RealT f_b_{ZERO<RealT>};  ///< Rated electrical frequency [Hz]
      RealT H_{ZERO<RealT>};    ///< Inertia constant [s]
      RealT F_{ZERO<RealT>};    ///< Friction torque factor [p.u.]
      RealT Rs_{ZERO<RealT>};   ///< Stator winding resistance [p.u.]
      RealT Ll_{ZERO<RealT>};   ///< Stator leakage inductance [p.u.]
      RealT Lmd_{ZERO<RealT>};  ///< Unsaturated d-axis magnetizing inductance [p.u.]
      RealT Lmq_{ZERO<RealT>};  ///< Unsaturated q-axis magnetizing inductance [p.u.]
      RealT L0_{ZERO<RealT>};   ///< Zero-sequence inductance [p.u.]
      RealT Rfd_{ZERO<RealT>};  ///< Field winding resistance [p.u.]
      RealT Llfd_{ZERO<RealT>}; ///< Field leakage inductance [p.u.]
      RealT R1d_{ZERO<RealT>};  ///< d-axis damper resistance [p.u.]
      RealT Ll1d_{ZERO<RealT>}; ///< d-axis damper leakage inductance [p.u.]
      RealT R1q_{ZERO<RealT>};  ///< q-axis damper 1 resistance [p.u.]
      RealT Ll1q_{ZERO<RealT>}; ///< q-axis damper 1 leakage inductance [p.u.]
      RealT R2q_{ZERO<RealT>};  ///< q-axis damper 2 resistance [p.u.]
      RealT Ll2q_{ZERO<RealT>}; ///< q-axis damper 2 leakage inductance [p.u.]
      RealT S10_{ZERO<RealT>};  ///< Saturation factor at 1.0 per-unit flux
      RealT S12_{ZERO<RealT>};  ///< Saturation factor at 1.2 per-unit flux
      RealT Rfe_{ZERO<RealT>};  ///< Iron-loss resistance [p.u.]

      RealT omega_b_{ZERO<RealT>}; ///< Rated electrical angular frequency [rad/s]
      RealT Vpk_{ONE<RealT>};      ///< Peak phase voltage base [V]
      RealT Ipk_{ZERO<RealT>};     ///< Peak phase current base [A]
      RealT kfd_{ZERO<RealT>};     ///< Rfd / Lmd, from the exciter base to the field winding
      RealT SA_{ZERO<RealT>};      ///< Air-gap flux linkage where saturation starts [p.u.]
      RealT SB_{ZERO<RealT>};      ///< Coefficient of the saturation function
      RealT Gfe_{ZERO<RealT>};     ///< Iron-loss conductance of a phase [S]

      Axis  d_;                   ///< Reciprocal inductances of the d axis
      Axis  q_;                   ///< Reciprocal inductances of the q axis
      RealT inv_L0_{ZERO<RealT>}; ///< 1 / L0
    };
  } // namespace EMT
} // namespace GridKit
