/**
 * @file MachineImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an EMT synchronous machine.
 *
 * The model equations are in the `README.md` of this directory.
 */

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/EMT/Component/Source/Machine/Machine.hpp>
#include <GridKit/Model/EMT/Operators/Reference/ThreePhase.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Constructor for a three-phase round-rotor synchronous machine
     *
     * System sizes:
     * - Number of equations = 15
     * - Number of independent variables = 15
     */
    template <typename scalar_type, typename index_type>
    Machine<scalar_type, index_type>::Machine(const ModelDataT& data)
    {
      this->size_   = Utilities::enum_size<InternalVariablesT>();
      this->w_size_ = Utilities::enum_size<ExternalVariablesT>();
      this->h_size_ = Utilities::enum_size<CouplingTermsT>();

      this->buses_[MachineBuses::bus]             = {.voltage = VA, .current = H_IA};
      this->inputs_[MachineSignalInputs::pmech]   = {PMECH, 1};
      this->inputs_[MachineSignalInputs::efd]     = {EFD, 1};
      this->outputs_[MachineSignalOutputs::speed] = {OMEGA, 1};
      this->outputs_[MachineSignalOutputs::ifd]   = {IFD, 1};
      this->outputs_[MachineSignalOutputs::i]     = {IA, 3};

      initializeParameters(data);
      setDerivedParameters();
      if (!data.monitored_variables.empty())
      {
        monitor_ = std::make_unique<MonitorT>(data);
        initializeMonitor();
      }
    }

    template <typename scalar_type, typename index_type>
    Machine<scalar_type, index_type>::~Machine() = default;

    template <typename scalar_type, typename index_type>
    void Machine<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using ParameterT    = typename ModelDataT::Parameters;
      using InitialValueT = typename ModelDataT::InitialValues;

      const Model::ParameterReader reader(data, "Machine");

      S_    = reader.readReal(ParameterT::S).value_or(S_);
      V_    = reader.readReal(ParameterT::V).value_or(V_);
      f_b_  = reader.readReal(ParameterT::f).value_or(f_b_);
      H_    = reader.readReal(ParameterT::H).value_or(H_);
      F_    = reader.readReal(ParameterT::F).value_or(F_);
      Rs_   = reader.readReal(ParameterT::Rs).value_or(Rs_);
      Ll_   = reader.readReal(ParameterT::Ll).value_or(Ll_);
      Lmd_  = reader.readReal(ParameterT::Lmd).value_or(Lmd_);
      Lmq_  = reader.readReal(ParameterT::Lmq).value_or(Lmq_);
      L0_   = reader.readReal(ParameterT::L0).value_or(Ll_);
      Rfd_  = reader.readReal(ParameterT::Rfd).value_or(Rfd_);
      Llfd_ = reader.readReal(ParameterT::Llfd).value_or(Llfd_);
      R1d_  = reader.readReal(ParameterT::R1d).value_or(R1d_);
      Ll1d_ = reader.readReal(ParameterT::Ll1d).value_or(Ll1d_);
      R1q_  = reader.readReal(ParameterT::R1q).value_or(R1q_);
      Ll1q_ = reader.readReal(ParameterT::Ll1q).value_or(Ll1q_);
      R2q_  = reader.readReal(ParameterT::R2q).value_or(R2q_);
      Ll2q_ = reader.readReal(ParameterT::Ll2q).value_or(Ll2q_);
      S10_  = reader.readReal(ParameterT::S10).value_or(S10_);
      S12_  = reader.readReal(ParameterT::S12).value_or(S12_);
      Rfe_  = reader.readReal(ParameterT::Rfe).value_or(Rfe_);

      if (!data.initial_values.empty())
      {
        pmech_ = requireInitialReal(data, InitialValueT::pmech);
        efd_   = requireInitialReal(data, InitialValueT::efd);
        speed_ = requireInitialReal(data, InitialValueT::speed);
        ifd_   = requireInitialReal(data, InitialValueT::ifd);
        i_     = requireInitialValue(data, InitialValueT::i, 3);
        theta_ = requireInitialReal(data, InitialValueT::theta);
      }
    }

    template <typename scalar_type, typename index_type>
    void Machine<scalar_type, index_type>::setDerivedParameters()
    {
      omega_b_ = TWO<RealT> * std::numbers::pi_v<RealT> * f_b_;
      if (V_ <= ZERO<RealT>)
      {
        return;
      }
      Vpk_ = std::sqrt(TWO<RealT> / THREE<RealT>) * V_;
      Ipk_ = TWO<RealT> * S_ / (THREE<RealT> * Vpk_);

      if (S10_ >= ZERO<RealT> && S12_ > S10_)
      {
        // Flux linkage of the saturation factor `S12`
        constexpr RealT FLUX = 1.2;

        const RealT s = std::sqrt(S10_ / S12_);

        SA_ = std::min((FLUX * s + ONE<RealT>) / (s + ONE<RealT>), (FLUX * s - ONE<RealT>) / (s - ONE<RealT>) );
        SB_ = S12_ / ((SA_ - FLUX) * (SA_ - FLUX));
      }

      if (Rfe_ > ZERO<RealT>)
      {
        Gfe_ = S_ / (Rfe_ * V_ * V_);
      }
    }

    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Machine<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Machine");
      bus_ports_.verify(checks, {3});
      checks.check(S_ > ZERO<RealT>, "S must be positive");
      checks.check(V_ > ZERO<RealT>, "V must be positive");
      checks.check(f_b_ > ZERO<RealT>, "f must be positive");
      checks.check(H_ > ZERO<RealT>, "H must be positive");
      checks.check(F_ >= ZERO<RealT>, "F must be nonnegative");
      checks.check(Rs_ >= ZERO<RealT>, "Rs must be nonnegative");
      checks.check(Ll_ > ZERO<RealT>, "Ll must be positive");
      checks.check(Lmd_ > ZERO<RealT>, "Lmd must be positive");
      checks.check(Lmq_ > ZERO<RealT>, "Lmq must be positive");
      checks.check(L0_ > ZERO<RealT>, "L0 must be positive");
      checks.check(Rfd_ > ZERO<RealT>, "Rfd must be positive");
      checks.check(Llfd_ > ZERO<RealT>, "Llfd must be positive");
      checks.check(R1d_ > ZERO<RealT>, "R1d must be positive");
      checks.check(Ll1d_ > ZERO<RealT>, "Ll1d must be positive");
      checks.check(R1q_ > ZERO<RealT>, "R1q must be positive");
      checks.check(Ll1q_ > ZERO<RealT>, "Ll1q must be positive");
      checks.check(R2q_ > ZERO<RealT>, "R2q must be positive");
      checks.check(Ll2q_ > ZERO<RealT>, "Ll2q must be positive");
      checks.check(S10_ >= ZERO<RealT>, "S10 must be nonnegative");

      // Ratio of the saturation factors when the saturation starts at zero flux linkage
      constexpr RealT RATIO = 1.44;
      checks.check(S12_ >= RATIO * S10_, "S12 must be at least 1.44 times S10");

      checks.check(Rfe_ >= ZERO<RealT>, "Rfe must be nonnegative");
      return checks;
    }

    /**
     * @brief Initialize the flux linkages from the bus voltage and the phase
     *        and field currents.
     *
     * They are at rest in the rotor frame, where the damper windings have no
     * current.
     */
    template <typename scalar_type, typename index_type>
    int Machine<scalar_type, index_type>::initialize()
    {
      yp_.setToZero();
      if (this->initializeVariables(IA, 3, i_) != 0)
      {
        return -1;
      }

      const auto v = bus_ports_[MachineBuses::bus].initialVoltage();

      const RealT omega    = ONE<RealT> + speed_;
      const auto  at_speed = [&](const auto& wave)
      {
        return std::abs(wave.omega - omega_b_ * omega) <= INITIAL_STATE_TOLERANCE<RealT> * omega_b_ * omega
               || std::ranges::all_of(wave.values, [](const auto& phase)
                                      { return magnitude(phase) == ZERO<RealT>; });
      };
      if (omega <= ZERO<RealT> || v.values.size() != 3 || !at_speed(v) || !at_speed(i_))
      {
        return -1;
      }
      auto* y  = y_.getData();
      auto* yp = yp_.getData();
      auto* w  = w_.getData();
      w[PMECH] = pmech_;
      w[EFD]   = efd_;

      // Integrate each stator voltage phasor before projecting onto the rotor.
      // Negative sequence contributes to instantaneous flux and twice-frequency torque.
      std::array<RealT, 3> voltage, current, quadrature, flux, flux_quadrature;
      for (size_t phase = 0; phase < 3; ++phase)
      {
        const auto [re, im]    = v.values[phase];
        w[VA + phase]          = re;
        voltage[phase]         = re / Vpk_;
        current[phase]         = (i_.values[phase][0] + Gfe_ * re) / Ipk_;
        quadrature[phase]      = (i_.values[phase][1] + Gfe_ * im) / Ipk_;
        flux[phase]            = (im / Vpk_ + Rs_ * quadrature[phase]) / omega;
        flux_quadrature[phase] = -(re / Vpk_ + Rs_ * current[phase]) / omega;
      }
      const auto [id, iq] = park(current.data(), theta_);
      const auto [jd, jq] = park(quadrature.data(), theta_);
      const auto [pd, pq] = park(flux.data(), theta_);
      const auto [qd, qq] = park(flux_quadrature.data(), theta_);
      const auto damping  = [&](RealT psi, RealT i, RealT Lm, RealT field)
      {
        const RealT saturation = SB_ * (Math::qramp(psi - SA_) + Math::qramp(-psi - SA_));
        return (ONE<RealT> + saturation) * psi + Lm * i - field;
      };
      // Check the steady component separately from the instantaneous DAE.
      const RealT mean_d = HALF<RealT> * (id - jq);
      const RealT mean_q = HALF<RealT> * (iq + jd);
      const RealT torque = HALF<RealT> * (pd * iq - pq * id + qd * jq - qq * jd);
      const auto  zero   = [](const auto& x)
      { return (x[0] + x[1] + x[2]) / THREE<RealT>; };
      // In a balanced system the rotor fluxes are constant. Keep the exact
      // zero slopes and let the system check the steady equations directly.
      const auto ripple   = std::max({std::abs(id + jq), std::abs(iq - jd), std::abs(pd + qq), std::abs(pq - qd), std::abs(zero(flux)), std::abs(zero(flux_quadrature)), std::abs(zero(current)), std::abs(zero(quadrature))});
      const bool balanced = ripple <= 16 * std::numeric_limits<RealT>::epsilon();
      const auto [vd, vq] = park(voltage.data(), theta_);
      y[THETA]            = theta_;
      y[OMEGA]            = speed_;
      y[PSID]             = balanced ? (vq + Rs_ * iq) / omega : pd;
      y[PSIQ]             = balanced ? -(vd + Rs_ * id) / omega : pq;
      y[PSI0]             = balanced ? ZERO<RealT> : zero(flux);
      y[PSIAD]            = y[PSID] + Ll_ * id;
      y[PSIAQ]            = y[PSIQ] + Ll_ * iq;
      y[PSIFD]            = y[PSIAD] + Llfd_ / Lmd_ * ifd_;
      y[IFD]              = ifd_;
      w_.setDataUpdated();
      y_.setDataUpdated();
      yp_.setDataUpdated();
      if (balanced)
      {
        y[PSI1D] = y[PSIAD];
        y[PSI1Q] = y[PSI2Q] = y[PSIAQ];
        yp[THETA]           = omega_b_ * omega;
        return 0;
      }
      const RealT imbalance[] = {ifd_ - efd_,
                                 damping(HALF<RealT> * (pd - qq) + Ll_ * mean_d, mean_d, Lmd_, ifd_),
                                 damping(HALF<RealT> * (pq + qd) + Ll_ * mean_q, mean_q, Lmq_, ZERO<RealT>),
                                 this->va_system_base_ / S_ * pmech_ / omega - torque - F_ * omega,
                                 std::hypot(zero(flux) + L0_ * zero(current), zero(flux_quadrature) + L0_ * zero(quadrature))};
      for (RealT value : imbalance)
      {
        if (!(std::abs(value) <= INITIAL_STATE_TOLERANCE<RealT> * std::max(ONE<RealT>, std::abs(ifd_))))
        {
          return -1;
        }
      }

      y[PSI1D] = y[PSIAD] + Ll1d_ / Lmd_ * damping(y[PSIAD], id, Lmd_, ifd_);
      // Both q-axis dampers have the same flux linkage.
      y[PSI1Q] = y[PSIAQ] + damping(y[PSIAQ], iq, Lmq_, ZERO<RealT>) / (Lmq_ * (ONE<RealT> / Ll1q_ + ONE<RealT> / Ll2q_));
      y[PSI2Q] = y[PSI1Q];

      std::array<RealT, Utilities::enum_size<MachineInternalVariables>()> residual{};
      if (const int status = evaluateInternalResidual(y, yp, w, residual.data()))
      {
        return status;
      }
      yp[THETA] = residual[THETA];
      yp[OMEGA] = residual[OMEGA] / (TWO<RealT> * H_);
      for (size_t k = PSID; k < PSIAD; ++k)
      {
        yp[k] = omega_b_ * residual[k];
      }
      return 0;
    }

    /// Set the per unit tolerances, those of the phase currents from the system power base and the bus base voltage.
    template <typename scalar_type, typename index_type>
    int Machine<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      const auto& bus = bus_ports_[MachineBuses::bus];
      if (const int status = abs_tol_.setToConst(rel_tol))
      {
        return status;
      }
      std::fill_n(abs_tol_.getData() + IA, 3, rel_tol * this->va_system_base_ / bus.baseVoltage());
      abs_tol_.setDataUpdated();
      return 0;
    }

    /// Internal residual, with the stator currents out of the machine
    template <typename scalar_type, typename index_type>
    template <typename T>
    [[gnu::always_inline]] inline int Machine<scalar_type, index_type>::evaluateInternalResidual(
        const T* y, const T* yp, const T* w, T* f) const
    {
      const T omega = ONE<RealT> + y[OMEGA];
      if (omega == ZERO<RealT>)
      {
        return 1;
      }
      const T pmech = this->va_system_base_ / S_ * w[PMECH];

      const T v0          = (w[VA] + w[VB] + w[VC]) / THREE<RealT>;
      const auto [vd, vq] = park(w + VA, y[THETA]);

      const T id  = (y[PSIAD] - y[PSID]) / Ll_;
      const T iq  = (y[PSIAQ] - y[PSIQ]) / Ll_;
      const T i0  = -y[PSI0] / L0_;
      const T ifd = (y[PSIFD] - y[PSIAD]) / Llfd_;
      const T i1d = (y[PSI1D] - y[PSIAD]) / Ll1d_;
      const T i1q = (y[PSI1Q] - y[PSIAQ]) / Ll1q_;
      const T i2q = (y[PSI2Q] - y[PSIAQ]) / Ll2q_;
      const T te  = y[PSID] * iq - y[PSIQ] * id;

      // Magnetizing inductances, which saturate with the magnitude of their flux linkage
      const T Lad = Lmd_ / (ONE<RealT> + SB_ * (Math::qramp(y[PSIAD] - SA_) + Math::qramp(-y[PSIAD] - SA_)));
      const T Laq = Lmq_ / (ONE<RealT> + SB_ * (Math::qramp(y[PSIAQ] - SA_) + Math::qramp(-y[PSIAQ] - SA_)));

      // Stator currents in stationary coordinates
      const T c     = std::cos(y[THETA]);
      const T s     = std::sin(y[THETA]);
      const T alpha = id * c - iq * s;
      const T beta  = id * s + iq * c;

      f[THETA] = -yp[THETA] + omega_b_ * omega;
      f[OMEGA] = -TWO<RealT> * H_ * yp[OMEGA] + pmech / omega - te - F_ * omega;
      f[PSID]  = -yp[PSID] / omega_b_ + omega * y[PSIQ] + Rs_ * id + vd / Vpk_;
      f[PSIQ]  = -yp[PSIQ] / omega_b_ - omega * y[PSID] + Rs_ * iq + vq / Vpk_;
      f[PSI0]  = -yp[PSI0] / omega_b_ + Rs_ * i0 + v0 / Vpk_;
      f[PSIFD] = -yp[PSIFD] / omega_b_ + Rfd_ * (w[EFD] / Lmd_ - ifd);
      f[PSI1D] = -yp[PSI1D] / omega_b_ - R1d_ * i1d;
      f[PSI1Q] = -yp[PSI1Q] / omega_b_ - R1q_ * i1q;
      f[PSI2Q] = -yp[PSI2Q] / omega_b_ - R2q_ * i2q;
      f[PSIAD] = -y[PSIAD] + Lad * (ifd + i1d - id);
      f[PSIAQ] = -y[PSIAQ] + Laq * (i1q + i2q - iq);
      f[IFD]   = -y[IFD] + Lmd_ * ifd;
      f[IA]    = -y[IA] + Ipk_ * (i0 + alpha) - Gfe_ * w[VA];
      f[IB]    = -y[IB] + Ipk_ * (i0 - (alpha - std::numbers::sqrt3_v<RealT> * beta) / TWO<RealT>) -Gfe_ * w[VB];
      f[IC]    = -y[IC] + Ipk_ * (i0 - (alpha + std::numbers::sqrt3_v<RealT> * beta) / TWO<RealT>) -Gfe_ * w[VC];

      return 0;
    }

    /// Coupling residual, the phase currents
    template <typename scalar_type, typename index_type>
    template <typename T>
    [[gnu::always_inline]] inline int Machine<scalar_type, index_type>::evaluateCouplingResidual(
        const T* y, [[maybe_unused]] const T* yp, [[maybe_unused]] const T* w, T* h) const
    {
      h[H_IA] = y[IA];
      h[H_IB] = y[IB];
      h[H_IC] = y[IC];
      return 0;
    }

    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* Machine<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    template <typename scalar_type, typename index_type>
    void Machine<scalar_type, index_type>::initializeMonitor()
    {
      using Variable = typename ModelDataT::MonitorableVariables;

      monitor_->set(Variable::theta, [this]
                    { return y_.getData()[THETA]; });
      monitor_->set(Variable::omega, [this]
                    { return y_.getData()[OMEGA]; });
      monitor_->set(Variable::speed, [this]
                    { return ONE<RealT> + y_.getData()[OMEGA]; });
      monitor_->set(Variable::psid, [this]
                    { return y_.getData()[PSID]; });
      monitor_->set(Variable::psiq, [this]
                    { return y_.getData()[PSIQ]; });
      monitor_->set(Variable::psi0, [this]
                    { return y_.getData()[PSI0]; });
      monitor_->set(Variable::psifd, [this]
                    { return y_.getData()[PSIFD]; });
      monitor_->set(Variable::psi1d, [this]
                    { return y_.getData()[PSI1D]; });
      monitor_->set(Variable::psi1q, [this]
                    { return y_.getData()[PSI1Q]; });
      monitor_->set(Variable::psi2q, [this]
                    { return y_.getData()[PSI2Q]; });
      monitor_->set(Variable::psiad, [this]
                    { return y_.getData()[PSIAD]; });
      monitor_->set(Variable::psiaq, [this]
                    { return y_.getData()[PSIAQ]; });
      monitor_->set(Variable::id, [this]
                    { return S_ / this->va_system_base_ * (y_.getData()[PSIAD] - y_.getData()[PSID]) / Ll_; });
      monitor_->set(Variable::iq, [this]
                    { return S_ / this->va_system_base_ * (y_.getData()[PSIAQ] - y_.getData()[PSIQ]) / Ll_; });
      monitor_->set(Variable::i0, [this]
                    { return -S_ / this->va_system_base_ * y_.getData()[PSI0] / L0_; });
      monitor_->set(Variable::ifd, [this]
                    { return y_.getData()[IFD]; });
      monitor_->set(Variable::i1d, [this]
                    { return S_ / this->va_system_base_ * (y_.getData()[PSI1D] - y_.getData()[PSIAD]) / Ll1d_; });
      monitor_->set(Variable::i1q, [this]
                    { return S_ / this->va_system_base_ * (y_.getData()[PSI1Q] - y_.getData()[PSIAQ]) / Ll1q_; });
      monitor_->set(Variable::i2q, [this]
                    { return S_ / this->va_system_base_ * (y_.getData()[PSI2Q] - y_.getData()[PSIAQ]) / Ll2q_; });
      monitor_->set(Variable::te, [this]
                    { return S_ / this->va_system_base_ * (y_.getData()[PSID] * y_.getData()[PSIAQ] - y_.getData()[PSIQ] * y_.getData()[PSIAD]) / Ll_; });
      monitor_->set(Variable::i, 3, [this](IdxT phase)
                    { return y_.getData()[IA + phase]; });
    }
  } // namespace EMT
} // namespace GridKit
