/**
 * @file MachineImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an EMT synchronous machine.
 *
 * The model equations are in the `README.md` of this directory, and the
 * kernel arguments are defined in `ComponentImpl.hpp`.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <complex>
#include <numbers>
#include <type_traits>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/EMT/Component/Source/Machine/Machine.hpp>
#include <GridKit/Model/EMT/ComponentImpl.hpp>
#include <GridKit/Model/EMT/Operators/Reference/ThreePhase.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Construct a machine and its per-unit bases.
     *
     * `verify` reports invalid data.
     *
     * @param[in] data Ratings and per-unit parameters.
     */
    template <typename scalar_type, typename index_type>
    Machine<scalar_type, index_type>::Machine(const ModelDataT& data)
      : ComponentT(std::type_identity<Machine>{}),
        S_(data.S),
        V_(data.V),
        f_b_(data.f),
        H_(data.H),
        F_(data.F),
        Rs_(data.Rs),
        Ll_(data.Ll),
        Lmd_(data.Lmd),
        Lmq_(data.Lmq),
        L0_(data.L0),
        Rfd_(data.Rfd),
        Llfd_(data.Llfd),
        R1d_(data.R1d),
        Ll1d_(data.Ll1d),
        R1q_(data.R1q),
        Ll1q_(data.Ll1q),
        R2q_(data.R2q),
        Ll2q_(data.Ll2q),
        S10_(data.S10),
        S12_(data.S12),
        Rfe_(data.Rfe)
    {
      const bool zero_sequence = L0_ < ZERO<RealT> || L0_ > ZERO<RealT>;
      if (!zero_sequence)
      {
        L0_ = Ll_;
      }

      const auto axis = [this](RealT lm, RealT l1, RealT l2) -> Axis
      {
        if (Ll_ <= ZERO<RealT> || lm <= ZERO<RealT> || l1 <= ZERO<RealT> || l2 <= ZERO<RealT>)
        {
          return {};
        }
        const RealT stator = ONE<RealT> / Ll_;
        const RealT rotor1 = ONE<RealT> / l1;
        const RealT rotor2 = ONE<RealT> / l2;
        return {ONE<RealT> / lm, stator, rotor1, rotor2, stator + rotor1 + rotor2};
      };
      d_ = axis(Lmd_, Llfd_, Ll1d_);
      q_ = axis(Lmq_, Ll1q_, Ll2q_);
      if (L0_ > ZERO<RealT>)
      {
        inv_L0_ = ONE<RealT> / L0_;
      }

      omega_b_ = TWO<RealT> * std::numbers::pi_v<RealT> * f_b_;
      if (S_ > ZERO<RealT> && V_ > ZERO<RealT> && Lmd_ > ZERO<RealT>)
      {
        Vpk_ = std::sqrt(TWO<RealT> / THREE<RealT>) * V_;
        Ipk_ = std::numbers::sqrt2_v<RealT> * S_ / (std::numbers::sqrt3_v<RealT> * V_);
        kfd_ = Rfd_ / Lmd_;
        if (Rfe_ > ZERO<RealT>)
        {
          Gfe_ = S_ / (Rfe_ * V_ * V_);
        }
      }

      if (S12_ > ZERO<RealT> && S10_ >= ZERO<RealT>)
      {
        // Per-unit flux of the saturation factor `S12`
        constexpr RealT FLUX = 1.2;

        const RealT s = std::sqrt(S10_ / S12_);
        SA_           = std::min((FLUX * s + ONE<RealT>) / (s + ONE<RealT>), (FLUX * s - ONE<RealT>) / (s - ONE<RealT>) );
        SB_           = S12_ / ((SA_ - FLUX) * (SA_ - FLUX));
      }
      initializeMonitor();

      if (!data.initial_values.empty())
      {
        setInitialValues(data);
      }
    }

    /// Bind each monitor to its value
    template <typename scalar_type, typename index_type>
    void Machine<scalar_type, index_type>::initializeMonitor()
    {
      this->setMonitor(MonitorableVariablesT::theta, InternalVariablesT::theta);
      this->setMonitor(MonitorableVariablesT::omega, InternalVariablesT::omega);
      this->setMonitor(MonitorableVariablesT::psid, InternalVariablesT::psid);
      this->setMonitor(MonitorableVariablesT::psiq, InternalVariablesT::psiq);
      this->setMonitor(MonitorableVariablesT::psi0, InternalVariablesT::psi0);
      this->setMonitor(MonitorableVariablesT::psifd, InternalVariablesT::psifd);
      this->setMonitor(MonitorableVariablesT::psi1d, InternalVariablesT::psi1d);
      this->setMonitor(MonitorableVariablesT::psi1q, InternalVariablesT::psi1q);
      this->setMonitor(MonitorableVariablesT::psi2q, InternalVariablesT::psi2q);
      this->setMonitor(MonitorableVariablesT::psiad, InternalVariablesT::psiad);
      this->setMonitor(MonitorableVariablesT::psiaq, InternalVariablesT::psiaq);
      this->setMonitor(MonitorableVariablesT::ifd, InternalVariablesT::ifd);
      this->setMonitor(MonitorableVariablesT::i, InternalVariablesT::i);

      // The stator and damper currents and the electrical torque, on the system base
      using ValuesT  = WindingValues<ScalarT>;
      const auto set = [this](MonitorableVariablesT monitor, ScalarT ValuesT::* value)
      {
        this->setMonitor(monitor, 1, [this, value](IdxT)
                         { return S_ / this->va_system_base_ * (windingValues(this->y_.getData()).*value); });
      };
      set(MonitorableVariablesT::id, &ValuesT::id);
      set(MonitorableVariablesT::iq, &ValuesT::iq);
      set(MonitorableVariablesT::i0, &ValuesT::i0);
      set(MonitorableVariablesT::i1d, &ValuesT::i1d);
      set(MonitorableVariablesT::i1q, &ValuesT::i1q);
      set(MonitorableVariablesT::i2q, &ValuesT::i2q);
      set(MonitorableVariablesT::te, &ValuesT::te);
    }

    template <typename scalar_type, typename index_type>
    void Machine<scalar_type, index_type>::setInitialValues(const ModelDataT& data)
    {
      using InitialValues = typename ModelDataT::InitialValues;
      theta_              = requireInitialScalar(data, InitialValues::theta);
      omega_              = requireInitialScalar(data, InitialValues::omega);
      ifd_                = requireInitialScalar(data, InitialValues::ifd);
      i_                  = requireInitialValue(data, InitialValues::i, PHASES);
    }

    /**
     * @brief Initialize the flux linkages from the bus voltage and the
     *        currents, which are stationary in the rotor frame.
     *
     * The bus voltage and the currents into the bus are balanced, and a
     * nonzero one is at the speed of the machine.
     *
     * @return 0 on success, 1 if one of them is not.
     */
    template <typename scalar_type, typename index_type>
    int Machine<scalar_type, index_type>::initialize()
    {
      const RealT speed    = omega_b_ * omega_;
      const auto  shift    = std::polar(ONE<RealT>, TWO<RealT> * std::numbers::pi_v<RealT> / THREE<RealT>);
      const auto  balanced = [&](const InitialValue<RealT>& x)
      {
        const auto xa = x.values[0];
        if (std::abs(xa) > ZERO<RealT> && std::abs(x.omega - speed) > INITIAL_STATE_TOLERANCE<RealT> * speed)
        {
          return false;
        }
        return x.matches({x.omega, {xa, xa * std::conj(shift), xa * shift}});
      };

      const auto& v = this->connectedBus(BusesT::bus).initialVoltage();
      if (omega_ <= ZERO<RealT> || !balanced(v) || !balanced(i_))
      {
        Log::error() << this->id() << ": bus voltage and currents must be balanced and at the positive speed of the machine\n";
        return 1;
      }

      // Stator current and voltage behind the stator resistance, in the rotor frame and in per unit of the machine
      const auto rotation = std::polar(ONE<RealT>, theta_);
      const auto dq       = (i_.values[0] + Gfe_ * v.values[0]) * std::conj(rotation) / Ipk_;
      const auto voltage  = v.values[0] * std::conj(rotation) / Vpk_ + Rs_ * dq;

      auto* y                    = this->y_.getData();
      y[THETA]                   = theta_;
      this->yp_.getData()[THETA] = speed;
      y[OMEGA]                   = omega_;
      y[PSID]                    = voltage.imag() / omega_;
      y[PSIQ]                    = -voltage.real() / omega_;
      y[PSI0]                    = ZERO<RealT>;
      y[PSIAD]                   = y[PSID] + Ll_ * dq.real();
      y[PSIAQ]                   = y[PSIQ] + Ll_ * dq.imag();
      y[PSIFD]                   = y[PSIAD] + Llfd_ / Lmd_ * ifd_;
      y[PSI1D]                   = y[PSIAD];
      y[PSI1Q]                   = y[PSIAQ];
      y[PSI2Q]                   = y[PSIAQ];
      y[IFD]                     = ifd_;
      return i_.initialize(this->y(InternalVariablesT::i), this->yp(InternalVariablesT::i));
    }

    template <typename scalar_type, typename index_type>
    int Machine<scalar_type, index_type>::checkInitialState(std::span<InitialState> state)
    {
      const auto& bus     = this->connectedBus(BusesT::bus);
      const auto& voltage = bus.initialVoltage();
      const IdxT  first   = this->residualIndex(InternalVariablesT::theta);
      for (IdxT k = 0; k < I; ++k)
      {
        state[first + k].scale = std::abs(this->y_.getData()[k]) + std::abs(this->yp_.getData()[k]);
      }
      for (IdxT phase = 0; phase < PHASES; ++phase)
      {
        state[first + I + phase].scale = std::abs(i_.values[phase]) + Gfe_ * std::abs(voltage.values[phase]);
        state[bus.balance() + phase].addCurrent(i_.values[phase], i_.omega);
      }
      return 0;
    }

    /**
     * @brief Check the ratings and the per-unit parameters.
     *
     * @return The failed checks.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Machine<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Machine");
      checks.check(S_ > ZERO<RealT> && V_ > ZERO<RealT> && f_b_ > ZERO<RealT>, "S, V and f must be positive");
      checks.check(H_ > ZERO<RealT>, "H must be positive");
      checks.check(F_ >= ZERO<RealT> && Rs_ >= ZERO<RealT>, "F and Rs must be nonnegative");
      checks.check(Ll_ > ZERO<RealT> && Lmd_ > ZERO<RealT> && Lmq_ > ZERO<RealT> && L0_ > ZERO<RealT>, "Ll, Lmd, Lmq and L0 must be positive");
      checks.check(Llfd_ > ZERO<RealT> && Ll1d_ > ZERO<RealT> && Ll1q_ > ZERO<RealT> && Ll2q_ > ZERO<RealT>,
                   "Llfd, Ll1d, Ll1q and Ll2q must be positive");
      checks.check(Rfd_ > ZERO<RealT> && R1d_ > ZERO<RealT> && R1q_ > ZERO<RealT> && R2q_ > ZERO<RealT>, "Rfd, R1d, R1q and R2q must be positive");
      checks.check(S10_ >= ZERO<RealT> && S12_ >= ZERO<RealT>, "S10 and S12 must be nonnegative");
      checks.check(Rfe_ >= ZERO<RealT>, "Rfe must be nonnegative");
      return checks;
    }

    /**
     * @brief Tag the angle, the speed and the winding flux linkages, which
     *        come before the algebraic variables, as differential.
     *
     * @return 0.
     */
    template <typename scalar_type, typename index_type>
    int Machine<scalar_type, index_type>::tagDifferentiable()
    {
      std::fill_n(this->tag_.begin(), this->offset(InternalVariablesT::psiad), true);
      return 0;
    }

    /**
     * @brief Set the tolerance of the angle to `rel_tol` radians, those of
     *        the per-unit variables to `rel_tol`, and those of the currents
     *        into the bus to `rel_tol` times the system power base over the
     *        base voltage of the bus.
     *
     * @param[in] rel_tol Relative tolerance of the integrator.
     * @return 0 on success, 1 if the tolerances cannot be set.
     *
     * @pre The system has bound this machine.
     */
    template <typename scalar_type, typename index_type>
    int Machine<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      const RealT v_base = this->connectedBus(BusesT::bus).baseVoltage();
      if (ComponentT::setAbsoluteTolerance(rel_tol) != 0)
      {
        return 1;
      }
      std::ranges::fill(this->absoluteTolerance(InternalVariablesT::i), rel_tol * this->va_system_base_ / v_base);
      return 0;
    }

    /**
     * @brief Phase currents a, b and c of the currents `id`, `iq` and `i0`
     *        at angle `theta`.
     *
     * @tparam T Scalar type of the kernel.
     */
    template <typename scalar_type, typename index_type>
    template <typename T>
    [[gnu::always_inline]] std::array<T, Machine<scalar_type, index_type>::PHASES>
    Machine<scalar_type, index_type>::phaseCurrents(T theta, T id, T iq, T i0)
    {
      const T c     = std::cos(theta);
      const T s     = std::sin(theta);
      const T alpha = id * c - iq * s;
      const T beta  = id * s + iq * c;
      return {i0 + alpha,
              i0 - (alpha - std::numbers::sqrt3_v<RealT> * beta) / TWO<RealT>,
              i0 - (alpha + std::numbers::sqrt3_v<RealT> * beta) / TWO<RealT>};
    }

    /**
     * @brief Reciprocal saturation factor of an axis, even in its air-gap
     *        flux linkage `psi`.
     *
     * @tparam T Scalar type of the kernel.
     */
    template <typename scalar_type, typename index_type>
    template <typename T>
    [[gnu::always_inline]] T Machine<scalar_type, index_type>::inverseSaturation(T psi) const
    {
      return ONE<RealT> + SB_ * (Math::qramp(psi - SA_) + Math::qramp(-psi - SA_));
    }

    /**
     * @brief Winding currents and electrical torque from the flux linkages.
     *
     * @tparam T Scalar type of the kernel.
     * @param[in] y Internal values of the machine.
     */
    template <typename scalar_type, typename index_type>
    template <typename T>
    [[gnu::always_inline]] auto Machine<scalar_type, index_type>::windingValues(const T* y) const -> WindingValues<T>
    {
      const T id = d_.inv_Ll * (y[PSIAD] - y[PSID]);
      const T iq = q_.inv_Ll * (y[PSIAQ] - y[PSIQ]);
      return {id,
              iq,
              -inv_L0_ * y[PSI0],
              Lmd_ * d_.inv_L1 * (y[PSIFD] - y[PSIAD]),
              d_.inv_L2 * (y[PSI1D] - y[PSIAD]),
              q_.inv_L1 * (y[PSI1Q] - y[PSIAQ]),
              q_.inv_L2 * (y[PSI2Q] - y[PSIAQ]),
              y[PSID] * iq - y[PSIQ] * id};
    }

    /**
     * @brief Write the rotor, the flux linkage, the air-gap flux and the
     *        current equations.
     *
     * The indices are constants, since Enzyme needs the layout at compile time.
     *
     * @tparam T Scalar type of the kernel.
     * @param[in] y,yp Internal values and derivatives, in MachineInternalVariables order.
     * @param[in] w Bus voltage, phases a, b and c, then `efd` and `pm`.
     * @param[in] wp Unused.
     * @param[out] f Internal residuals, at the indices of `y`.
     */
    template <typename scalar_type, typename index_type>
    template <typename T>
    [[gnu::always_inline]] void
    Machine<scalar_type, index_type>::internalResidual(const T* y, const T* yp, const T* w, const T*, T* f) const
    {
      const auto a        = windingValues(y);
      const auto is       = phaseCurrents(y[THETA], a.id, a.iq, a.i0);
      const auto [vd, vq] = park(w + BUS, y[THETA]);
      const T v0          = (w[BUS] + w[BUS + 1] + w[BUS + 2]) / (THREE<RealT> * Vpk_);

      // Mechanical power on the machine rating, from the system base
      const T pm = this->va_system_base_ / S_ * w[PM];

      f[THETA] = yp[THETA] - omega_b_ * y[OMEGA];
      f[OMEGA] = TWO<RealT> * H_ * yp[OMEGA] - pm / y[OMEGA] + a.te + F_ * y[OMEGA];
      f[PSID]  = yp[PSID] / omega_b_ - y[OMEGA] * y[PSIQ] - Rs_ * a.id - vd / Vpk_;
      f[PSIQ]  = yp[PSIQ] / omega_b_ + y[OMEGA] * y[PSID] - Rs_ * a.iq - vq / Vpk_;
      f[PSI0]  = yp[PSI0] / omega_b_ - Rs_ * a.i0 - v0;
      f[PSIFD] = yp[PSIFD] / omega_b_ + kfd_ * (a.ifd - w[EFD]);
      f[PSI1D] = yp[PSI1D] / omega_b_ + R1d_ * a.i1d;
      f[PSI1Q] = yp[PSI1Q] / omega_b_ + R1q_ * a.i1q;
      f[PSI2Q] = yp[PSI2Q] / omega_b_ + R2q_ * a.i2q;

      f[PSIAD] = y[PSIAD] - d_.airGapFlux(y[PSID], y[PSIFD], y[PSI1D], inverseSaturation(y[PSIAD]));
      f[PSIAQ] = y[PSIAQ] - q_.airGapFlux(y[PSIQ], y[PSI1Q], y[PSI2Q], inverseSaturation(y[PSIAQ]));

      f[IFD] = -y[IFD] + a.ifd;
#pragma clang loop unroll(full)
      for (size_t phase = 0; phase < PHASES; ++phase)
      {
        f[I + phase] = -y[I + phase] + Ipk_ * is[phase] - Gfe_ * w[BUS + phase];
      }
    }

    /**
     * @brief Write `i` to the residual of the bus voltage.
     *
     * @tparam T Scalar type of the kernel.
     * @param[in] y Internal values, in MachineInternalVariables order.
     * @param[in] yp,w,wp Unused.
     * @param[out] f External residuals, those of the bus from `BUS`.
     */
    template <typename scalar_type, typename index_type>
    template <typename T>
    [[gnu::always_inline]] void
    Machine<scalar_type, index_type>::externalResidual(const T* y, const T*, const T*, const T*, T* f) const
    {
#pragma clang loop unroll(full)
      for (size_t phase = 0; phase < PHASES; ++phase)
      {
        f[BUS + phase] = y[I + phase];
      }
    }
  } // namespace EMT
} // namespace GridKit
