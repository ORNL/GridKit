/**
 * @file BridgeImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an EMT two-level converter.
 *
 * The model equations are in the `README.md` of this directory, and the
 * kernel arguments are defined in `ComponentImpl.hpp`.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <type_traits>

#include <GridKit/Model/EMT/Component/Converter/Bridge/Bridge.hpp>
#include <GridKit/Model/EMT/ComponentImpl.hpp>
#include <GridKit/Model/EMT/Operators/Modulation/PWM/PwmImpl.hpp>
#include <GridKit/Model/EMT/Operators/Reference/ThreePhase.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Construct a converter, its filter and its modulation.
     *
     * @param[in] data Filter and modulation parameters.
     */
    template <typename scalar_type, typename index_type>
    Bridge<scalar_type, index_type>::Bridge(const ModelDataT& data)
      : ComponentT(std::type_identity<Bridge>{}),
        Np_(static_cast<RealT>(data.Np)),
        Rs_(data.Rs),
        Ls_(data.Ls),
        C_(data.C),
        G_(data.G),
        Rd_(data.Rd),
        Rg_(data.Rg),
        Lg_(data.Lg),
        pwm_(data.pwm)
    {
      initializeMonitor();

      if (!data.initial_values.empty())
      {
        setInitialValues(data);
      }
    }

    /// Bind each monitor to its value
    template <typename scalar_type, typename index_type>
    void Bridge<scalar_type, index_type>::initializeMonitor()
    {
      this->setMonitor(MonitorableVariablesT::i, InternalVariablesT::i);
      this->setMonitor(MonitorableVariablesT::vo, InternalVariablesT::vo);
      this->setMonitor(MonitorableVariablesT::ig, InternalVariablesT::ig);
      this->setMonitor(MonitorableVariablesT::s, InternalVariablesT::s);
      this->setMonitor(MonitorableVariablesT::idq, InternalVariablesT::idq);
      this->setMonitor(MonitorableVariablesT::vodq, InternalVariablesT::vodq);
    }

    template <typename scalar_type, typename index_type>
    void Bridge<scalar_type, index_type>::setInitialValues(const ModelDataT& data)
    {
      using InitialValues = typename ModelDataT::InitialValues;
      const auto& mdq     = requireInitialValue(data, InitialValues::mdq, mdq_.size()).values;
      theta_              = requireInitialScalar(data, InitialValues::theta);
      mdq_                = {mdq[0].real(), mdq[1].real()};
      i_                  = requireInitialValue(data, InitialValues::i, LEGS);
      vo_                 = requireInitialValue(data, InitialValues::vo, LEGS);
      ig_                 = requireInitialValue(data, InitialValues::ig, LEGS);
    }

    /**
     * @brief Check the converter count, the filter and the modulation.
     *
     * @return The failed checks.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Bridge<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Bridge");
      checks.check(Np_ > ZERO<RealT>, "Np must be positive");
      checks.check(Ls_ > ZERO<RealT> && Lg_ > ZERO<RealT> && C_ > ZERO<RealT>, "Ls, Lg and C must be positive");
      checks.check(Rs_ >= ZERO<RealT> && Rg_ >= ZERO<RealT> && Rd_ >= ZERO<RealT> && G_ >= ZERO<RealT>, "Rs, Rg, Rd and G must be nonnegative");
      const auto pwm_checks = pwm_.verify();
      for (const auto& error : pwm_checks.errors())
      {
        checks.fail(error);
      }
      return checks;
    }

    /**
     * @brief Set the filter from its phasors, and the slope of the
     *        converter-side currents from the poles, which switch.
     */
    template <typename scalar_type, typename index_type>
    int Bridge<scalar_type, index_type>::initialize()
    {
      if (i_.initialize(this->y(InternalVariablesT::i), this->yp(InternalVariablesT::i)) != 0
          || vo_.initialize(this->y(InternalVariablesT::vo), this->yp(InternalVariablesT::vo)) != 0
          || ig_.initialize(this->y(InternalVariablesT::ig), this->yp(InternalVariablesT::ig)) != 0)
      {
        return 1;
      }

      auto*                   y  = this->y_.getData();
      auto*                   yp = this->yp_.getData();
      std::array<RealT, LEGS> m;
      modulation(theta_, mdq_.data(), m.data());
      pwm_.switching(m.data(), this->time(), y + S);

      const auto idq  = park(y + I, theta_);
      const auto vodq = park(y + VO, theta_);
      y[ID]           = idq.d;
      y[IQ]           = idq.q;
      y[VOD]          = vodq.d;
      y[VOQ]          = vodq.q;

      const RealT vpos = this->connectedBus(BusesT::vpos).initialVoltage().values[0].real();
      const RealT vneg = this->connectedBus(BusesT::vneg).initialVoltage().values[0].real();
      for (IdxT n = 0; n < LEGS; ++n)
      {
        const RealT vf = y[VO + n] + Rd_ * (y[I + n] - y[IG + n]);
        yp[I + n]      = (vneg + y[S + n] * (vpos - vneg) - vf - Rs_ * y[I + n]) / Ls_;
      }
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int Bridge<scalar_type, index_type>::checkInitialState(std::span<InitialState> state)
    {
      const auto* y       = this->y_.getData();
      const IdxT  first   = this->residualIndex(InternalVariablesT::i);
      const IdxT  balance = this->connectedBus(BusesT::bus).balance();
      const IdxT  vpos    = this->connectedBus(BusesT::vpos).balance();
      const IdxT  vneg    = this->connectedBus(BusesT::vneg).balance();
      for (IdxT n = 0; n < LEGS; ++n)
      {
        state[first + I + n].scale  = std::abs(vo_.values[n]);
        state[first + VO + n].scale = std::abs(i_.values[n]) + std::abs(ig_.values[n]);
        state[first + IG + n].scale = std::abs(vo_.values[n]);
        state[balance + n].addCurrent(Np_ * ig_.values[n], ig_.omega);
        state[vpos].addCurrent(-y[S + n] * y[I + n], ZERO<RealT>);
        state[vneg].addCurrent(-(ONE<RealT> - y[S + n]) * y[I + n], ZERO<RealT>);
      }
      state[first + ID].scale  = std::abs(i_.values[0]);
      state[first + IQ].scale  = std::abs(i_.values[0]);
      state[first + VOD].scale = std::abs(vo_.values[0]);
      state[first + VOQ].scale = std::abs(vo_.values[0]);
      return 0;
    }

    /**
     * @brief Tag `i`, `vo` and `ig` as differential.
     *
     * @return 0.
     */
    template <typename scalar_type, typename index_type>
    int Bridge<scalar_type, index_type>::tagDifferentiable()
    {
      std::fill_n(this->tag_.begin() + I, S - I, true);
      return 0;
    }

    /**
     * @brief Set the voltage tolerances to `rel_tol` times the base voltage of
     *        the bus, the current tolerances to `rel_tol` times the system
     *        power base over it, and those of the switching functions to
     *        `rel_tol`.
     *
     * @param[in] rel_tol Relative tolerance of the integrator.
     * @return 0.
     *
     * @pre The system has bound this converter.
     */
    template <typename scalar_type, typename index_type>
    int Bridge<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      const RealT v_base = this->connectedBus(BusesT::bus).baseVoltage();
      const RealT i_base = this->va_system_base_ / v_base;

      std::ranges::fill(this->absoluteTolerance(InternalVariablesT::i), rel_tol * i_base);
      std::ranges::fill(this->absoluteTolerance(InternalVariablesT::vo), rel_tol * v_base);
      std::ranges::fill(this->absoluteTolerance(InternalVariablesT::ig), rel_tol * i_base);
      std::ranges::fill(this->absoluteTolerance(InternalVariablesT::s), rel_tol);
      std::ranges::fill(this->absoluteTolerance(InternalVariablesT::idq), rel_tol * i_base);
      std::ranges::fill(this->absoluteTolerance(InternalVariablesT::vodq), rel_tol * v_base);
      return 0;
    }

    /**
     * @brief Modulation signal of each leg from those on the d and q axes.
     *
     * @tparam T Scalar type of the kernel.
     * @param[in] theta Angle of the d axis [rad].
     * @param[in] mdq Modulation signals, d then q.
     * @param[out] m Modulation signal of each leg.
     */
    template <typename scalar_type, typename index_type>
    template <typename T>
    [[gnu::always_inline]] void Bridge<scalar_type, index_type>::modulation(T theta, const T* mdq, T* m) const
    {
#pragma clang loop unroll(full)
      for (size_t n = 0; n < LEGS; ++n)
      {
        const T angle = theta + GAMMA[n];
        m[n]          = mdq[0] * std::cos(angle) - mdq[1] * std::sin(angle);
      }
    }

    /**
     * @brief Write the residuals of the filter, of the switching functions and
     *        of the currents and voltages on the d and q axes.
     *
     * The indices are constants, since Enzyme needs the layout at compile time.
     *
     * @tparam series Series that evaluates the switching functions.
     * @tparam T Scalar type of the kernel.
     * @param[in] y,yp Internal values and derivatives, in BridgeInternalVariables order.
     * @param[in] w Bus voltages, phases a, b and c, the positive and the
     *              negative rail, then `theta` and `mdq`.
     * @param[in] wp Unused.
     * @param[out] f Internal residuals, at the indices of `y`.
     */
    template <typename scalar_type, typename index_type>
    template <PwmSeries series, typename T>
    [[gnu::always_inline]] void
    Bridge<scalar_type, index_type>::internalResidual(const T* y, const T* yp, const T* w, const T*, T* f) const
    {
      std::array<T, LEGS> m;
      std::array<T, LEGS> s;
      modulation(w[THETA], w + MDQ, m.data());
      pwm_.template switching<series>(m.data(), this->time(), s.data());

#pragma clang loop unroll(full)
      for (size_t n = 0; n < LEGS; ++n)
      {
        const T pole = w[VNEG] + y[S + n] * (w[VPOS] - w[VNEG]);
        const T vf   = y[VO + n] + Rd_ * (y[I + n] - y[IG + n]);

        f[I + n]  = -Ls_ * yp[I + n] - Rs_ * y[I + n] + pole - vf;
        f[VO + n] = -C_ * yp[VO + n] - G_ * y[VO + n] + y[I + n] - y[IG + n];
        f[IG + n] = -Lg_ * yp[IG + n] - Rg_ * y[IG + n] + vf - w[BUS + n];
        f[S + n]  = -y[S + n] + s[n];
      }

      const auto idq  = park(y + I, w[THETA]);
      const auto vodq = park(y + VO, w[THETA]);
      f[ID]           = -y[ID] + idq.d;
      f[IQ]           = -y[IQ] + idq.q;
      f[VOD]          = -y[VOD] + vodq.d;
      f[VOQ]          = -y[VOQ] + vodq.q;
    }

    /**
     * @brief Write the grid-side currents of the parallel converters to the
     *        residual of the bus voltage, and the currents that one converter
     *        draws from its rails.
     *
     * @tparam T Scalar type of the kernel.
     * @param[in] y Internal values, in BridgeInternalVariables order.
     * @param[in] yp,w,wp Unused.
     * @param[out] f External residuals, those of the buses from `BUS`, `VPOS` and `VNEG`.
     */
    template <typename scalar_type, typename index_type>
    template <typename T>
    [[gnu::always_inline]] void
    Bridge<scalar_type, index_type>::externalResidual(const T* y, const T*, const T*, const T*, T* f) const
    {
      T upper{ZERO<RealT>};
      T lower{ZERO<RealT>};
#pragma clang loop unroll(full)
      for (size_t n = 0; n < LEGS; ++n)
      {
        f[BUS + n]  = Np_ * y[IG + n];
        upper      += y[S + n] * y[I + n];
        lower      += (ONE<RealT> - y[S + n]) * y[I + n];
      }
      f[VPOS] = -upper;
      f[VNEG] = -lower;
    }
  } // namespace EMT
} // namespace GridKit
