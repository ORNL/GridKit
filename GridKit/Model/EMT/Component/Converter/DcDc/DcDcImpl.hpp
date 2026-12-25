/**
 * @file DcDcImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an EMT DC-DC converter.
 *
 * The model equations are in the `README.md` of this directory, and the
 * kernel arguments are defined in `ComponentImpl.hpp`.
 */

#pragma once

#include <cmath>
#include <type_traits>

#include <GridKit/Model/EMT/Component/Converter/DcDc/DcDc.hpp>
#include <GridKit/Model/EMT/ComponentImpl.hpp>
#include <GridKit/Model/EMT/Operators/Modulation/PWM/PwmImpl.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Construct a converter and its modulation.
     *
     * @param[in] data Inductor and modulation parameters.
     */
    template <typename scalar_type, typename index_type>
    DcDc<scalar_type, index_type>::DcDc(const ModelDataT& data)
      : ComponentT(std::type_identity<DcDc>{}),
        R_(data.R),
        L_(data.L),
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
    void DcDc<scalar_type, index_type>::initializeMonitor()
    {
      this->setMonitor(MonitorableVariablesT::i, InternalVariablesT::i);
      this->setMonitor(MonitorableVariablesT::s, InternalVariablesT::s);
    }

    template <typename scalar_type, typename index_type>
    void DcDc<scalar_type, index_type>::setInitialValues(const ModelDataT& data)
    {
      duty_ = requireInitialScalar(data, ModelDataT::InitialValues::duty);
      i_    = requireInitialScalar(data, ModelDataT::InitialValues::i);
    }

    /**
     * @brief Check the inductor and the modulation.
     *
     * @return The failed checks.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks DcDc<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("DcDc");
      checks.check(R_ >= ZERO<RealT>, "R must be nonnegative");
      checks.check(L_ > ZERO<RealT>, "L must be positive");
      const auto pwm_checks = pwm_.verify();
      for (const auto& error : pwm_checks.errors())
      {
        checks.fail(error);
      }
      return checks;
    }

    /**
     * @brief Set the current, the switching function and the slope of the
     *        current, which follows from both.
     *
     * @return 0.
     */
    template <typename scalar_type, typename index_type>
    int DcDc<scalar_type, index_type>::initialize()
    {
      const RealT vpos = this->connectedBus(BusesT::vpos).initialVoltage().values[0].real();
      const RealT vneg = this->connectedBus(BusesT::vneg).initialVoltage().values[0].real();
      const RealT vlow = this->connectedBus(BusesT::vlow).initialVoltage().values[0].real();
      const RealT m    = TWO<RealT> * duty_ - ONE<RealT>;

      auto* y = this->y_.getData();
      y[I]    = i_;
      pwm_.switching(&m, this->time(), y + S);
      this->yp_.getData()[I] = (vlow - vneg - y[S] * (vpos - vneg) - R_ * i_) / L_;
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int DcDc<scalar_type, index_type>::checkInitialState(std::span<InitialState> state)
    {
      const auto& vlow = this->connectedBus(BusesT::vlow);
      const RealT s    = this->y(InternalVariablesT::s)[0];

      state[this->residualIndex(InternalVariablesT::i)].scale = std::abs(vlow.initialVoltage().values[0]);
      state[this->connectedBus(BusesT::vpos).balance()].addCurrent(s * i_, ZERO<RealT>);
      state[this->connectedBus(BusesT::vneg).balance()].addCurrent((ONE<RealT> - s) * i_, ZERO<RealT>);
      state[vlow.balance()].addCurrent(-i_, ZERO<RealT>);
      return 0;
    }

    /**
     * @brief Tag `i` as differential.
     *
     * @return 0.
     */
    template <typename scalar_type, typename index_type>
    int DcDc<scalar_type, index_type>::tagDifferentiable()
    {
      this->tag_[I] = true;
      return 0;
    }

    /**
     * @brief Set the tolerance of the current to `rel_tol` times the system
     *        power base over the base voltage of the low side, and that of the
     *        switching function to `rel_tol`.
     *
     * @param[in] rel_tol Relative tolerance of the integrator.
     * @return 0.
     *
     * @pre The system has bound this converter.
     */
    template <typename scalar_type, typename index_type>
    int DcDc<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      this->absoluteTolerance(InternalVariablesT::i)[0] = rel_tol * this->va_system_base_ / this->connectedBus(BusesT::vlow).baseVoltage();
      this->absoluteTolerance(InternalVariablesT::s)[0] = rel_tol;
      return 0;
    }

    /**
     * @brief Write the residuals of the inductor current and of the switching function.
     *
     * The indices are constants, since Enzyme needs the layout at compile time.
     *
     * @tparam series Series that evaluates the switching function.
     * @tparam T Scalar type of the kernel.
     * @param[in] y,yp Internal values and derivatives, in DcDcInternalVariables order.
     * @param[in] w Voltages of the rails and of the low side, then `duty`.
     * @param[in] wp Unused.
     * @param[out] f Internal residuals, at the indices of `y`.
     */
    template <typename scalar_type, typename index_type>
    template <PwmSeries series, typename T>
    [[gnu::always_inline]] void
    DcDc<scalar_type, index_type>::internalResidual(const T* y, const T* yp, const T* w, const T*, T* f) const
    {
      const T m = TWO<RealT> * w[DUTY] - ONE<RealT>;
      T       s;
      pwm_.template switching<series>(&m, this->time(), &s);

      const T pole = w[VNEG] + y[S] * (w[VPOS] - w[VNEG]);

      f[I] = -L_ * yp[I] - R_ * y[I] + w[VLOW] - pole;
      f[S] = -y[S] + s;
    }

    /**
     * @brief Write the inductor current to the residuals of the rail and low-side voltages.
     *
     * @tparam T Scalar type of the kernel.
     * @param[in] y Internal values, in DcDcInternalVariables order.
     * @param[in] yp,w,wp Unused.
     * @param[out] f External residuals, in DcDcBuses order.
     */
    template <typename scalar_type, typename index_type>
    template <typename T>
    [[gnu::always_inline]] void
    DcDc<scalar_type, index_type>::externalResidual(const T* y, const T*, const T*, const T*, T* f) const
    {
      f[VPOS] = y[S] * y[I];
      f[VNEG] = (ONE<RealT> - y[S]) * y[I];
      f[VLOW] = -y[I];
    }
  } // namespace EMT
} // namespace GridKit
