/**
 * @file PmuImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an EMT phasor measurement unit.
 *
 * The model equations are in the `README.md` of this directory, and the
 * kernel arguments are defined in `ComponentImpl.hpp`.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <numbers>
#include <type_traits>

#include <GridKit/Model/EMT/ComponentImpl.hpp>
#include <GridKit/Model/EMT/Operators/Reference/Pmu/Pmu.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Construct a phasor measurement unit on a three-phase bus.
     *
     * @param[in] data Gains of the phase-locked loop.
     */
    template <typename scalar_type, typename index_type>
    Pmu<scalar_type, index_type>::Pmu(const ModelDataT& data)
      : ComponentT(std::type_identity<Pmu>{}),
        pll_{data.Kp, data.Ki}
    {
      initializeMonitor();

      if (!data.initial_values.empty())
      {
        setInitialValues(data);
      }
    }

    /// Bind each monitor to its value
    template <typename scalar_type, typename index_type>
    void Pmu<scalar_type, index_type>::initializeMonitor()
    {
      this->setMonitor(MonitorableVariablesT::vms, InternalVariablesT::vms);
      this->setMonitor(MonitorableVariablesT::p, InternalVariablesT::p);
      this->setMonitor(MonitorableVariablesT::q, InternalVariablesT::q);
      this->setMonitor(MonitorableVariablesT::theta, InternalVariablesT::theta);
      this->setMonitor(MonitorableVariablesT::x, InternalVariablesT::x);
      this->setMonitor(MonitorableVariablesT::vrms, InternalVariablesT::vrms);
      this->setMonitor(MonitorableVariablesT::omega, InternalVariablesT::omega);
    }

    template <typename scalar_type, typename index_type>
    void Pmu<scalar_type, index_type>::setInitialValues(const ModelDataT& data)
    {
      using InitialValues = typename ModelDataT::InitialValues;
      i_                  = requireInitialValue(data, InitialValues::i, this->inputSize(SignalInputsT::i));
      vrms_               = requireInitialScalar(data, InitialValues::vrms);
      theta_              = requireInitialScalar(data, InitialValues::theta);
      omega_              = requireInitialScalar(data, InitialValues::omega);
      p_                  = requireInitialScalar(data, InitialValues::p);
      q_                  = requireInitialScalar(data, InitialValues::q);
    }

    /**
     * @brief Set the measurements, and check that the angle and the frequency
     *        track the bus voltage and that the powers are constant.
     */
    template <typename scalar_type, typename index_type>
    int Pmu<scalar_type, index_type>::initialize()
    {
      const auto& v = this->connectedBus(BusesT::bus).initialVoltage();
      if (vrms_ < ZERO<RealT>)
      {
        Log::error() << this->id() << ": RMS voltage must be nonnegative\n";
        return 1;
      }
      if (!pll_.tracks(v, theta_, omega_))
      {
        Log::error() << this->id() << ": angle and frequency are inconsistent with the bus voltage\n";
        return 1;
      }

      // The products of the phasors sum to the term of the powers at twice the frequency of the bus voltage, which constant
      // powers do not have. Currents of another frequency give no constant power.
      const auto a = v.values[0] * i_.values[0];
      const auto b = v.values[1] * i_.values[1];
      const auto c = v.values[2] * i_.values[2];
      power_scale_ = std::abs(a) + std::abs(b) + std::abs(c);
      RealT ripple = std::abs(a + b + c);
      if (i_.omega != v.omega)
      {
        ripple = power_scale_;
      }
      if (v.omega != ZERO<RealT> && ripple > INITIAL_STATE_TOLERANCE<RealT> * std::max(ONE<RealT>, power_scale_))
      {
        Log::error() << this->id() << ": powers are not constant for the bus voltage and the current\n";
        return 1;
      }

      this->y(InternalVariablesT::vms)[0]    = vrms_ * vrms_;
      this->y(InternalVariablesT::p)[0]      = p_;
      this->y(InternalVariablesT::q)[0]      = q_;
      this->y(InternalVariablesT::theta)[0]  = theta_;
      this->yp(InternalVariablesT::theta)[0] = omega_;
      this->y(InternalVariablesT::x)[0]      = omega_ - TWO<RealT> * std::numbers::pi_v<RealT> * this->freq_system_base_;
      this->y(InternalVariablesT::vrms)[0]   = vrms_;
      this->y(InternalVariablesT::omega)[0]  = omega_;
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int Pmu<scalar_type, index_type>::checkInitialState(std::span<InitialState> state)
    {
      const RealT rate = TWO<RealT> * this->freq_system_base_;
      const RealT v    = std::abs(this->connectedBus(BusesT::bus).initialVoltage().values[0]);

      state[this->residualIndex(InternalVariablesT::vms)].scale   = rate * vrms_ * vrms_;
      state[this->residualIndex(InternalVariablesT::p)].scale     = rate * power_scale_;
      state[this->residualIndex(InternalVariablesT::q)].scale     = rate * power_scale_;
      state[this->residualIndex(InternalVariablesT::theta)].scale = std::abs(omega_);
      state[this->residualIndex(InternalVariablesT::x)].scale     = pll_.Ki * v;
      state[this->residualIndex(InternalVariablesT::vrms)].scale  = vrms_;
      state[this->residualIndex(InternalVariablesT::omega)].scale = std::abs(omega_) + pll_.Kp * v;
      return 0;
    }

    /**
     * @brief Check that the gains are positive.
     *
     * @return The failed checks.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Pmu<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Pmu");
      pll_.verify(checks);
      return checks;
    }

    /**
     * @brief Tag `vms`, `p`, `q`, `theta` and `x` as differential.
     *
     * @return 0.
     */
    template <typename scalar_type, typename index_type>
    int Pmu<scalar_type, index_type>::tagDifferentiable()
    {
      this->tag_[this->offset(InternalVariablesT::vms)]   = true;
      this->tag_[this->offset(InternalVariablesT::p)]     = true;
      this->tag_[this->offset(InternalVariablesT::q)]     = true;
      this->tag_[this->offset(InternalVariablesT::theta)] = true;
      this->tag_[this->offset(InternalVariablesT::x)]     = true;
      return 0;
    }

    /**
     * @brief Set the tolerance of the RMS voltage to `rel_tol` times the bus
     *        base voltage, that of the mean-square voltage to its square,
     *        those of the powers to `rel_tol` times the system power base,
     *        that of the angle to `rel_tol` radians, and those of the
     *        integrator state and of the frequency to `rel_tol` times the
     *        system base frequency.
     *
     * @param[in] rel_tol Relative tolerance of the integrator.
     * @return 0.
     *
     * @pre The system has bound this unit.
     */
    template <typename scalar_type, typename index_type>
    int Pmu<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      const RealT voltage    = rel_tol * this->connectedBus(BusesT::bus).baseVoltage();
      const RealT power      = rel_tol * this->va_system_base_;
      const RealT omega_base = TWO<RealT> * std::numbers::pi_v<RealT> * this->freq_system_base_;

      this->absoluteTolerance(InternalVariablesT::vms)[0]   = voltage * voltage;
      this->absoluteTolerance(InternalVariablesT::p)[0]     = power;
      this->absoluteTolerance(InternalVariablesT::q)[0]     = power;
      this->absoluteTolerance(InternalVariablesT::theta)[0] = rel_tol;
      this->absoluteTolerance(InternalVariablesT::x)[0]     = rel_tol * omega_base;
      this->absoluteTolerance(InternalVariablesT::vrms)[0]  = voltage;
      this->absoluteTolerance(InternalVariablesT::omega)[0] = rel_tol * omega_base;
      return 0;
    }

    /**
     * @brief Write the residuals of the measurements and of the phase-locked loop.
     *
     * The mean-square voltage and the powers follow their instantaneous
     * values over half a cycle of the system frequency base. The mean over
     * the phases is removed, so on a balanced bus `vrms` is the line-to-line
     * RMS voltage. The indices are constants, since Enzyme needs the layout
     * at compile time.
     *
     * @tparam T Scalar type of the kernel.
     * @param[in] y,yp Internal values and derivatives, in `PmuInternalVariables` order.
     * @param[in] w Bus voltage, then current, phases a, b and c of each.
     * @param[in] wp Unused.
     * @param[out] f Internal residuals, at the indices of `y`.
     */
    template <typename scalar_type, typename index_type>
    template <typename T>
    [[gnu::always_inline]] void
    Pmu<scalar_type, index_type>::internalResidual(const T* y, const T* yp, const T* w, const T*, T* f) const
    {
      constexpr auto VMS   = static_cast<size_t>(InternalVariablesT::vms);
      constexpr auto P     = static_cast<size_t>(InternalVariablesT::p);
      constexpr auto Q     = static_cast<size_t>(InternalVariablesT::q);
      constexpr auto THETA = static_cast<size_t>(InternalVariablesT::theta);
      constexpr auto X     = static_cast<size_t>(InternalVariablesT::x);
      constexpr auto VRMS  = static_cast<size_t>(InternalVariablesT::vrms);
      constexpr auto OMEGA = static_cast<size_t>(InternalVariablesT::omega);

      // First external value of the current, after the bus voltage
      constexpr IdxT I = NUM_BUS_VARIABLES[static_cast<size_t>(BusesT::bus)];

      const RealT rate       = TWO<RealT> * this->freq_system_base_;
      const RealT omega_base = TWO<RealT> * std::numbers::pi_v<RealT> * this->freq_system_base_;

      const T v_mean = (w[0] + w[1] + w[2]) / THREE<RealT>;
      const T va     = w[0] - v_mean;
      const T vb     = w[1] - v_mean;
      const T vc     = w[2] - v_mean;

      const T squared  = va * va + vb * vb + vc * vc;
      const T power    = va * w[I] + vb * w[I + 1] + vc * w[I + 2];
      const T reactive = ((vb - vc) * w[I] + (vc - va) * w[I + 1] + (va - vb) * w[I + 2]) / std::numbers::sqrt3_v<RealT>;

      T omega;
      T x_rate;
      pll_.evaluate(w, y[THETA], y[X], omega_base, omega, x_rate);

      // The square root has no derivative on a dead bus, where the product keeps the dependency on `vms`
      T vrms = ZERO<RealT> * y[VMS];
      if (y[VMS] > ZERO<RealT>)
      {
        vrms = std::sqrt(y[VMS]);
      }

      f[VMS]   = -yp[VMS] + rate * (squared - y[VMS]);
      f[P]     = -yp[P] + rate * (power - y[P]);
      f[Q]     = -yp[Q] + rate * (reactive - y[Q]);
      f[THETA] = -yp[THETA] + y[OMEGA];
      f[X]     = -yp[X] + x_rate;
      f[VRMS]  = -y[VRMS] + vrms;
      f[OMEGA] = -y[OMEGA] + omega;
    }

    /// A phasor measurement unit reads the bus voltage and adds no current.
    template <typename scalar_type, typename index_type>
    template <typename T>
    [[gnu::always_inline]] void
    Pmu<scalar_type, index_type>::externalResidual(const T*, const T*, const T*, const T*, T*) const
    {
    }
  } // namespace EMT
} // namespace GridKit
