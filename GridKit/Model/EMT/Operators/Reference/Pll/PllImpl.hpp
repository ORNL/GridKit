/**
 * @file PllImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an EMT phase-locked loop.
 *
 * The model equations are in the `README.md` of this directory, and the
 * kernel arguments are defined in `ComponentImpl.hpp`.
 */

#pragma once

#include <cmath>
#include <numbers>
#include <type_traits>

#include <GridKit/Model/EMT/ComponentImpl.hpp>
#include <GridKit/Model/EMT/Operators/Reference/Pll/Pll.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Construct a PLL on a three-phase bus.
     *
     * @param[in] data Gains.
     */
    template <typename scalar_type, typename index_type>
    Pll<scalar_type, index_type>::Pll(const ModelDataT& data)
      : ComponentT(std::type_identity<Pll>{}),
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
    void Pll<scalar_type, index_type>::initializeMonitor()
    {
      this->setMonitor(MonitorableVariablesT::theta, InternalVariablesT::theta);
      this->setMonitor(MonitorableVariablesT::x, InternalVariablesT::x);
      this->setMonitor(MonitorableVariablesT::omega, InternalVariablesT::omega);
    }

    template <typename scalar_type, typename index_type>
    void Pll<scalar_type, index_type>::setInitialValues(const ModelDataT& data)
    {
      using InitialValues = typename ModelDataT::InitialValues;
      theta_              = requireInitialScalar(data, InitialValues::theta);
      omega_              = requireInitialScalar(data, InitialValues::omega);
    }

    /// Set the angle and the frequency, and check that they track the bus voltage.
    template <typename scalar_type, typename index_type>
    int Pll<scalar_type, index_type>::initialize()
    {
      if (!pll_.tracks(this->connectedBus(BusesT::bus).initialVoltage(), theta_, omega_))
      {
        Log::error() << this->id() << ": angle and frequency are inconsistent with the bus voltage\n";
        return 1;
      }
      this->y(InternalVariablesT::theta)[0]  = theta_;
      this->yp(InternalVariablesT::theta)[0] = omega_;
      this->y(InternalVariablesT::x)[0]      = omega_ - TWO<RealT> * std::numbers::pi_v<RealT> * this->freq_system_base_;
      this->y(InternalVariablesT::omega)[0]  = omega_;
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int Pll<scalar_type, index_type>::checkInitialState(std::span<InitialState> state)
    {
      const RealT v = std::abs(this->connectedBus(BusesT::bus).initialVoltage().values[0]);

      state[this->residualIndex(InternalVariablesT::theta)].scale = std::abs(omega_);
      state[this->residualIndex(InternalVariablesT::x)].scale     = pll_.Ki * v;
      state[this->residualIndex(InternalVariablesT::omega)].scale = std::abs(omega_) + pll_.Kp * v;
      return 0;
    }

    /**
     * @brief Check that the gains are positive.
     *
     * @return The failed checks.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Pll<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Pll");
      pll_.verify(checks);
      return checks;
    }

    /**
     * @brief Tag `theta` and `x` as differential.
     *
     * @return 0.
     */
    template <typename scalar_type, typename index_type>
    int Pll<scalar_type, index_type>::tagDifferentiable()
    {
      this->tag_[this->offset(InternalVariablesT::theta)] = true;
      this->tag_[this->offset(InternalVariablesT::x)]     = true;
      return 0;
    }

    /**
     * @brief Set the tolerance of the angle to `rel_tol` radians, and those
     *        of the integrator state and of the frequency to `rel_tol` times
     *        the system base frequency.
     *
     * @param[in] rel_tol Relative tolerance of the integrator.
     * @return 0.
     */
    template <typename scalar_type, typename index_type>
    int Pll<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      const RealT omega_base = TWO<RealT> * std::numbers::pi_v<RealT> * this->freq_system_base_;

      this->absoluteTolerance(InternalVariablesT::theta)[0] = rel_tol;
      this->absoluteTolerance(InternalVariablesT::x)[0]     = rel_tol * omega_base;
      this->absoluteTolerance(InternalVariablesT::omega)[0] = rel_tol * omega_base;
      return 0;
    }

    /**
     * @brief Write the residuals of the angle, the integrator state and the frequency.
     *
     * The indices are constants, since Enzyme needs the layout at compile time.
     *
     * @tparam T Scalar type of the kernel.
     * @param[in] y,yp Internal values and derivatives, in `PllInternalVariables` order.
     * @param[in] w Bus voltage, phases a, b and c.
     * @param[in] wp Unused.
     * @param[out] f Internal residuals, at the indices of `y`.
     */
    template <typename scalar_type, typename index_type>
    template <typename T>
    [[gnu::always_inline]] void
    Pll<scalar_type, index_type>::internalResidual(const T* y, const T* yp, const T* w, const T*, T* f) const
    {
      constexpr auto THETA = static_cast<size_t>(InternalVariablesT::theta);
      constexpr auto X     = static_cast<size_t>(InternalVariablesT::x);
      constexpr auto OMEGA = static_cast<size_t>(InternalVariablesT::omega);

      const RealT omega_base = TWO<RealT> * std::numbers::pi_v<RealT> * this->freq_system_base_;

      T omega;
      T x_rate;
      pll_.evaluate(w, y[THETA], y[X], omega_base, omega, x_rate);

      f[THETA] = -yp[THETA] + y[OMEGA];
      f[X]     = -yp[X] + x_rate;
      f[OMEGA] = -y[OMEGA] + omega;
    }

    /// A PLL reads the bus voltage and adds no current.
    template <typename scalar_type, typename index_type>
    template <typename T>
    [[gnu::always_inline]] void
    Pll<scalar_type, index_type>::externalResidual(const T*, const T*, const T*, const T*, T*) const
    {
    }
  } // namespace EMT
} // namespace GridKit
