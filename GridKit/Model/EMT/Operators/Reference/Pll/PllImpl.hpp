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
#include <GridKit/Model/EMT/Operators/Reference/ThreePhase.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Construct a PLL on a three-phase voltage.
     *
     * Layout: internal variables `theta` and `x` of size 1, input `v` of
     * size 3, and output `omega` of size 1.
     */
    template <typename scalar_type, typename index_type>
    Pll<scalar_type, index_type>::Pll(const ModelDataT& data)
      : ComponentT(std::type_identity<Pll>{}),
        Kp_(data.Kp),
        Ki_(data.Ki)
    {
      if (!data.initial_values.empty())
      {
        setInitialValues(data);
      }
    }

    template <typename scalar_type, typename index_type>
    void Pll<scalar_type, index_type>::setInitialValues(const ModelDataT& data)
    {
      using InitialValues = typename ModelDataT::InitialValues;
      v_                  = requireInitialValue(data, InitialValues::v, 3);
      theta_              = requireInitialScalar(data, InitialValues::theta);
      omega_              = requireInitialScalar(data, InitialValues::omega);
    }

    template <typename scalar_type, typename index_type>
    int Pll<scalar_type, index_type>::initialize()
    {
      return initialize(v_, theta_, omega_);
    }

    template <typename scalar_type, typename index_type>
    int Pll<scalar_type, index_type>::initializeSignals(std::span<InitialState> state)
    {
      auto& angle                                                               = state[this->variable_indices_[this->offset(InternalVariablesT::theta)]];
      angle.value                                                               = theta_;
      angle.rate                                                                = omega_;
      state[this->variable_indices_[this->offset(InternalVariablesT::x)]].value = this->y(InternalVariablesT::x)[0];
      this->initializeOutput(state, OutputsT::omega, {0, {omega_}});
      return this->initializeInput(state, InputsT::v, v_);
    }

    template <typename scalar_type, typename index_type>
    int Pll<scalar_type, index_type>::checkInitialState(std::span<InitialState> state)
    {
      if (!v_.values.empty() && this->checkInput(state, InputsT::v, v_) != 0)
      {
        return 1;
      }
      const auto& v     = state[this->variable_indices_[this->size()]];
      auto&       angle = state[this->variable_indices_[this->offset(InternalVariablesT::theta)]];
      auto&       x     = state[this->variable_indices_[this->offset(InternalVariablesT::x)]];
      angle.scale       = std::abs(angle.rate) + Kp_ * std::abs(v.value);
      x.scale           = Ki_ * std::abs(v.value);
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int Pll<scalar_type, index_type>::initialize(const InitialValue<RealT>& v, RealT theta, RealT omega)
    {
      if (v.values.size() != 3)
      {
        return 1;
      }
      const RealT shift = TWO<RealT> * std::numbers::pi_v<RealT> / THREE<RealT>;
      const auto  peak  = std::abs(v.values[0]);
      if (peak > ZERO<RealT> && std::abs(v.omega - omega) > INITIAL_STATE_TOLERANCE<RealT> * std::max(ONE<RealT>, std::abs(omega)))
      {
        return 1;
      }
      if (!v.matches({v.omega, {std::polar(peak, theta), std::polar(peak, theta - shift), std::polar(peak, theta + shift)}}))
      {
        return 1;
      }
      this->y(InternalVariablesT::theta)[0]  = theta;
      this->yp(InternalVariablesT::theta)[0] = omega;
      this->y(InternalVariablesT::x)[0]      = omega - TWO<RealT> * std::numbers::pi_v<RealT> * this->freq_system_base_;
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
      checks.check(Kp_ > ZERO<RealT>, "Kp must be positive");
      checks.check(Ki_ > ZERO<RealT>, "Ki must be positive");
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
      this->tag_[this->offset(PllInternalVariables::theta)] = true;
      this->tag_[this->offset(PllInternalVariables::x)]     = true;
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

      this->absoluteTolerance(PllInternalVariables::theta)[0] = rel_tol;
      this->absoluteTolerance(PllInternalVariables::x)[0]     = rel_tol * omega_base;
      this->outputTolerance(PllOutputs::omega)[0]             = rel_tol * omega_base;
      return 0;
    }

    /**
     * @brief Write the residuals of the angle and of the integrator state.
     *
     * The indices are constants, since Enzyme needs the layout at compile time.
     */
    template <typename scalar_type, typename index_type>
    template <typename T>
    [[gnu::always_inline]] void
    Pll<scalar_type, index_type>::internalResidual(const T* y, const T* yp, const T* w, const T*, T* f) const
    {
      constexpr auto THETA = static_cast<size_t>(PllInternalVariables::theta);
      constexpr auto X     = static_cast<size_t>(PllInternalVariables::x);

      const RealT omega_base = TWO<RealT> * std::numbers::pi_v<RealT> * this->freq_system_base_;
      const T     vq         = park(w, y[THETA]).q;

      f[THETA] = -yp[THETA] + omega_base + Kp_ * vq + y[X];
      f[X]     = -yp[X] + Ki_ * vq;
    }

    /**
     * @brief Write the frequency `omega`.
     */
    template <typename scalar_type, typename index_type>
    template <typename T>
    [[gnu::always_inline]] void
    Pll<scalar_type, index_type>::output(OutputsT, const T* y, const T*, const T* w, const T*, T* f) const
    {
      constexpr auto THETA = static_cast<size_t>(PllInternalVariables::theta);
      constexpr auto X     = static_cast<size_t>(PllInternalVariables::x);

      const RealT omega_base = TWO<RealT> * std::numbers::pi_v<RealT> * this->freq_system_base_;

      f[0] = omega_base + Kp_ * park(w, y[THETA]).q + y[X];
    }
  } // namespace EMT
} // namespace GridKit
