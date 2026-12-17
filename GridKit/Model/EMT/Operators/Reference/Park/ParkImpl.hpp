/**
 * @file ParkImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an EMT Park transform.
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
#include <GridKit/Model/EMT/Operators/Reference/Park/Park.hpp>
#include <GridKit/Model/EMT/Operators/Reference/ThreePhase.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Construct a Park transform.
     *
     * Layout: internal variables `dq` and `axis` of size 2, input `abc` of
     * size 3 and input `theta` of size 1.
     */
    template <typename scalar_type, typename index_type>
    Park<scalar_type, index_type>::Park(const ModelDataT& data)
      : ComponentT(std::type_identity<Park>{}),
        base_(data.base)
    {
      if (!data.initial_values.empty())
      {
        setInitialValues(data);
      }
    }

    template <typename scalar_type, typename index_type>
    void Park<scalar_type, index_type>::setInitialValues(const ModelDataT& data)
    {
      using InitialValues = typename ModelDataT::InitialValues;
      abc_                = requireInitialValue(data, InitialValues::abc, 3);
      theta_              = requireInitialScalar(data, InitialValues::theta);
      dq_                 = requireInitialValue(data, InitialValues::dq, 2);
      axis_               = requireInitialValue(data, InitialValues::axis, 2);
    }

    template <typename scalar_type, typename index_type>
    int Park<scalar_type, index_type>::initialize()
    {
      if (dq_.omega != ZERO<RealT> || axis_.omega != ZERO<RealT> || abc_.values.size() != 3)
      {
        return 1;
      }
      if (abc_.omega != ZERO<RealT>)
      {
        const auto shift = std::polar(ONE<RealT>, TWO<RealT> * std::numbers::pi_v<RealT> / THREE<RealT>);
        const auto a     = abc_.values[0];
        if (!abc_.matches({abc_.omega, {a, a * std::conj(shift), a * shift}}))
        {
          return 1;
        }
      }
      return dq_.initialize(this->y(InternalVariablesT::dq), this->yp(InternalVariablesT::dq)) || axis_.initialize(this->y(InternalVariablesT::axis), this->yp(InternalVariablesT::axis));
    }

    template <typename scalar_type, typename index_type>
    int Park<scalar_type, index_type>::initializeSignals(std::span<InitialState> state)
    {
      for (IdxT k = 0; k < this->size(); ++k)
      {
        auto& row = state[this->variable_indices_[k]];
        row.value = this->y_.getData()[k];
        row.scale = k < AXIS_D ? std::abs(abc_.values[0]) : ONE<RealT>;
      }
      return this->initializeInput(state, InputsT::abc, abc_) || this->initializeInput(state, InputsT::theta, {0, {theta_}});
    }

    template <typename scalar_type, typename index_type>
    int Park<scalar_type, index_type>::checkInitialState(std::span<InitialState> state)
    {
      const auto& angle   = state[this->variable_indices_[this->size() + THETA]];
      const bool  nonzero = std::ranges::any_of(abc_.values, [](const auto& value)
                                               { return std::abs(value) > ZERO<RealT>; });
      if (nonzero && std::abs(angle.rate - abc_.omega) > INITIAL_STATE_TOLERANCE<RealT> * std::max(ONE<RealT>, abc_.omega))
      {
        return 1;
      }
      return this->checkInput(state, InputsT::abc, abc_) || this->checkInput(state, InputsT::theta, {0, {theta_}});
    }

    /**
     * @brief Check that `base` is positive and finite.
     *
     * @return The failed checks.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Park<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Park");
      checks.check(base_ > ZERO<RealT> && std::isfinite(base_), "base must be positive and finite");
      return checks;
    }

    /**
     * @brief Set the tolerance of `dq` to `rel_tol` times the rated peak
     *        magnitude, and that of `axis` to `rel_tol`.
     *
     * @param[in] rel_tol Relative tolerance of the integrator.
     * @return 0.
     */
    template <typename scalar_type, typename index_type>
    int Park<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      std::ranges::fill(this->absoluteTolerance(ParkInternalVariables::dq), rel_tol * base_);
      std::ranges::fill(this->absoluteTolerance(ParkInternalVariables::axis), rel_tol);
      return 0;
    }

    /**
     * @brief Write the residuals of the rotating coordinates and of their
     *        direction.
     *
     * The indices are constants, since Enzyme needs the layout at compile time.
     */
    template <typename scalar_type, typename index_type>
    template <typename T>
    [[gnu::always_inline]] void
    Park<scalar_type, index_type>::internalResidual(const T* y, const T*, const T* w, const T*, T* f) const
    {
      // Squared magnitude, in per unit of the rated peak, at or below which the d axis gives the direction
      constexpr RealT MIN_SQUARED = 1.0e-12;

      const auto dq = park(w + ABC, w[THETA]);
      f[D]          = -y[D] + dq.d;
      f[Q]          = -y[Q] + dq.q;

      const T d       = y[D] / base_;
      const T q       = y[Q] / base_;
      const T squared = d * d + q * q;

      // The mask keeps the dependencies on `dq` where the direction is not measured
      T measured = ZERO<RealT>;
      if (squared > MIN_SQUARED)
      {
        measured = ONE<RealT>;
      }
      const T inverse = measured / std::sqrt(std::max(squared, T{MIN_SQUARED}));

      f[AXIS_D] = -y[AXIS_D] + (ONE<RealT> - measured) + inverse * d;
      f[AXIS_Q] = -y[AXIS_Q] + inverse * q;
    }
  } // namespace EMT
} // namespace GridKit
