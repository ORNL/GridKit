/**
 * @file SignalImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an EMT signal.
 *
 * The model equations are in the `README.md` of this directory, and the
 * kernel arguments are defined in `ComponentImpl.hpp`.
 */

#pragma once

#include <algorithm>

#include <GridKit/Model/EMT/ComponentImpl.hpp>
#include <GridKit/Model/EMT/Operators/Reference/Signal/Signal.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Set up one entry of `s` per signal.
     *
     * @param[in] data Number of signals and whether they are constant.
     */
    template <typename scalar_type, typename index_type>
    Signal<scalar_type, index_type>::Signal(const ModelDataT& data)
      : num_signals_(data.N),
        constant_(data.constant)
    {
      this->setLayout({num_signals_}, {}, {}, {});
      s_offset_ = this->offset(SignalInternalVariables::s);

      if (!data.initial_values.empty())
      {
        setInitialValues(data);
      }
    }

    template <typename scalar_type, typename index_type>
    void Signal<scalar_type, index_type>::setInitialValues(const ModelDataT& data)
    {
      using InitialValues = typename ModelDataT::InitialValues;
      s_                  = requireInitialValue(data, InitialValues::s, num_signals_);
    }

    template <typename scalar_type, typename index_type>
    int Signal<scalar_type, index_type>::initialize()
    {
      if (constant_ && s_.omega != ZERO<RealT>)
      {
        Log::error() << this->id() << ": constant signals require numbers\n";
        return 1;
      }
      // A signal listed in the case has no producer contributing to its residual.
      if (!constant_ && std::ranges::any_of(s_.values, [](const auto& value)
                                            { return std::abs(value) > INITIAL_STATE_TOLERANCE<RealT>; }))
      {
        Log::error() << this->id() << ": a nonzero signal needs a constant value or a connected output\n";
        return 1;
      }
      return s_.initialize(this->y(InternalVariablesT::s), this->yp(InternalVariablesT::s));
    }

    template <typename scalar_type, typename index_type>
    int Signal<scalar_type, index_type>::initializeSignals(std::span<InitialState> state)
    {
      for (IdxT entry = 0; entry < s_.values.size(); ++entry)
      {
        auto& row = state[this->variable_indices_[entry]];
        row.value = s_.values[entry];
        row.omega = s_.omega;
      }
      return 0;
    }

    /**
     * @brief Check that the number of signals is positive.
     *
     * @return The failed checks.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Signal<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Signal");
      checks.check(num_signals_ > 0, "Number of signals must be positive");
      return checks;
    }

    /**
     * @brief Tag `s` as differential if the signals are constant.
     *
     * @return 0.
     */
    template <typename scalar_type, typename index_type>
    int Signal<scalar_type, index_type>::tagDifferentiable()
    {
      std::fill(this->tag_.begin(), this->tag_.end(), constant_);
      return 0;
    }

    /**
     * @brief Write `-ds/dt` for a constant signal or `-s` for a signal that
     *        follows an output.
     *
     * @tparam T Scalar type of the kernel.
     * @param[in] y Internal values, `s` from `s_offset_`.
     * @param[in] yp Internal derivatives, at the same indices.
     * @param[in] w,wp Unused.
     * @param[out] f Internal residuals, those of `s` from `s_offset_`.
     */
    template <typename scalar_type, typename index_type>
    template <typename T>
    void Signal<scalar_type, index_type>::internalResidual(const T* y, const T* yp, const T*, const T*, T* f) const
    {
      const T* s = y;
      if (constant_)
      {
        s = yp;
      }
      for (IdxT signal = 0; signal < num_signals_; ++signal)
      {
        f[s_offset_ + signal] = -s[s_offset_ + signal];
      }
    }
  } // namespace EMT
} // namespace GridKit
