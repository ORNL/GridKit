/**
 * @file SignalImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an EMT signal.
 *
 * The model equations are in the `README.md` of this directory, and the
 * kernel arguments are defined in `ComponentImpl.hpp`.
 */

#pragma once

#include <GridKit/Model/EMT/ComponentImpl.hpp>
#include <GridKit/Model/EMT/Operators/Reference/Signal/Signal.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Construct `N` signals.
     *
     * Layout: internal variable `s` of size `N`, with no bus, input or
     * output.
     */
    template <typename scalar_type, typename index_type>
    Signal<scalar_type, index_type>::Signal(const ModelDataT& data)
      : num_signals_(data.N),
        constant_(data.constant)
    {
      this->setLayout({num_signals_}, {}, {}, {});
      s_offset_ = this->offset(SignalInternalVariables::s);
    }

    /**
     * @brief Check that `N` is positive.
     *
     * @return The failed checks.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Signal<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Signal");
      checks.check(num_signals_ > 0, "N must be positive");
      return checks;
    }

    /**
     * @brief Write the residual of `s`: minus its derivative if it is constant,
     *        and otherwise minus `s`, to which the output it follows is added.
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
