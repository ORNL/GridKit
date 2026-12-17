/**
 * @file SwitchImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an EMT switch.
 *
 * The model equations are in the `README.md` of this directory, and the
 * kernel arguments are defined in `ComponentImpl.hpp`.
 */

#pragma once

#include <GridKit/Model/EMT/Component/Switch/Switch.hpp>
#include <GridKit/Model/EMT/ComponentImpl.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Define one current `i12` and one command `open` per phase.
     */
    template <typename scalar_type, typename index_type>
    Switch<scalar_type, index_type>::Switch(const ModelDataT& data)
      : num_phases_(data.N)
    {
      this->setLayout({num_phases_}, {num_phases_, num_phases_}, {num_phases_}, {});
      i12_offset_  = this->offset(SwitchInternalVariables::i12);
      bus1_offset_ = this->busOffset(SwitchBuses::bus1);
      bus2_offset_ = this->busOffset(SwitchBuses::bus2);
      open_offset_ = this->inputOffset(SwitchInputs::open);
      if (!data.initial_values.empty())
      {
        setInitialValues(data);
      }
    }

    template <typename scalar_type, typename index_type>
    void Switch<scalar_type, index_type>::setInitialValues(const ModelDataT& data)
    {
      using InitialValues = typename ModelDataT::InitialValues;
      i12_                = requireInitialValue(data, InitialValues::i12, num_phases_);
      open_               = requireInitialValue(data, InitialValues::open, num_phases_);
    }

    template <typename scalar_type, typename index_type>
    int Switch<scalar_type, index_type>::initialize()
    {
      if (open_.omega != ZERO<RealT> || open_.values.size() != num_phases_)
      {
        return 1;
      }
      return i12_.initialize(this->y(InternalVariablesT::i12), this->yp(InternalVariablesT::i12));
    }

    template <typename scalar_type, typename index_type>
    int Switch<scalar_type, index_type>::initializeSignals(std::span<InitialState> state)
    {
      for (IdxT phase = 0; phase < num_phases_; ++phase)
      {
        auto& i          = state[this->variable_indices_[i12_offset_ + phase]];
        auto& v1         = state[this->residual_indices_[this->size() + bus1_offset_ + phase]];
        auto& v2         = state[this->residual_indices_[this->size() + bus2_offset_ + phase]];
        i.value          = i12_.values[phase];
        i.omega          = i12_.omega;
        const RealT open = open_.values[phase].real();
        if (open == ZERO<RealT>)
        {
          if (!InitialValue<RealT>{v1.omega, {v1.value}}.matches({v2.omega, {v2.value}}))
          {
            return 1;
          }
          i.scale = std::abs(v1.value) + std::abs(v2.value);
        }
        else if (open != ONE<RealT> || std::abs(i.value) > INITIAL_STATE_TOLERANCE<RealT>)
        {
          return 1;
        }
        v1.addCurrent(-i.value, i.omega);
        v2.addCurrent(i.value, i.omega);
      }
      return this->initializeInput(state, InputsT::open, open_);
    }

    /**
     * @brief Check that the number of phases is positive.
     *
     * @return The failed checks.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Switch<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Switch");
      checks.check(num_phases_ > 0, "Number of phases must be positive");
      return checks;
    }

    /**
     * @brief Set the current tolerances to `rel_tol` times the system power
     *        base over the base voltage of terminal 1.
     *
     * @param[in] rel_tol Relative tolerance of the integrator.
     * @return 0.
     *
     * @pre The bus at `bus1` has set its tolerances with the same `rel_tol`.
     */
    template <typename scalar_type, typename index_type>
    int Switch<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      const auto i12 = this->absoluteTolerance(SwitchInternalVariables::i12);
      for (IdxT phase = 0; phase < num_phases_; ++phase)
      {
        const RealT v_base = this->externalTolerance(bus1_offset_ + phase) / rel_tol;
        i12[phase]         = rel_tol * this->va_system_base_ / v_base;
      }
      return 0;
    }

    /**
     * @brief Write the contact equation of each phase.
     *
     * An open contact carries no current and a closed contact no voltage.
     */
    template <typename scalar_type, typename index_type>
    template <typename T>
    void Switch<scalar_type, index_type>::internalResidual(const T* y, const T*, const T* w, const T*, T* f) const
    {
      for (IdxT phase = 0; phase < num_phases_; ++phase)
      {
        const T open           = w[open_offset_ + phase];
        f[i12_offset_ + phase] = open * y[i12_offset_ + phase] + (ONE<RealT> - open) * (w[bus2_offset_ + phase] - w[bus1_offset_ + phase]);
      }
    }

    /**
     * @brief Write the series current to the residuals of the bus voltages.
     */
    template <typename scalar_type, typename index_type>
    template <typename T>
    void Switch<scalar_type, index_type>::externalResidual(const T* y, const T*, const T*, const T*, T* f) const
    {
      for (IdxT phase = 0; phase < num_phases_; ++phase)
      {
        f[bus1_offset_ + phase] = -y[i12_offset_ + phase];
        f[bus2_offset_ + phase] = y[i12_offset_ + phase];
      }
    }
  } // namespace EMT
} // namespace GridKit
