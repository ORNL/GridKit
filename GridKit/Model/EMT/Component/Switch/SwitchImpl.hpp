/**
 * @file SwitchImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an EMT switch.
 *
 * The model equations are in the `README.md` of this directory, and the
 * kernel arguments are defined in `ComponentImpl.hpp`.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/EMT/Component/Switch/Switch.hpp>
#include <GridKit/Model/EMT/ComponentImpl.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Define one current `i12` and one command `open` per phase.
     *
     * @param[in] data Number of phases.
     */
    template <typename scalar_type, typename index_type>
    Switch<scalar_type, index_type>::Switch(const ModelDataT& data)
      : num_phases_(data.N)
    {
      this->setLayout({num_phases_}, {num_phases_, num_phases_}, {num_phases_});
      i12_offset_  = this->offset(InternalVariablesT::i12);
      bus1_offset_ = this->busOffset(BusesT::bus1);
      bus2_offset_ = this->busOffset(BusesT::bus2);
      open_offset_ = this->inputOffset(SignalInputsT::open);
      initializeMonitor();

      if (!data.initial_values.empty())
      {
        setInitialValues(data);
      }
    }

    /// Bind each monitor to its value
    template <typename scalar_type, typename index_type>
    void Switch<scalar_type, index_type>::initializeMonitor()
    {
      this->setMonitor(MonitorableVariablesT::i12, InternalVariablesT::i12);
    }

    template <typename scalar_type, typename index_type>
    void Switch<scalar_type, index_type>::setInitialValues(const ModelDataT& data)
    {
      using InitialValues = typename ModelDataT::InitialValues;
      i12_                = requireInitialValue(data, InitialValues::i12, num_phases_);
      open_               = requireInitialValue(data, InitialValues::open, num_phases_);
    }

    /**
     * @brief Initialize the current, and check that each phase is open without
     *        current or closed between equal voltages.
     *
     * The phasors are compared, since the residual at the initial time has only
     * their real parts.
     */
    template <typename scalar_type, typename index_type>
    int Switch<scalar_type, index_type>::initialize()
    {
      const auto& v1 = this->connectedBus(BusesT::bus1).initialVoltage();
      const auto& v2 = this->connectedBus(BusesT::bus2).initialVoltage();
      for (IdxT phase = 0; phase < num_phases_; ++phase)
      {
        const RealT open = open_.values[phase].real();
        if (open != ZERO<RealT> && open != ONE<RealT>)
        {
          Log::error() << this->id() << ": 'open' must be 0 or 1 on phase " << phase + 1 << '\n';
          return 1;
        }
        if (open == ONE<RealT> && std::abs(i12_.values[phase]) > INITIAL_STATE_TOLERANCE<RealT>)
        {
          Log::error() << this->id() << ": open phase " << phase + 1 << " has a current\n";
          return 1;
        }
        if (open == ZERO<RealT> && !InitialValue<RealT>{v1.omega, {v1.values[phase]}}.matches({v2.omega, {v2.values[phase]}}))
        {
          Log::error() << this->id() << ": closed phase " << phase + 1 << " has a voltage\n";
          return 1;
        }
      }
      return i12_.initialize(this->y(InternalVariablesT::i12), this->yp(InternalVariablesT::i12));
    }

    template <typename scalar_type, typename index_type>
    int Switch<scalar_type, index_type>::checkInitialState(std::span<InitialState> state)
    {
      const auto& bus1 = this->connectedBus(BusesT::bus1);
      const auto& bus2 = this->connectedBus(BusesT::bus2);
      const auto& v1   = bus1.initialVoltage();
      const auto& v2   = bus2.initialVoltage();
      const IdxT  i12  = this->residualIndex(InternalVariablesT::i12);
      for (IdxT phase = 0; phase < num_phases_; ++phase)
      {
        const RealT open         = open_.values[phase].real();
        state[i12 + phase].scale = open * std::abs(i12_.values[phase]) + (ONE<RealT> - open) * (std::abs(v1.values[phase]) + std::abs(v2.values[phase]));
        state[bus1.balance() + phase].addCurrent(-i12_.values[phase], i12_.omega);
        state[bus2.balance() + phase].addCurrent(i12_.values[phase], i12_.omega);
      }
      return 0;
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
     *        base over the base voltage at terminal 1.
     *
     * @param[in] rel_tol Relative tolerance of the integrator.
     * @return 0.
     *
     * @pre The system has bound this switch.
     */
    template <typename scalar_type, typename index_type>
    int Switch<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      const auto& bus1 = this->connectedBus(BusesT::bus1);
      std::ranges::fill(this->absoluteTolerance(InternalVariablesT::i12), rel_tol * this->va_system_base_ / bus1.baseVoltage());
      return 0;
    }

    /**
     * @brief Write the residual of `i12`: the current of an open phase, and
     *        the voltage across a closed one.
     *
     * @tparam T Scalar type of the kernel.
     * @param[in] y Internal values, `i12` from `i12_offset_`.
     * @param[in] w External values, the bus voltages from `bus1_offset_` and
     *              `bus2_offset_`, and `open` from `open_offset_`.
     * @param[in] yp,wp Unused.
     * @param[out] f Internal residuals, at the indices of `y`.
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
     *
     * @tparam T Scalar type of the kernel.
     * @param[in] y Internal values, `i12` from `i12_offset_`.
     * @param[in] yp,w,wp Unused.
     * @param[out] f External residuals, those of the buses from `bus1_offset_` and `bus2_offset_`.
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
