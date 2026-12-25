/**
 * @file BatteryImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an EMT battery.
 *
 * The model equations are in the `README.md` of this directory, and the
 * kernel arguments are defined in `ComponentImpl.hpp`.
 */

#pragma once

#include <cmath>
#include <type_traits>

#include <GridKit/Model/EMT/Component/Source/Battery/Battery.hpp>
#include <GridKit/Model/EMT/ComponentImpl.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Construct a battery.
     *
     * @param[in] data Open-circuit voltage and internal resistance.
     */
    template <typename scalar_type, typename index_type>
    Battery<scalar_type, index_type>::Battery(const ModelDataT& data)
      : ComponentT(std::type_identity<Battery>{}),
        E_(data.E),
        R_(data.R)
    {
      initializeMonitor();

      if (!data.initial_values.empty())
      {
        setInitialValues(data);
      }
    }

    /// Bind each monitor to its value
    template <typename scalar_type, typename index_type>
    void Battery<scalar_type, index_type>::initializeMonitor()
    {
      this->setMonitor(MonitorableVariablesT::i, InternalVariablesT::i);
    }

    template <typename scalar_type, typename index_type>
    void Battery<scalar_type, index_type>::setInitialValues(const ModelDataT& data)
    {
      i_ = requireInitialScalar(data, ModelDataT::InitialValues::i);
    }

    /**
     * @brief Check the open-circuit voltage and the resistance.
     *
     * @return The failed checks.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Battery<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Battery");
      checks.check(E_ > ZERO<RealT>, "E must be positive");
      checks.check(R_ > ZERO<RealT>, "R must be positive");
      return checks;
    }

    /**
     * @brief Set the current.
     *
     * @return 0.
     */
    template <typename scalar_type, typename index_type>
    int Battery<scalar_type, index_type>::initialize()
    {
      this->y(InternalVariablesT::i)[0] = i_;
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int Battery<scalar_type, index_type>::checkInitialState(std::span<InitialState> state)
    {
      const auto& vpos = this->connectedBus(BusesT::vpos);
      const auto& vneg = this->connectedBus(BusesT::vneg);

      state[this->residualIndex(InternalVariablesT::i)].scale = E_ + std::abs(vpos.initialVoltage().values[0]) + std::abs(vneg.initialVoltage().values[0]);
      state[vpos.balance()].addCurrent(i_, ZERO<RealT>);
      state[vneg.balance()].addCurrent(-i_, ZERO<RealT>);
      return 0;
    }

    /**
     * @brief Set the tolerance to `rel_tol` times the current that the system
     *        power base draws at the open-circuit voltage.
     *
     * @param[in] rel_tol Relative tolerance of the integrator.
     * @return 0.
     */
    template <typename scalar_type, typename index_type>
    int Battery<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      this->absoluteTolerance(InternalVariablesT::i)[0] = rel_tol * this->va_system_base_ / E_;
      return 0;
    }

    /**
     * @brief Write the residual of the current.
     *
     * @tparam T Scalar type of the kernel.
     * @param[in] y Internal values, in BatteryInternalVariables order.
     * @param[in] yp,wp Unused.
     * @param[in] w Terminal voltages, in BatteryBuses order.
     * @param[out] f Internal residuals, at the indices of `y`.
     */
    template <typename scalar_type, typename index_type>
    template <typename T>
    [[gnu::always_inline]] void
    Battery<scalar_type, index_type>::internalResidual(const T* y, const T*, const T* w, const T*, T* f) const
    {
      f[I] = -R_ * y[I] + E_ - (w[VPOS] - w[VNEG]);
    }

    /**
     * @brief Write the current to the residuals of the terminal voltages.
     *
     * @tparam T Scalar type of the kernel.
     * @param[in] y Internal values, in BatteryInternalVariables order.
     * @param[in] yp,w,wp Unused.
     * @param[out] f External residuals, in BatteryBuses order.
     */
    template <typename scalar_type, typename index_type>
    template <typename T>
    [[gnu::always_inline]] void
    Battery<scalar_type, index_type>::externalResidual(const T* y, const T*, const T*, const T*, T* f) const
    {
      f[VPOS] = y[I];
      f[VNEG] = -y[I];
    }
  } // namespace EMT
} // namespace GridKit
