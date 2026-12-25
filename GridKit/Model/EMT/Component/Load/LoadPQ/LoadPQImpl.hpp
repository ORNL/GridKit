/**
 * @file LoadPQImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an EMT constant-power load.
 *
 * The model equations are in the `README.md` of this directory, and the
 * kernel arguments are defined in `ComponentImpl.hpp`.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <numbers>
#include <type_traits>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/EMT/Component/Load/LoadPQ/LoadPQ.hpp>
#include <GridKit/Model/EMT/ComponentImpl.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Construct a load.
     *
     * @param[in] data Powers, minimum voltage and measurement time constant.
     */
    template <typename scalar_type, typename index_type>
    LoadPQ<scalar_type, index_type>::LoadPQ(const ModelDataT& data)
      : ComponentT(std::type_identity<LoadPQ>{}),
        P_(data.P),
        Q_(data.Q),
        Vmin_(data.Vmin),
        Tv_(data.Tv)
    {
      initializeMonitor();

      if (!data.initial_values.empty())
      {
        setInitialValues(data);
      }
    }

    /// Bind each monitor to its value
    template <typename scalar_type, typename index_type>
    void LoadPQ<scalar_type, index_type>::initializeMonitor()
    {
      this->setMonitor(MonitorableVariablesT::i, InternalVariablesT::i);
      this->setMonitor(MonitorableVariablesT::vms, InternalVariablesT::vms);
    }

    template <typename scalar_type, typename index_type>
    void LoadPQ<scalar_type, index_type>::setInitialValues(const ModelDataT& data)
    {
      i_ = requireInitialValue(data, ModelDataT::InitialValues::i, PHASES);
    }

    /**
     * @brief Check the lowest voltage and the time constant.
     *
     * @return The failed checks.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks LoadPQ<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("LoadPQ");
      checks.check(Vmin_ > ZERO<RealT>, "Vmin must be positive");
      checks.check(Tv_ > ZERO<RealT>, "Tv must be positive");
      return checks;
    }

    /**
     * @brief Set the current, and the measured voltage of balanced phasors.
     *
     * @return 0 on success, 1 if the current is not finite.
     */
    template <typename scalar_type, typename index_type>
    int LoadPQ<scalar_type, index_type>::initialize()
    {
      RealT vms{ZERO<RealT>};
      for (const auto& v : this->connectedBus(BusesT::bus).initialVoltage().values)
      {
        vms += HALF<RealT> * std::norm(v);
      }
      this->y(InternalVariablesT::vms)[0] = vms;
      return i_.initialize(this->y(InternalVariablesT::i), this->yp(InternalVariablesT::i));
    }

    template <typename scalar_type, typename index_type>
    int LoadPQ<scalar_type, index_type>::checkInitialState(std::span<InitialState> state)
    {
      const IdxT i       = this->residualIndex(InternalVariablesT::i);
      const IdxT balance = this->connectedBus(BusesT::bus).balance();
      for (IdxT phase = 0; phase < PHASES; ++phase)
      {
        state[i + phase].scale = std::abs(i_.values[phase]);
        state[balance + phase].addCurrent(i_.values[phase], i_.omega);
      }
      state[this->residualIndex(InternalVariablesT::vms)].scale = this->y(InternalVariablesT::vms)[0];
      return 0;
    }

    /**
     * @brief Tag `vms` as differential.
     *
     * @return 0.
     */
    template <typename scalar_type, typename index_type>
    int LoadPQ<scalar_type, index_type>::tagDifferentiable()
    {
      this->tag_[VMS] = true;
      return 0;
    }

    /**
     * @brief Set the current tolerances to `rel_tol` times the system power
     *        base over the base voltage of the bus, and the tolerance of `vms`
     *        to `rel_tol` times the square of that voltage.
     *
     * @param[in] rel_tol Relative tolerance of the integrator.
     * @return 0.
     *
     * @pre The system has bound this load.
     */
    template <typename scalar_type, typename index_type>
    int LoadPQ<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      const RealT v_base = this->connectedBus(BusesT::bus).baseVoltage();
      std::ranges::fill(this->absoluteTolerance(InternalVariablesT::i), rel_tol * this->va_system_base_ / v_base);
      this->absoluteTolerance(InternalVariablesT::vms)[0] = rel_tol * v_base * v_base;
      return 0;
    }

    /**
     * @brief Write the residuals of the currents and of the measured voltage.
     *
     * @tparam T Scalar type of the kernel.
     * @param[in] y,yp Internal values and derivatives, in LoadPQInternalVariables order.
     * @param[in] w Bus voltage, phases a, b and c.
     * @param[in] wp Unused.
     * @param[out] f Internal residuals, at the indices of `y`.
     */
    template <typename scalar_type, typename index_type>
    template <typename T>
    [[gnu::always_inline]] void
    LoadPQ<scalar_type, index_type>::internalResidual(const T* y, const T* yp, const T* w, const T*, T* f) const
    {
      // The load has no neutral, so it draws no zero-sequence current
      const T mean = (w[BUS] + w[BUS + 1] + w[BUS + 2]) / THREE<RealT>;

      const std::array<T, PHASES> v{w[BUS] - mean, w[BUS + 1] - mean, w[BUS + 2] - mean};

      const RealT v2_min = Vmin_ * Vmin_;
      const T     v2     = v2_min * Math::max(y[VMS] / v2_min, ONE<RealT>);

      f[I]     = -y[I] - (P_ * v[0] + Q_ * (v[1] - v[2]) / std::numbers::sqrt3_v<RealT>) / v2;
      f[I + 1] = -y[I + 1] - (P_ * v[1] + Q_ * (v[2] - v[0]) / std::numbers::sqrt3_v<RealT>) / v2;
      f[I + 2] = -y[I + 2] - (P_ * v[2] + Q_ * (v[0] - v[1]) / std::numbers::sqrt3_v<RealT>) / v2;
      f[VMS]   = -Tv_ * yp[VMS] - y[VMS] + v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
    }

    /**
     * @brief Write `i` to the residual of the bus voltage.
     *
     * @tparam T Scalar type of the kernel.
     * @param[in] y Internal values, in LoadPQInternalVariables order.
     * @param[in] yp,w,wp Unused.
     * @param[out] f External residuals, those of the bus from `BUS`.
     */
    template <typename scalar_type, typename index_type>
    template <typename T>
    [[gnu::always_inline]] void
    LoadPQ<scalar_type, index_type>::externalResidual(const T* y, const T*, const T*, const T*, T* f) const
    {
#pragma clang loop unroll(full)
      for (size_t phase = 0; phase < PHASES; ++phase)
      {
        f[BUS + phase] = y[I + phase];
      }
    }
  } // namespace EMT
} // namespace GridKit
