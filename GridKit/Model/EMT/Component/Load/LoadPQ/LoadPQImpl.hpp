/**
 * @file LoadPQImpl.hpp
 * @brief Three-phase power demand with a smooth low-voltage transition.
 */
#pragma once

#include <numbers>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/EMT/Bus/Bus.hpp>
#include <GridKit/Model/EMT/ComponentImpl.hpp>

#include "LoadPQ.hpp"

namespace GridKit
{
  namespace EMT
  {
    template <typename scalar_type, typename index_type>
    LoadPQ<scalar_type, index_type>::LoadPQ(const ModelDataT& data)
      : ComponentT(std::type_identity<LoadPQ>{}), P_(data.P), Q_(data.Q), Vmin_(data.Vmin), Tv_(data.Tv)
    {
      if (!data.initial_values.empty())
      {
        i_ = requireInitialValue(data, LoadPQInitialValues::i, 3);
      }
    }

    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks LoadPQ<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks(CLASS_NAME);
      checks.check(std::isfinite(P_) && std::isfinite(Q_), "P and Q must be finite");
      checks.check(std::isfinite(Vmin_) && Vmin_ > 0, "Vmin must be finite and positive");
      checks.check(std::isfinite(Tv_) && Tv_ > 0, "Tv must be finite and positive");
      return checks;
    }

    template <typename scalar_type, typename index_type>
    int LoadPQ<scalar_type, index_type>::initialize()
    {
      const auto* bus = modelCast<Bus<scalar_type, index_type>>(&this->connectedBus(BusesT::bus));
      if (!bus)
      {
        return 1;
      }
      RealT vms = ZERO<RealT>;
      for (const auto& v : bus->voltage().values)
      {
        vms += HALF<RealT> * std::norm(v);
      }
      this->y(InternalVariablesT::vms)[0] = vms;
      return i_.initialize(this->y(InternalVariablesT::i), this->yp(InternalVariablesT::i));
    }

    template <typename scalar_type, typename index_type>
    int LoadPQ<scalar_type, index_type>::initializeSignals(std::span<InitialState> state)
    {
      for (IdxT k = 0; k < 3; ++k)
      {
        auto& row = state[this->variable_indices_[k]];
        row.value = i_.values[k];
        row.omega = i_.omega;
        row.scale = std::abs(row.value);
        state[this->residual_indices_[this->size() + k]].addCurrent(row.value, row.omega);
      }
      auto& voltage = state[this->variable_indices_[3]];
      voltage.value = this->y(InternalVariablesT::vms)[0];
      voltage.scale = std::abs(voltage.value) / Tv_;
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int LoadPQ<scalar_type, index_type>::tagDifferentiable()
    {
      this->tag_[3] = true;
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int LoadPQ<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      const RealT vbase                                   = this->externalTolerance(0) / rel_tol;
      this->absoluteTolerance(InternalVariablesT::vms)[0] = rel_tol * vbase * vbase;
      std::ranges::fill(this->absoluteTolerance(InternalVariablesT::i), rel_tol * this->va_system_base_ / vbase);
      return 0;
    }

    template <typename scalar_type, typename index_type>
    template <typename T>
    [[gnu::always_inline]] void LoadPQ<scalar_type, index_type>::internalResidual(const T* y, const T* yp, const T* w, const T*, T* f) const
    {
      // A three-wire load draws no zero-sequence current.
      const T     mean  = (w[0] + w[1] + w[2]) / THREE<RealT>;
      const T     v[]   = {w[0] - mean, w[1] - mean, w[2] - mean};
      const T     v2    = v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
      const RealT floor = Vmin_ * Vmin_;
      const T     scale = floor * Math::max(y[3] / floor, ONE<RealT>);
      f[3]              = (v2 - y[3]) / Tv_ - yp[3];
      for (IdxT k = 0; k < 3; ++k)
      {
        const T quadrature = (v[(k + 1) % 3] - v[(k + 2) % 3]) / std::numbers::sqrt3_v<RealT>;
        f[k]               = -y[k] - (P_ * v[k] + Q_ * quadrature) / scale;
      }
    }

    template <typename scalar_type, typename index_type>
    template <typename T>
    [[gnu::always_inline]] void LoadPQ<scalar_type, index_type>::externalResidual(const T* y, const T*, const T*, const T*, T* f) const
    {
      for (IdxT k = 0; k < 3; ++k)
      {
        f[k] = y[k];
      }
    }
  } // namespace EMT
} // namespace GridKit
