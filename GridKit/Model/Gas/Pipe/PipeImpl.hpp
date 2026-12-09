#pragma once

#include <cmath>
#include <limits>
#include <numbers>
#include <numeric>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>

#include "Pipe.hpp"

namespace GridKit::Gas
{
  template <typename ScalarT, typename IdxT>
  Pipe<ScalarT, IdxT>::Pipe(RealT pressure_base, RealT mass_flow_base, const ModelDataT& data)
    : Base(0), mass_flow_base_(mass_flow_base), monitor_(std::make_unique<MonitorT>(data))
  {
    using Param = PipeParameters;
    const Model::ParameterReader parameters(data, "Pipe");
    const RealT                  length   = parameters.readReal(Param::L).value_or(0);
    const RealT                  diameter = parameters.readReal(Param::D).value_or(0);
    const RealT                  lambda   = parameters.readReal(Param::lambda).value_or(0);
    const RealT                  a        = parameters.readReal(Param::a).value_or(0);
    const RealT                  dxmax    = parameters.readReal(Param::dxmax).value_or(1000);
    b1_                                   = parameters.readReal(Param::b1).value_or(1);
    const RealT b2                        = parameters.readNonNegative(Param::b2).value_or(0);
    if (!(length > 0 && diameter > 0 && lambda > 0 && a > 0 && dxmax > 0 && b1_ > 0))
    {
      throw std::invalid_argument("Pipe: L, D, lambda, a, dxmax and b1 must be positive");
    }
    if (!(std::isfinite(pressure_base) && pressure_base > 0 && std::isfinite(mass_flow_base) && mass_flow_base > 0))
    {
      throw std::invalid_argument("Pipe: invalid gas system bases");
    }

    const RealT count = std::max(RealT{1}, std::ceil(length / dxmax));
    if (count >= static_cast<RealT>(std::numeric_limits<IdxT>::max() / 8))
    {
      throw std::length_error("Pipe: segment count exceeds index range");
    }
    segments_        = static_cast<IdxT>(count);
    this->size_      = 2 * segments_ - 1;
    const RealT dx   = length / count;
    const RealT area = std::numbers::pi_v<RealT> * diameter * diameter / 4;
    beta_            = b2 * pressure_base;
    Tp_              = area * dx * pressure_base / (a * a * mass_flow_base);
    Tm_              = dx * mass_flow_base / (area * pressure_base);
    Kf_              = lambda * a * a * mass_flow_base / (2 * diameter * area * pressure_base);
    if (!(Tp_ > 0 && Tm_ > 0 && Kf_ > 0 && std::isfinite(Tp_) && std::isfinite(Tm_) && std::isfinite(Kf_) && std::isfinite(beta_)))
    {
      throw std::invalid_argument("Pipe: invalid derived coefficients");
    }
    monitor_->set(PipeMonitorableVariables::m1, [this]
                  { return -massFlow(0) - 0.5 * Tp_ * densitySlope(pressure_ports_[PipeBuses::junction1]->pressure()) * pressure_ports_[PipeBuses::junction1]->pressureRate(); });
    monitor_->set(PipeMonitorableVariables::m2, [this]
                  { return massFlow(segments_ - 1) - 0.5 * Tp_ * densitySlope(pressure_ports_[PipeBuses::junction2]->pressure()) * pressure_ports_[PipeBuses::junction2]->pressureRate(); });
    monitor_->set(PipeMonitorableVariables::linepack, [this]
                  { return linepack(); });
  }

  template <typename ScalarT, typename IdxT>
  int Pipe<ScalarT, IdxT>::allocate()
  {
    Base::allocate();
    if (pressure_ports_[PipeBuses::junction1].connected() && pressure_ports_[PipeBuses::junction2].connected())
    {
      pressure_ports_[PipeBuses::junction1]->connectTerminal(*this, flowSlot(0), -1, Tp_ * b1_ / 2, Tp_ * beta_);
      pressure_ports_[PipeBuses::junction2]->connectTerminal(*this, flowSlot(segments_ - 1), 1, Tp_ * b1_ / 2, Tp_ * beta_);
    }
    return 0;
  }

  template <typename ScalarT, typename IdxT>
  Model::ConfigurationChecks Pipe<ScalarT, IdxT>::verify() const
  {
    Model::ConfigurationChecks checks("Pipe");
    pressure_ports_.verify(checks);
    return checks;
  }

  template <typename ScalarT, typename IdxT>
  int Pipe<ScalarT, IdxT>::initialize()
  {
    const RealT left  = static_cast<RealT>(pressure_ports_[PipeBuses::junction1]->pressure());
    const RealT right = static_cast<RealT>(pressure_ports_[PipeBuses::junction2]->pressure());
    const RealT drop  = (left - right) * meanDensity(left, right);
    const RealT flow  = std::copysign(std::sqrt(std::abs(drop) / (static_cast<RealT>(segments_) * Kf_ * Tm_)), drop);
    for (IdxT j = 1; j < segments_; ++j)
    {
      const RealT fraction = static_cast<RealT>(j) / static_cast<RealT>(segments_);
      const RealT target   = std::lerp(potential(left), potential(right), fraction);
      RealT       low      = std::min(left, right);
      RealT       high     = std::max(left, right);
      for (;;)
      {
        const RealT p = std::midpoint(low, high);
        if (p == low || p == high)
        {
          break;
        }
        if (potential(p) < target)
        {
          low = p;
        }
        else
        {
          high = p;
        }
      }
      this->y_.getData()[j - 1] = low;
    }
    for (IdxT k = 0; k < segments_; ++k)
    {
      this->y_.getData()[flowSlot(k)] = flow;
    }
    this->yp_.setToConst(ScalarT{0.0});
    return this->finishInitialization();
  }

  template <typename ScalarT, typename IdxT>
  int Pipe<ScalarT, IdxT>::tagDifferentiable()
  {
    this->tag_.assign(static_cast<std::size_t>(this->size_), true);
    return 0;
  }

  template <typename ScalarT, typename IdxT>
  int Pipe<ScalarT, IdxT>::evaluateResidual()
  {
    const auto* yp = this->yp_.getData();
    auto*       f  = this->f_.getData();
    for (IdxT j = 1; j < segments_; ++j)
    {
      f[j - 1] = continuity(this, nodeInputs(j).data()) - yp[j - 1];
    }
    for (IdxT k = 0; k < segments_; ++k)
    {
      f[flowSlot(k)] = momentum(this, segmentInputs(k).data()) - yp[flowSlot(k)];
    }
    this->f_.setDataUpdated();
    return 0;
  }

  template <typename ScalarT, typename IdxT>
  const Model::VariableMonitorBase* Pipe<ScalarT, IdxT>::getMonitor() const
  {
    return monitor_.get();
  }

  template <typename ScalarT, typename IdxT>
  IdxT Pipe<ScalarT, IdxT>::flowSlot(IdxT k) const
  {
    return segments_ - 1 + k;
  }

  template <typename ScalarT, typename IdxT>
  ScalarT Pipe<ScalarT, IdxT>::massFlow(IdxT k) const
  {
    return this->y_.getData()[flowSlot(k)];
  }

  template <typename ScalarT, typename IdxT>
  ScalarT Pipe<ScalarT, IdxT>::pressure(IdxT j) const
  {
    if (j == 0)
    {
      return pressure_ports_[PipeBuses::junction1]->pressure();
    }
    if (j == segments_)
    {
      return pressure_ports_[PipeBuses::junction2]->pressure();
    }
    return this->y_.getData()[j - 1];
  }

  template <typename ScalarT, typename IdxT>
  IdxT Pipe<ScalarT, IdxT>::pressureIndex(IdxT j)
  {
    if (j == 0)
    {
      return pressure_ports_[PipeBuses::junction1]->getVariableIndex(0);
    }
    if (j == segments_)
    {
      return pressure_ports_[PipeBuses::junction2]->getVariableIndex(0);
    }
    return this->getVariableIndex(j - 1);
  }

  template <typename ScalarT, typename IdxT>
  std::array<ScalarT, 3> Pipe<ScalarT, IdxT>::nodeInputs(IdxT j) const
  {
    return {pressure(j), massFlow(j - 1), massFlow(j)};
  }

  template <typename ScalarT, typename IdxT>
  std::array<ScalarT, 3> Pipe<ScalarT, IdxT>::segmentInputs(IdxT k) const
  {
    return {pressure(k), pressure(k + 1), massFlow(k)};
  }

  template <typename ScalarT, typename IdxT>
  template <typename T>
  T Pipe<ScalarT, IdxT>::meanDensity(T left, T right) const
  {
    return (b1_ / 2) * (left + right) + (beta_ / 3) * (left * left + left * right + right * right);
  }

  template <typename ScalarT, typename IdxT>
  ScalarT Pipe<ScalarT, IdxT>::density(ScalarT p) const
  {
    return p * (b1_ + beta_ * p);
  }

  template <typename ScalarT, typename IdxT>
  ScalarT Pipe<ScalarT, IdxT>::densitySlope(ScalarT p) const
  {
    return b1_ + 2 * beta_ * p;
  }

  template <typename ScalarT, typename IdxT>
  typename Pipe<ScalarT, IdxT>::RealT Pipe<ScalarT, IdxT>::potential(RealT p) const
  {
    return p * p * (b1_ / 2 + (beta_ / 3) * p);
  }

  template <typename ScalarT, typename IdxT>
  ScalarT Pipe<ScalarT, IdxT>::continuity(const Pipe* pipe, const ScalarT* x)
  {
    return (x[1] - x[2]) / (pipe->Tp_ * pipe->densitySlope(x[0]));
  }

  template <typename ScalarT, typename IdxT>
  ScalarT Pipe<ScalarT, IdxT>::momentum(const Pipe* pipe, const ScalarT* x)
  {
    const ScalarT m = x[2];
    return (x[0] - x[1]) / pipe->Tm_ - pipe->Kf_ * (m < 0.0 ? -(m * m) : m * m) / pipe->meanDensity(x[0], x[1]);
  }

  template <typename ScalarT, typename IdxT>
  ScalarT Pipe<ScalarT, IdxT>::linepack() const
  {
    ScalarT sum = 0.5 * (density(pressure_ports_[PipeBuses::junction1]->pressure()) + density(pressure_ports_[PipeBuses::junction2]->pressure()));
    for (IdxT j = 1; j < segments_; ++j)
    {
      sum += density(pressure(j));
    }
    return mass_flow_base_ * Tp_ * sum;
  }

  template <typename ScalarT, typename IdxT>
  Pipe<ScalarT, IdxT>::~Pipe() = default;
} // namespace GridKit::Gas
