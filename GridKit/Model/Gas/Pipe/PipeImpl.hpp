#pragma once

#include <algorithm>
#include <cmath>
#include <format>
#include <limits>
#include <numbers>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <type_traits>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/Gas/Pipe/Pipe.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>

namespace GridKit::Gas
{
  /**
   * @brief Discretize the pipe on the gas system bases.
   * @param[in] pressure_base Absolute pressure base [Pa].
   * @param[in] mass_flow_base Mass flow base [kg/s].
   * @param[in] data Pipe parameters and monitor selection.
   */
  template <typename scalar_type, typename index_type>
  Pipe<scalar_type, index_type>::Pipe(RealT             pressure_base,
                                      RealT             mass_flow_base,
                                      const ModelDataT& data)
    : mass_flow_base_(mass_flow_base), monitor_(std::make_unique<MonitorT>(data))
  {
    initializeParameters(pressure_base, data);
    initializeMonitor();
  }

  template <typename scalar_type, typename index_type>
  void Pipe<scalar_type, index_type>::initializeParameters(RealT             pressure_base,
                                                           const ModelDataT& data)
  {
    using ParamT = PipeParameters;
    const Model::ParameterReader parameters(data, "Pipe");

    const auto read_positive = [&](ParamT key, std::optional<RealT> default_value = {})
    {
      const auto input = parameters.readReal(key);
      const auto value = input ? input : default_value;
      if (!value)
      {
        throw std::invalid_argument(std::format("Pipe: parameter '{}' is required",
                                                Utilities::enum_name(key)));
      }
      if (*value <= 0)
      {
        throw std::invalid_argument(std::format("Pipe: parameter '{}' must be positive",
                                                Utilities::enum_name(key)));
      }
      return *value;
    };

    const RealT length   = read_positive(ParamT::L);
    const RealT diameter = read_positive(ParamT::D);
    const RealT lambda   = read_positive(ParamT::lambda);
    const RealT a        = read_positive(ParamT::a);
    const RealT dxmax    = read_positive(ParamT::dxmax, 1000);
    b1_                  = read_positive(ParamT::b1, 1);
    const RealT b2       = parameters.readNonNegative(ParamT::b2).value_or(0);

    if (!std::isfinite(pressure_base) || pressure_base <= 0)
    {
      throw std::invalid_argument("Pipe: pressure_base must be finite and positive");
    }
    if (!std::isfinite(mass_flow_base_) || mass_flow_base_ <= 0)
    {
      throw std::invalid_argument("Pipe: mass_flow_base must be finite and positive");
    }

    /// Allow four Jacobian entries for each of the 2N - 1 equations.
    const RealT count = std::max(RealT{1}, std::ceil(length / dxmax));
    if (count >= static_cast<RealT>(std::numeric_limits<IdxT>::max() / 8))
    {
      throw std::length_error("Pipe: segment count exceeds index range");
    }
    segments_        = static_cast<IdxT>(count);
    size_            = 2 * segments_ - 1;
    const RealT dx   = length / count;
    const RealT area = std::numbers::pi_v<RealT> * diameter * diameter / 4;
    beta_            = b2 * pressure_base;
    Tp_              = area * dx * pressure_base / (a * a * mass_flow_base_);
    Tm_              = dx * mass_flow_base_ / (area * pressure_base);
    Kf_              = lambda * a * a * mass_flow_base_
          / (2 * diameter * area * pressure_base);
    end_storage_ = {.constant = Tp_ * b1_ / 2, .slope = Tp_ * beta_};
    if (Tp_ <= 0 || !std::isfinite(Tp_)
        || Tm_ <= 0 || !std::isfinite(Tm_)
        || Kf_ <= 0 || !std::isfinite(Kf_)
        || end_storage_.constant <= 0 || !std::isfinite(end_storage_.constant)
        || !std::isfinite(end_storage_.slope))
    {
      throw std::invalid_argument("Pipe: invalid derived coefficients");
    }
  }

  template <typename scalar_type, typename index_type>
  void Pipe<scalar_type, index_type>::initializeMonitor()
  {
    using VariableT = typename ModelDataT::MonitorableVariables;
    monitor_->set(VariableT::mout1, [this]
                  { return outflow(PipeNodes::node1); });
    monitor_->set(VariableT::mout2, [this]
                  { return outflow(PipeNodes::node2); });
    monitor_->set(VariableT::linepack, [this]
                  { return linepack(); });
  }

  template <typename scalar_type, typename index_type>
  int Pipe<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
  {
    gridkit_component_id_ = component_id;
    return 0;
  }

  template <typename scalar_type, typename index_type>
  int Pipe<scalar_type, index_type>::allocate()
  {
    if (!allocated_)
    {
      this->allocateVectors(size_);
    }

    const auto size = static_cast<size_t>(size_);
    tag_.resize(size);
    variable_indices_.resize(size);
    residual_indices_.resize(size);
    for (IdxT j = 0; j < size_; ++j)
    {
      this->setVariableIndex(j, j);
      this->setResidualIndex(j, j);
    }

    allocated_ = true;
    return 0;
  }

  template <typename scalar_type, typename index_type>
  Model::ConfigurationChecks Pipe<scalar_type, index_type>::verify() const
  {
    Model::ConfigurationChecks checks("Pipe");
    for (auto end : Utilities::enum_values<PipeNodes>())
    {
      if (!nodes_[end])
      {
        checks.fail(std::format("node '{}' is required", Utilities::enum_name(end)));
      }
    }
    return checks;
  }

  /**
   * @brief Connect a terminal and register both flows once the pipe is complete.
   * @param[in] end Terminal to connect.
   * @param[in] node Pressure node at this terminal.
   * @pre The terminal is free and the pipe has not been allocated.
   */
  template <typename scalar_type, typename index_type>
  void Pipe<scalar_type, index_type>::connect(PipeNodes end, NodeT& node)
  {
    if (allocated_ || nodes_[end])
    {
      throw std::logic_error("Pipe connections are fixed");
    }
    nodes_[end] = &node;
    if (!nodes_[PipeNodes::node1] || !nodes_[PipeNodes::node2])
    {
      return;
    }

    for (auto i : Utilities::enum_values<PipeNodes>())
    {
      nodes_[i]->addFlow(nodeFlow(i), end_storage_);
    }
  }

  template <typename scalar_type, typename index_type>
  auto Pipe<scalar_type, index_type>::initialMassFlow(RealT left,
                                                      RealT right) const -> RealT
  {
    const RealT drop = (left - right) * meanDensity(left, right);
    const RealT loss = static_cast<RealT>(segments_) * Kf_ * Tm_;
    return std::copysign(std::sqrt(std::abs(drop) / loss), drop);
  }

  /**
   * @brief Initialize uniform mass flow and a linear pressure potential.
   * @pre Both nodes have supplied positive initial pressures.
   * @return Zero on success.
   */
  template <typename scalar_type, typename index_type>
  int Pipe<scalar_type, index_type>::initialize()
  {
    const RealT left      = nodes_[PipeNodes::node1]->initialPressure();
    const RealT right     = nodes_[PipeNodes::node2]->initialPressure();
    const RealT m         = initialMassFlow(left, right);
    const RealT phi_left  = potential(left);
    const RealT phi_right = potential(right);
    auto*       y         = y_.getData();
    for (IdxT j = 1; j < segments_; ++j)
    {
      const RealT fraction = static_cast<RealT>(j) / static_cast<RealT>(segments_);
      if (beta_ == 0)
      {
        y[j - 1] = std::sqrt(std::lerp(left * left, right * right, fraction));
        continue;
      }

      const RealT target = std::lerp(phi_left, phi_right, fraction);
      RealT       low    = std::min(left, right);
      RealT       high   = std::max(left, right);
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
      y[j - 1] = low;
    }
    for (IdxT k = 0; k < segments_; ++k)
    {
      y[localMassFlowIndex(k)] = m;
    }
    yp_.setToConst(ScalarT{0.0});
    y_.setDataUpdated();
    yp_.setDataUpdated();

    if constexpr (std::is_same_v<ScalarT, DependencyTracking::Variable>)
    {
      this->initializeDependencyTrackingVariableNumbers();
    }
    return 0;
  }

  template <typename scalar_type, typename index_type>
  int Pipe<scalar_type, index_type>::tagDifferentiable()
  {
    tag_.assign(static_cast<std::size_t>(size_), true);
    return 0;
  }

  template <typename scalar_type, typename index_type>
  int Pipe<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
  {
    abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
    return 0;
  }

  template <typename scalar_type, typename index_type>
  int Pipe<scalar_type, index_type>::evaluateResidual()
  {
    auto* f = f_.getData();
    for (IdxT k = 0; k < segments_; ++k)
    {
      SegmentVariablesT y;
      SegmentResidualT  yp, residual;
      const auto        num_equations = segmentVariables(k, y, yp);
      evaluateInternalResidual(y.data(), yp.data(), nullptr, residual.data());
      f[localMassFlowIndex(k)] = residual[M1];
      if (num_equations == NUM_EQUATIONS)
      {
        f[k] = residual[P2];
      }
    }
    f_.setDataUpdated();
    return 0;
  }

  /// Momentum of this segment and mass balance at its right pressure.
  template <typename scalar_type, typename index_type>
  [[gnu::always_inline]] inline int Pipe<scalar_type, index_type>::evaluateInternalResidual(
      const ScalarT* y, const ScalarT* yp, const ScalarT*, ScalarT* f) const
  {
    const ScalarT m1  = y[M1];
    const ScalarT p2  = y[P2];
    const ScalarT p1  = y[P1];
    const ScalarT m2  = y[M2];
    const ScalarT rho = meanDensity(p1, p2);
    const RealT   Kf  = std::copysign(Kf_, static_cast<RealT>(m1));

    f[M1] = -yp[M1] + (p1 - p2) / Tm_ - Kf * m1 * m1 / rho;
    f[P2] = -yp[P2] + (m1 - m2) / (Tp_ * densitySlope(p2));
    return 0;
  }

  template <typename scalar_type, typename index_type>
  const Model::VariableMonitorBase* Pipe<scalar_type, index_type>::getMonitor() const
  {
    return monitor_.get();
  }

  template <typename scalar_type, typename index_type>
  index_type Pipe<scalar_type, index_type>::localMassFlowIndex(IdxT k) const
  {
    return segments_ - 1 + k;
  }

  template <typename scalar_type, typename index_type>
  index_type Pipe<scalar_type, index_type>::massFlowIndex(IdxT k)
  {
    return this->getVariableIndex(localMassFlowIndex(k));
  }

  template <typename scalar_type, typename index_type>
  scalar_type Pipe<scalar_type, index_type>::massFlow(IdxT k) const
  {
    return y_.getData()[localMassFlowIndex(k)];
  }

  template <typename scalar_type, typename index_type>
  auto Pipe<scalar_type, index_type>::nodeFlow(PipeNodes end) const -> typename NodeT::Flow
  {
    const bool first = end == PipeNodes::node1;
    return {.component   = *this,
            .local_index = localMassFlowIndex(first ? 0 : segments_ - 1),
            .sign        = first ? -1.0 : 1.0};
  }

  template <typename scalar_type, typename index_type>
  scalar_type Pipe<scalar_type, index_type>::outflow(PipeNodes end) const
  {
    const auto& node = *nodes_[end];
    const auto  C    = end_storage_.value(node.pressure());
    return nodeFlow(end).value() - C * node.pressureRate();
  }

  template <typename scalar_type, typename index_type>
  scalar_type Pipe<scalar_type, index_type>::pressure(IdxT j) const
  {
    if (j == 0)
    {
      return nodes_[PipeNodes::node1]->pressure();
    }
    if (j == segments_)
    {
      return nodes_[PipeNodes::node2]->pressure();
    }
    return y_.getData()[j - 1];
  }

  template <typename scalar_type, typename index_type>
  index_type Pipe<scalar_type, index_type>::pressureIndex(IdxT j)
  {
    if (j == 0)
    {
      return nodes_[PipeNodes::node1]->pressureIndex();
    }
    if (j == segments_)
    {
      return nodes_[PipeNodes::node2]->pressureIndex();
    }
    return this->getVariableIndex(j - 1);
  }

  /**
   * @brief Gather one segment for residual and Jacobian evaluation.
   * @param[in] k Zero-based segment index.
   * @param[out] y Segment flows and pressures.
   * @param[out] yp Derivatives in residual order.
   * @return Number of equations owned by the pipe on this segment.
   */
  template <typename scalar_type, typename index_type>
  size_t Pipe<scalar_type, index_type>::segmentVariables(IdxT               k,
                                                         SegmentVariablesT& y,
                                                         SegmentResidualT&  yp) const
  {
    const bool last = k + 1 == segments_;
    y[M1]           = massFlow(k);
    y[P2]           = pressure(k + 1);
    y[P1]           = pressure(k);
    y[M2]           = last ? ScalarT{0.0} : massFlow(k + 1);
    yp[M1]          = yp_.getData()[localMassFlowIndex(k)];
    yp[P2]          = last ? ScalarT{0.0} : yp_.getData()[k];
    return last ? 1 : NUM_EQUATIONS;
  }

  template <typename scalar_type, typename index_type>
  template <typename value_type>
  value_type Pipe<scalar_type, index_type>::meanDensity(value_type left,
                                                        value_type right) const
  {
    return (b1_ / 2) * (left + right)
           + (beta_ / 3) * (left * left + left * right + right * right);
  }

  template <typename scalar_type, typename index_type>
  scalar_type Pipe<scalar_type, index_type>::density(ScalarT p) const
  {
    return p * (b1_ + beta_ * p);
  }

  template <typename scalar_type, typename index_type>
  scalar_type Pipe<scalar_type, index_type>::densitySlope(ScalarT p) const
  {
    return b1_ + 2 * beta_ * p;
  }

  template <typename scalar_type, typename index_type>
  auto Pipe<scalar_type, index_type>::potential(RealT p) const -> RealT
  {
    return p * p * (b1_ / 2 + (beta_ / 3) * p);
  }

  template <typename scalar_type, typename index_type>
  scalar_type Pipe<scalar_type, index_type>::linepack() const
  {
    ScalarT sum = 0.5 * (density(pressure(0)) + density(pressure(segments_)));
    for (IdxT j = 1; j < segments_; ++j)
    {
      sum += density(pressure(j));
    }
    return mass_flow_base_ * Tp_ * sum;
  }

  template <typename scalar_type, typename index_type>
  Pipe<scalar_type, index_type>::~Pipe() = default;
} // namespace GridKit::Gas
