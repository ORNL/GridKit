#pragma once

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>

#include "Compressor.hpp"

namespace GridKit::Gas
{
  template <typename scalar_type, typename index_type>
  Compressor<scalar_type, index_type>::Compressor(NodeT& suction, const ModelDataT& data)
    : suction_(suction), monitor_(std::make_unique<MonitorT>(data))
  {
    size_ = static_cast<IdxT>(Utilities::enum_size<CompressorInternalVariables>());
    initializeParameters(data);
    initializeMonitor();
  }

  template <typename scalar_type, typename index_type>
  void Compressor<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
  {
    const Model::InitialValueReader reader(data, "Compressor");
    const auto                      alpha = reader.readReal(CompressorInitialValues::alpha);
    if (!alpha)
    {
      throw std::invalid_argument(data.label() + ": 'alpha' is required in the state file");
    }
    ratio_ = *alpha;
  }

  template <typename scalar_type, typename index_type>
  void Compressor<scalar_type, index_type>::initializeMonitor()
  {
    monitor_->set(CompressorMonitorableVariables::p, [this]
                  { return this->pressure(); });
    monitor_->set(CompressorMonitorableVariables::m, [this]
                  { return this->storage(this->pressure()) * this->pressureRate() - this->netFlow(); });
  }

  template <typename scalar_type, typename index_type>
  void Compressor<scalar_type, index_type>::addFlow(const typename NodeT::Flow& flow, RealT storage_constant, RealT storage_slope)
  {
    NodeT::addFlow(flow, storage_constant, storage_slope);
    // With p = ratio * p_s, the suction balance sees ratio * C(ratio * p_s).
    suction_.addFlow(flow, ratio_ * storage_constant, ratio_ * ratio_ * storage_slope);
  }

  template <typename scalar_type, typename index_type>
  int Compressor<scalar_type, index_type>::allocate()
  {
    if (!allocated_)
    {
      this->allocateVectors(size_);
    }
    tag_.resize(1);
    variable_indices_ = {P};
    residual_indices_ = {P};

    if (auto output = ports_.out.template get<CompressorSignalOutputs::p>())
    {
      output.link(&y_.getData()[P], &this->getVariableIndex(P));
    }
    allocated_ = true;
    return 0;
  }

  template <typename scalar_type, typename index_type>
  Model::ConfigurationChecks Compressor<scalar_type, index_type>::verify() const
  {
    Model::ConfigurationChecks checks("Compressor");
    checks.check(ratio_ > 0, "alpha must be positive");
    checks.check(this->flows_.size() == 1, "exactly one discharge connection is required");
    return checks;
  }

  template <typename scalar_type, typename index_type>
  int Compressor<scalar_type, index_type>::initialize()
  {
    y_.getData()[P]  = initialPressure();
    yp_.getData()[P] = 0.0;
    y_.setDataUpdated();
    yp_.setDataUpdated();

    if constexpr (std::is_same_v<ScalarT, DependencyTracking::Variable>)
    {
      this->initializeDependencyTrackingVariableNumbers();
    }
    return 0;
  }

  template <typename scalar_type, typename index_type>
  int Compressor<scalar_type, index_type>::tagDifferentiable()
  {
    tag_[P] = false;
    return 0;
  }

  template <typename scalar_type, typename index_type>
  int Compressor<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
  {
    abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
    return 0;
  }

  template <typename scalar_type, typename index_type>
  int Compressor<scalar_type, index_type>::evaluateResidual()
  {
    const ScalarT y[] = {pressure(), suction_.pressure()};
    evaluateInternalResidual(y, nullptr, nullptr, f_.getData());
    f_.setDataUpdated();
    return 0;
  }

  template <typename scalar_type, typename index_type>
  [[gnu::always_inline]] inline int Compressor<scalar_type, index_type>::evaluateInternalResidual(
      const ScalarT* y, const ScalarT*, const ScalarT*, ScalarT* f) const
  {
    f[P] = -y[P] + ratio_ * y[1];
    return 0;
  }

  template <typename scalar_type, typename index_type>
  const Model::VariableMonitorBase* Compressor<scalar_type, index_type>::getMonitor() const
  {
    return monitor_.get();
  }

  template <typename scalar_type, typename index_type>
  Compressor<scalar_type, index_type>::~Compressor() = default;
} // namespace GridKit::Gas
