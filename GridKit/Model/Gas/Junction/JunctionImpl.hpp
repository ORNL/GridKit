#pragma once

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>

#include "Junction.hpp"

namespace GridKit::Gas
{
  template <typename scalar_type, typename index_type>
  Junction<scalar_type, index_type>::Junction(const ModelDataT& data)
    : monitor_(std::make_unique<MonitorT>(data))
  {
    size_ = static_cast<IdxT>(Utilities::enum_size<JunctionInternalVariables>());
    initializeParameters(data);
    initializeMonitor();
  }

  template <typename scalar_type, typename index_type>
  void Junction<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
  {
    const Model::InitialValueReader reader(data, data.device_class.c_str());
    const auto                      p = reader.readReal(JunctionInitialValues::p);
    if (!p)
    {
      throw std::invalid_argument(data.label() + ": initial value 'p' is required");
    }
    p_ = *p;
  }

  template <typename scalar_type, typename index_type>
  void Junction<scalar_type, index_type>::initializeMonitor()
  {
    using Variable = typename ModelDataT::MonitorableVariables;
    monitor_->set(Variable::p, [this]
                  { return pressure(); });
  }

  template <typename scalar_type, typename index_type>
  int Junction<scalar_type, index_type>::allocate()
  {
    if (!allocated_)
    {
      this->allocateVectors(size_);
    }
    tag_.resize(1);
    variable_indices_ = {P};
    residual_indices_ = {P};

    if (auto output = ports_.out.template get<JunctionSignalOutputs::p>())
    {
      output.link(&y_.getData()[P], &this->getVariableIndex(P));
    }
    allocated_ = true;
    return 0;
  }

  template <typename scalar_type, typename index_type>
  Model::ConfigurationChecks Junction<scalar_type, index_type>::verify() const
  {
    Model::ConfigurationChecks checks("Junction");
    checks.check(p_ > 0, "initial pressure must be positive");
    checks.check(flows_.size() == 3, "exactly three connections are required");
    this->verifyStorage(checks);
    return checks;
  }

  template <typename scalar_type, typename index_type>
  int Junction<scalar_type, index_type>::initialize()
  {
    y_.getData()[P]  = p_;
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
  void Junction<scalar_type, index_type>::initializePressureRate()
  {
    if constexpr (std::is_same_v<ScalarT, DependencyTracking::Variable>)
    {
      yp_.getData()[P].setValue(pressureRate().getValue());
    }
    else
    {
      yp_.getData()[P] = pressureRate();
    }
    yp_.setDataUpdated();
  }

  template <typename scalar_type, typename index_type>
  int Junction<scalar_type, index_type>::tagDifferentiable()
  {
    tag_[P] = true;
    return 0;
  }

  template <typename scalar_type, typename index_type>
  int Junction<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
  {
    abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
    return 0;
  }

  template <typename scalar_type, typename index_type>
  int Junction<scalar_type, index_type>::evaluateResidual()
  {
    const auto* yp = yp_.getData();
    auto*       f  = f_.getData();
    f[P]           = -this->storage(pressure()) * yp[P] + this->netFlow();
    f_.setDataUpdated();
    return 0;
  }

  template <typename scalar_type, typename index_type>
  const Model::VariableMonitorBase* Junction<scalar_type, index_type>::getMonitor() const
  {
    return monitor_.get();
  }

  template <typename scalar_type, typename index_type>
  Junction<scalar_type, index_type>::~Junction() = default;
} // namespace GridKit::Gas
