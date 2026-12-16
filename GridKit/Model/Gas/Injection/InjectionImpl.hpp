#pragma once

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>

#include "Injection.hpp"

namespace GridKit::Gas
{
  template <typename scalar_type, typename index_type>
  Injection<scalar_type, index_type>::Injection(NodeT& node, const ModelDataT& data)
    : node_(node), monitor_(std::make_unique<MonitorT>(data))
  {
    size_ = static_cast<IdxT>(Utilities::enum_size<InjectionInternalVariables>());
    initializeParameters(data);
    initializeMonitor();
    node_.addFlow({this, M, 1}, 0, 0);
  }

  template <typename scalar_type, typename index_type>
  void Injection<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
  {
    const Model::ParameterReader reader(data, "Injection");
    Preg_ = reader.readNonNegative(InjectionParameters::Preg).value_or(0);
  }

  template <typename scalar_type, typename index_type>
  void Injection<scalar_type, index_type>::initializeMonitor()
  {
    monitor_->set(InjectionMonitorableVariables::m, [this]
                  { return this->y_.getData()[M]; });
  }

  template <typename scalar_type, typename index_type>
  int Injection<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
  {
    this->gridkit_component_id_ = component_id;
    return 0;
  }

  template <typename scalar_type, typename index_type>
  int Injection<scalar_type, index_type>::allocate()
  {
    if (!allocated_)
    {
      this->allocateVectors(size_);
    }
    tag_.resize(1);
    variable_indices_ = {M};
    residual_indices_ = {M};

    if (auto output = ports_.out.template get<InjectionSignalOutputs::m>())
    {
      output.link(&y_.getData()[M], &this->getVariableIndex(M));
    }
    allocated_ = true;
    return 0;
  }

  template <typename scalar_type, typename index_type>
  Model::ConfigurationChecks Injection<scalar_type, index_type>::verify() const
  {
    Model::ConfigurationChecks checks("Injection");
    checks.check(ports_.in[InjectionSignalInputs::m_inj].linked(), "m_inj requires a linked source");
    return checks;
  }

  template <typename scalar_type, typename index_type>
  int Injection<scalar_type, index_type>::initialize()
  {
    y_.getData()[M]  = deliveryFraction() * ports_.in[InjectionSignalInputs::m_inj].readSignal();
    yp_.getData()[M] = 0.0;
    y_.setDataUpdated();
    yp_.setDataUpdated();

    if constexpr (std::is_same_v<ScalarT, DependencyTracking::Variable>)
    {
      this->initializeDependencyTrackingVariableNumbers();
    }
    return 0;
  }

  template <typename scalar_type, typename index_type>
  int Injection<scalar_type, index_type>::tagDifferentiable()
  {
    tag_[M] = false;
    return 0;
  }

  template <typename scalar_type, typename index_type>
  int Injection<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
  {
    abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
    return 0;
  }

  template <typename scalar_type, typename index_type>
  scalar_type Injection<scalar_type, index_type>::deliveryFraction() const
  {
    if (Preg_ == 0)
    {
      return ScalarT{1.0};
    }
    const ScalarT p       = node_.pressure();
    const RealT   limited = p < Preg_ ? ONE<RealT> : ZERO<RealT>;
    return ONE<RealT> - limited + limited * p / Preg_;
  }

  template <typename scalar_type, typename index_type>
  int Injection<scalar_type, index_type>::evaluateResidual()
  {
    const ScalarT m_inj = ports_.in[InjectionSignalInputs::m_inj].readSignal();
    f_.getData()[M]     = -y_.getData()[M] + deliveryFraction() * m_inj;
    f_.setDataUpdated();
    return 0;
  }

  template <typename scalar_type, typename index_type>
  const Model::VariableMonitorBase* Injection<scalar_type, index_type>::getMonitor() const
  {
    return monitor_.get();
  }

  template <typename scalar_type, typename index_type>
  Injection<scalar_type, index_type>::~Injection() = default;
} // namespace GridKit::Gas
