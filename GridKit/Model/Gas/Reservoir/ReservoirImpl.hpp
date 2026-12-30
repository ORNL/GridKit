#pragma once

#include <stdexcept>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/Gas/Reservoir/Reservoir.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>

namespace GridKit::Gas
{
  /// Construct a reservoir at the pressure supplied in the operating point.
  template <typename scalar_type, typename index_type>
  Reservoir<scalar_type, index_type>::Reservoir(const ModelDataT& data)
    : monitor_(std::make_unique<MonitorT>(data))
  {
    initializeParameters(data);
    initializeMonitor();
  }

  template <typename scalar_type, typename index_type>
  void Reservoir<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
  {
    const Model::InitialValueReader reader(data, "Reservoir");
    const auto                      p = reader.readReal(ReservoirInitialValues::p);
    if (!p)
    {
      throw std::invalid_argument("Reservoir: initial value 'p' is required");
    }
    p_ = *p;
  }

  template <typename scalar_type, typename index_type>
  void Reservoir<scalar_type, index_type>::initializeMonitor()
  {
    using VariableT = typename ModelDataT::MonitorableVariables;
    monitor_->set(VariableT::p, [this]
                  { return pressure(); });
    monitor_->set(VariableT::m, [this]
                  { return -this->netFlow(); });
  }

  /// Link the optional pressure output to the prescribed value and invalid index.
  template <typename scalar_type, typename index_type>
  int Reservoir<scalar_type, index_type>::allocate()
  {
    if (auto output = ports_.out.template get<ReservoirSignalOutputs::p>())
    {
      output.link(&p_, &p_index_);
    }
    this->allocated_ = true;
    return 0;
  }

  template <typename scalar_type, typename index_type>
  Model::ConfigurationChecks Reservoir<scalar_type, index_type>::verify() const
  {
    Model::ConfigurationChecks checks("Reservoir");
    checks.check(p_ > 0, "pressure must be positive");
    return checks;
  }

  template <typename scalar_type, typename index_type>
  int Reservoir<scalar_type, index_type>::initialize()
  {
    return 0;
  }

  template <typename scalar_type, typename index_type>
  int Reservoir<scalar_type, index_type>::tagDifferentiable()
  {
    return 0;
  }

  template <typename scalar_type, typename index_type>
  int Reservoir<scalar_type, index_type>::setAbsoluteTolerance(RealT)
  {
    return 0;
  }

  template <typename scalar_type, typename index_type>
  int Reservoir<scalar_type, index_type>::evaluateResidual()
  {
    return 0;
  }

  /// Construct the empty Jacobian of the prescribed pressure boundary.
  template <typename scalar_type, typename index_type>
  int Reservoir<scalar_type, index_type>::evaluateJacobian()
  {
    return this->constructCoo();
  }

  template <typename scalar_type, typename index_type>
  const Model::VariableMonitorBase* Reservoir<scalar_type, index_type>::getMonitor() const
  {
    return monitor_.get();
  }

  template <typename scalar_type, typename index_type>
  Reservoir<scalar_type, index_type>::~Reservoir() = default;
} // namespace GridKit::Gas
