#pragma once

#include <memory>

#include <GridKit/Model/Gas/Node.hpp>
#include <GridKit/Model/Gas/Reservoir/ReservoirData.hpp>

namespace GridKit::Gas
{
  template <typename ScalarT, typename IdxT>
  class Reservoir final : public Node<ScalarT, IdxT>
  {
    using Base       = Node<ScalarT, IdxT>;
    using RealT      = typename Base::RealT;
    using ModelDataT = ReservoirData<RealT, IdxT>;
    using MonitorT   = Model::VariableMonitor<Reservoir, ReservoirData>;

  public:
    explicit Reservoir(const ModelDataT& data);
    ~Reservoir() override;

    auto& getPorts()
    {
      return ports_;
    }

    ScalarT pressure() const override
    {
      return p_;
    }

    IdxT pressureIndex() override
    {
      return p_index_;
    }

    ScalarT pressureRate() const override
    {
      return ScalarT{0.0};
    }

    int allocate() override;

    Model::ConfigurationChecks verify() const override;

    int initialize() override;

    int tagDifferentiable() override;

    int evaluateResidual() override;

    int evaluateJacobian() override;

    const Model::VariableMonitorBase* getMonitor() const override;

  private:
    ScalarT                                          p_;
    IdxT                                             p_index_{INVALID_INDEX<IdxT>};
    PhasorDynamics::SignalPorts<ScalarT, ModelDataT> ports_;
    std::unique_ptr<MonitorT>                        monitor_;
  };
} // namespace GridKit::Gas
