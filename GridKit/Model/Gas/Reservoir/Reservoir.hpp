#pragma once

#include <memory>

#include <GridKit/Model/Gas/PressureNode.hpp>
#include <GridKit/Model/Gas/Reservoir/ReservoirData.hpp>

namespace GridKit::Gas
{
  template <typename ScalarT, typename IdxT>
  class Reservoir final : public PressureNode<ScalarT, IdxT>
  {
    using Base       = PressureNode<ScalarT, IdxT>;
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

    int allocate() override;

    Model::ConfigurationChecks verify() const override;

    int initialize() override;

    int tagDifferentiable() override;

    int evaluateResidual() override;

    int evaluateJacobian() override;

    const Model::VariableMonitorBase* getMonitor() const override;

  private:
    RealT                                            p_;
    PhasorDynamics::SignalPorts<ScalarT, ModelDataT> ports_;
    std::unique_ptr<MonitorT>                        monitor_;
  };
} // namespace GridKit::Gas
