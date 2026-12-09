#pragma once

#include <memory>

#include <GridKit/Model/Gas/Junction/JunctionData.hpp>
#include <GridKit/Model/Gas/PressureNode.hpp>

namespace GridKit::Gas
{
  template <typename ScalarT, typename IdxT>
  class Junction final : public PressureNode<ScalarT, IdxT>
  {
    using Base       = PressureNode<ScalarT, IdxT>;
    using RealT      = typename Base::RealT;
    using ModelDataT = JunctionData<RealT, IdxT>;
    using MonitorT   = Model::VariableMonitor<Junction, JunctionData>;

  public:
    explicit Junction(const ModelDataT& data);
    ~Junction() override;

    auto& getPorts()
    {
      return ports_;
    }

    int allocate() override;

    int setWithdrawal(RealT w);

    Model::ConfigurationChecks verify() const override;

    int     initialize() override;
    int     initializePressureRate();
    ScalarT pressureRate() const override;

    int tagDifferentiable() override;

    int evaluateResidual() override;

    int evaluateJacobian() override;

    const Model::VariableMonitorBase* getMonitor() const override;

  private:
    RealT                                            p_;
    RealT                                            withdrawal_{0};
    PhasorDynamics::SignalPorts<ScalarT, ModelDataT> ports_;
    std::unique_ptr<MonitorT>                        monitor_;
  };
} // namespace GridKit::Gas
