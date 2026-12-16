#pragma once

#include <memory>

#include <GridKit/Model/Gas/Node.hpp>
#include <GridKit/Model/Gas/TradingHub/TradingHubData.hpp>

namespace GridKit::Gas
{
  template <typename ScalarT, typename IdxT>
  class TradingHub final : public Node<ScalarT, IdxT>
  {
    using Base       = Node<ScalarT, IdxT>;
    using RealT      = typename Base::RealT;
    using ModelDataT = TradingHubData<RealT, IdxT>;
    using MonitorT   = Model::VariableMonitor<TradingHub, TradingHubData>;

  public:
    explicit TradingHub(const ModelDataT& data);
    ~TradingHub() override;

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
