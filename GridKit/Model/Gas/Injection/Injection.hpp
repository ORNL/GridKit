#pragma once

#include <array>
#include <memory>

#include <GridKit/Model/Gas/Injection/InjectionData.hpp>
#include <GridKit/Model/Gas/Node.hpp>

namespace GridKit::Gas
{
  template <typename ScalarT, typename IdxT>
  class Injection final : public GasComponent<ScalarT, IdxT>
  {
    using Base       = GasComponent<ScalarT, IdxT>;
    using RealT      = typename Base::RealT;
    using ModelDataT = InjectionData<RealT, IdxT>;
    using MonitorT   = Model::VariableMonitor<Injection, InjectionData>;
    using NodeT      = Node<ScalarT, IdxT>;
    using NodePortsT = PhasorDynamics::BusPorts<ScalarT, ModelDataT, NodeT>;

  public:
    explicit Injection(const ModelDataT& data);
    ~Injection() override;

    NodePortsT& getNodePorts()
    {
      return node_ports_;
    }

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
    NodePortsT node_ports_;

    std::array<ScalarT, 2> inputs() const;

    // x = [node pressure, requested mass flow].
    static ScalarT delivery(const Injection* model, const ScalarT* x);

    RealT                                            Preg_;
    PhasorDynamics::SignalPorts<ScalarT, ModelDataT> ports_;
    std::unique_ptr<MonitorT>                        monitor_;
  };
} // namespace GridKit::Gas
