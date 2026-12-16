#pragma once

#include <memory>

#include <GridKit/Model/Gas/Junction/JunctionData.hpp>
#include <GridKit/Model/Gas/Node.hpp>

namespace GridKit::Gas
{
  template <typename ScalarT, typename IdxT>
  class Junction final : public Node<ScalarT, IdxT>
  {
    using Base       = Node<ScalarT, IdxT>;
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
