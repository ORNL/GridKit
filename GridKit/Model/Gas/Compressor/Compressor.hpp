#pragma once

#include <memory>

#include <GridKit/Model/Gas/Compressor/CompressorData.hpp>
#include <GridKit/Model/Gas/Node.hpp>

namespace GridKit::Gas
{
  template <typename ScalarT, typename IdxT>
  class Compressor final : public Node<ScalarT, IdxT>
  {
    using Base       = Node<ScalarT, IdxT>;
    using RealT      = typename Base::RealT;
    using ModelDataT = CompressorData<RealT, IdxT>;
    using MonitorT   = Model::VariableMonitor<Compressor, CompressorData>;
    using NodeT      = Node<ScalarT, IdxT>;
    using NodePortsT = PhasorDynamics::BusPorts<ScalarT, ModelDataT, NodeT>;

  public:
    explicit Compressor(const ModelDataT& data);
    ~Compressor() override;

    NodePortsT& getNodePorts()
    {
      return node_ports_;
    }

    auto& getPorts()
    {
      return ports_;
    }

    ScalarT pressureRate() const override
    {
      return this->ratio_ * suction()->pressureRate();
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
    NodeT*     suction() const override;

    PhasorDynamics::SignalPorts<ScalarT, ModelDataT> ports_;
    std::unique_ptr<MonitorT>                        monitor_;
  };
} // namespace GridKit::Gas
