#pragma once

#include <memory>

#include <GridKit/Model/Gas/Compressor/CompressorData.hpp>
#include <GridKit/Model/Gas/PressureNode.hpp>

namespace GridKit::Gas
{
  template <typename ScalarT, typename IdxT>
  class Compressor final : public PressureNode<ScalarT, IdxT>
  {
    using Base       = PressureNode<ScalarT, IdxT>;
    using RealT      = typename Base::RealT;
    using ModelDataT = CompressorData<RealT, IdxT>;
    using MonitorT   = Model::VariableMonitor<Compressor, CompressorData>;
    using Node       = PressureNode<ScalarT, IdxT>;

  public:
    explicit Compressor(const ModelDataT& data);
    ~Compressor() override;

    auto& getPressurePorts()
    {
      return pressure_ports_;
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
    PhasorDynamics::BusPorts<ScalarT, ModelDataT, Node> pressure_ports_;
    Node*                                               suction() const override;

    PhasorDynamics::SignalPorts<ScalarT, ModelDataT> ports_;
    std::unique_ptr<MonitorT>                        monitor_;
  };
} // namespace GridKit::Gas
