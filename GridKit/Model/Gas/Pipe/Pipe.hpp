#pragma once

#include <array>
#include <memory>

#include <GridKit/Model/Gas/Node.hpp>
#include <GridKit/Model/Gas/Pipe/PipeData.hpp>

namespace GridKit::Gas
{
  template <typename ScalarT, typename IdxT>
  class Pipe final : public GasComponent<ScalarT, IdxT>
  {
    using Base       = GasComponent<ScalarT, IdxT>;
    using RealT      = typename Base::RealT;
    using ModelDataT = PipeData<RealT, IdxT>;
    using MonitorT   = Model::VariableMonitor<Pipe, PipeData>;
    using NodeT      = Node<ScalarT, IdxT>;
    using NodePortsT = PhasorDynamics::BusPorts<ScalarT, ModelDataT, NodeT>;

  public:
    Pipe(RealT pressure_base, RealT mass_flow_base, const ModelDataT& data);
    ~Pipe() override;

    NodePortsT& getNodePorts()
    {
      return node_ports_;
    }

    Model::ConfigurationChecks verify() const override;

    int allocate() override;
    int initialize() override;

    int tagDifferentiable() override;

    int evaluateResidual() override;

    int evaluateJacobian() override;

    const Model::VariableMonitorBase* getMonitor() const override;

  private:
    NodePortsT node_ports_;

    IdxT flowSlot(IdxT k) const;

    ScalarT massFlow(IdxT k) const;

    ScalarT terminalOutflow(PipeNodes terminal, ScalarT m) const;

    ScalarT pressure(IdxT j) const;

    IdxT pressureIndex(IdxT j);

    std::array<ScalarT, 3> nodeInputs(IdxT j) const;

    std::array<ScalarT, 3> segmentInputs(IdxT k) const;

    template <typename T>
    T meanDensity(T left, T right) const;

    ScalarT density(ScalarT p) const;

    ScalarT densitySlope(ScalarT p) const;

    RealT potential(RealT p) const;

    static ScalarT continuity(const Pipe* pipe, const ScalarT* x);

    static ScalarT momentum(const Pipe* pipe, const ScalarT* x);

    ScalarT linepack() const;

    RealT                     mass_flow_base_;
    IdxT                      segments_;
    RealT                     b1_, beta_, Tp_, Tm_, Kf_;
    std::unique_ptr<MonitorT> monitor_;
  };
} // namespace GridKit::Gas
