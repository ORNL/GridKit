#pragma once

#include <memory>

#include <GridKit/Model/Gas/Node.hpp>
#include <GridKit/Model/Gas/Reservoir/ReservoirData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit::Gas
{
  /// Prescribed pressure boundary with no solver unknowns.
  template <typename scalar_type, typename index_type>
  class Reservoir final : public Node<scalar_type, index_type>
  {
  private:
    using ScalarT      = scalar_type;
    using IdxT         = index_type;
    using RealT        = typename ScalarTraits<ScalarT>::RealT;
    using ModelDataT   = ReservoirData<RealT, IdxT>;
    using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
    using MonitorT     = Model::VariableMonitor<Reservoir, ReservoirData>;

  public:
    explicit Reservoir(const ModelDataT& data);
    ~Reservoir() override;

    SignalPortsT& getPorts()
    {
      return ports_;
    }

    RealT initialPressure() const override
    {
      return static_cast<RealT>(p_);
    }

    ScalarT pressure() const override
    {
      return p_;
    }

    IdxT pressureIndex() const override
    {
      return p_index_;
    }

    ScalarT pressureRate() const override
    {
      return ScalarT{0.0};
    }

    int allocate() override;
    int initialize() override;
    int tagDifferentiable() override;
    int setAbsoluteTolerance(RealT) override;
    int evaluateResidual() override;
    int evaluateJacobian() override;

    Model::ConfigurationChecks        verify() const override;
    const Model::VariableMonitorBase* getMonitor() const override;

  private:
    void initializeParameters(const ModelDataT& data);
    void initializeMonitor();

    ScalarT                   p_;
    IdxT                      p_index_{INVALID_INDEX<IdxT>};
    SignalPortsT              ports_;
    std::unique_ptr<MonitorT> monitor_;
  };
} // namespace GridKit::Gas
