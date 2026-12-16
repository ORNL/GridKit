#pragma once

#include <memory>

#include <GridKit/Model/Gas/Junction/JunctionData.hpp>
#include <GridKit/Model/Gas/Node.hpp>
#include <GridKit/Model/PhasorDynamics/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit::Gas
{
  enum class JunctionInternalVariables : size_t
  {
    P
  };

  template <typename scalar_type, typename index_type>
  class Junction : public Node<scalar_type, index_type>
  {
    using ScalarT      = scalar_type;
    using IdxT         = index_type;
    using NodeT        = Node<ScalarT, IdxT>;
    using RealT        = typename ScalarTraits<ScalarT>::RealT;
    using ModelDataT   = JunctionData<RealT, IdxT>;
    using SignalPortsT = PhasorDynamics::SignalPorts<ScalarT, ModelDataT>;
    using MonitorT     = Model::VariableMonitor<Junction, JunctionData>;

    using NodeT::abs_tol_;
    using NodeT::allocated_;
    using NodeT::alpha_;
    using NodeT::f_;
    using NodeT::flows_;
    using NodeT::J_cols_buffer_;
    using NodeT::J_rows_buffer_;
    using NodeT::J_vals_buffer_;
    using NodeT::nnz_;
    using NodeT::residual_indices_;
    using NodeT::size_;
    using NodeT::storage_slope_;
    using NodeT::tag_;
    using NodeT::variable_indices_;
    using NodeT::y_;
    using NodeT::yp_;

    static constexpr IdxT P = static_cast<IdxT>(JunctionInternalVariables::P);

  public:
    explicit Junction(const ModelDataT& data);
    ~Junction() override;

    SignalPortsT& getPorts()
    {
      return ports_;
    }

    RealT initialPressure() const override
    {
      return p_;
    }

    ScalarT pressure() const override
    {
      return y_.getData()[P];
    }

    IdxT pressureIndex() override
    {
      return this->getVariableIndex(P);
    }

    ScalarT pressureRate() const override
    {
      return this->netFlow() / this->storage(pressure());
    }

    void initializePressureRate();

    int allocate() override;
    int initialize() override;
    int tagDifferentiable() override;
    int setAbsoluteTolerance(RealT rel_tol) override;
    int evaluateResidual() override;
    int evaluateJacobian() override;

    Model::ConfigurationChecks        verify() const override;
    const Model::VariableMonitorBase* getMonitor() const override;

  private:
    void initializeParameters(const ModelDataT& data);
    void initializeMonitor();

    RealT                     p_;
    SignalPortsT              ports_;
    std::unique_ptr<MonitorT> monitor_;
  };
} // namespace GridKit::Gas
