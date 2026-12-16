#pragma once

#include <memory>

#include <GridKit/Model/Gas/Injection/InjectionData.hpp>
#include <GridKit/Model/Gas/Node.hpp>
#include <GridKit/Model/PhasorDynamics/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit::Gas
{
  enum class InjectionInternalVariables : size_t
  {
    M
  };

  template <typename scalar_type, typename index_type>
  class Injection final : public PhasorDynamics::Component<scalar_type, index_type>
  {
    using ScalarT      = scalar_type;
    using IdxT         = index_type;
    using NodeT        = Node<ScalarT, IdxT>;
    using ComponentT   = PhasorDynamics::Component<ScalarT, IdxT>;
    using RealT        = typename ScalarTraits<ScalarT>::RealT;
    using ModelDataT   = InjectionData<RealT, IdxT>;
    using SignalPortsT = PhasorDynamics::SignalPorts<ScalarT, ModelDataT>;
    using MonitorT     = Model::VariableMonitor<Injection, InjectionData>;

    using ComponentT::abs_tol_;
    using ComponentT::allocated_;
    using ComponentT::f_;
    using ComponentT::J_cols_buffer_;
    using ComponentT::J_rows_buffer_;
    using ComponentT::J_vals_buffer_;
    using ComponentT::nnz_;
    using ComponentT::residual_indices_;
    using ComponentT::size_;
    using ComponentT::tag_;
    using ComponentT::variable_indices_;
    using ComponentT::y_;
    using ComponentT::yp_;

    static constexpr IdxT M = static_cast<IdxT>(InjectionInternalVariables::M);

  public:
    Injection(NodeT& node, const ModelDataT& data);
    ~Injection() override;

    SignalPortsT& getPorts()
    {
      return ports_;
    }

    int setGridKitComponentID(IdxT component_id) override;
    int allocate() override;
    int initialize() override;
    int tagDifferentiable() override;
    int setAbsoluteTolerance(RealT rel_tol) override;
    int evaluateResidual() override;
    int evaluateJacobian() override;

    Model::ConfigurationChecks        verify() const override;
    const Model::VariableMonitorBase* getMonitor() const override;

  private:
    void    initializeParameters(const ModelDataT& data);
    void    initializeMonitor();
    ScalarT deliveryFraction() const;

    NodeT&                    node_;
    RealT                     Preg_;
    SignalPortsT              ports_;
    std::unique_ptr<MonitorT> monitor_;
  };
} // namespace GridKit::Gas
