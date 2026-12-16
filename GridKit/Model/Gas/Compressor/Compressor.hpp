#pragma once

#include <memory>

#include <GridKit/Model/Gas/Compressor/CompressorData.hpp>
#include <GridKit/Model/Gas/Node.hpp>
#include <GridKit/Model/PhasorDynamics/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit::Gas
{
  enum class CompressorInternalVariables : size_t
  {
    P
  };

  template <typename scalar_type, typename index_type>
  class Compressor final : public Node<scalar_type, index_type>
  {
    using ScalarT      = scalar_type;
    using IdxT         = index_type;
    using NodeT        = Node<ScalarT, IdxT>;
    using RealT        = typename ScalarTraits<ScalarT>::RealT;
    using ModelDataT   = CompressorData<RealT, IdxT>;
    using SignalPortsT = PhasorDynamics::SignalPorts<ScalarT, ModelDataT>;
    using MonitorT     = Model::VariableMonitor<Compressor, CompressorData>;

    using NodeT::abs_tol_;
    using NodeT::allocated_;
    using NodeT::f_;
    using NodeT::J_cols_buffer_;
    using NodeT::J_rows_buffer_;
    using NodeT::J_vals_buffer_;
    using NodeT::nnz_;
    using NodeT::residual_indices_;
    using NodeT::size_;
    using NodeT::tag_;
    using NodeT::variable_indices_;
    using NodeT::y_;
    using NodeT::yp_;

    static constexpr IdxT P = static_cast<IdxT>(CompressorInternalVariables::P);

  public:
    Compressor(NodeT& suction, const ModelDataT& data);
    ~Compressor() override;

    SignalPortsT& getPorts()
    {
      return ports_;
    }

    RealT initialPressure() const override
    {
      return ratio_ * suction_.initialPressure();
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
      return ratio_ * suction_.pressureRate();
    }

    int allocate() override;
    int initialize() override;
    int tagDifferentiable() override;
    int setAbsoluteTolerance(RealT rel_tol) override;
    int evaluateResidual() override;
    int evaluateJacobian() override;

    Model::ConfigurationChecks        verify() const override;
    const Model::VariableMonitorBase* getMonitor() const override;

    [[gnu::always_inline]] inline int evaluateInternalResidual(
        const ScalarT* y, const ScalarT* yp, const ScalarT* wb, ScalarT* f) const;

  private:
    void initializeParameters(const ModelDataT& data);
    void initializeMonitor();

    void addFlow(const typename NodeT::Flow& flow, RealT storage_constant, RealT storage_slope) override;

    NodeT&                    suction_;
    RealT                     ratio_;
    SignalPortsT              ports_;
    std::unique_ptr<MonitorT> monitor_;
  };
} // namespace GridKit::Gas
