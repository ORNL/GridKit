#pragma once

#include <memory>

#include <GridKit/Model/Gas/Node.hpp>
#include <GridKit/Model/Gas/Pipe/PipeData.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/VariableMonitor.hpp>
#include <GridKit/Utilities/EnumMap.hpp>

namespace GridKit::Gas
{
  /// Segment flow and right-end pressure, followed by the neighboring values.
  enum class PipeSegmentVariables : size_t
  {
    M1,
    P2,
    P1,
    M2
  };

  template <typename scalar_type, typename index_type>
  class Pipe final : public PhasorDynamics::Component<scalar_type, index_type>
  {
    using ScalarT    = scalar_type;
    using IdxT       = index_type;
    using ComponentT = PhasorDynamics::Component<ScalarT, IdxT>;
    using RealT      = typename ComponentT::RealT;
    using ModelDataT = PipeData<RealT, IdxT>;
    using MonitorT   = Model::VariableMonitor<Pipe, PipeData>;
    using NodeT      = Node<ScalarT, IdxT>;

    using ComponentT::abs_tol_;
    using ComponentT::allocated_;
    using ComponentT::alpha_;
    using ComponentT::f_;
    using ComponentT::gridkit_component_id_;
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

    static constexpr size_t M1 = static_cast<size_t>(PipeSegmentVariables::M1);
    static constexpr size_t P2 = static_cast<size_t>(PipeSegmentVariables::P2);
    static constexpr size_t P1 = static_cast<size_t>(PipeSegmentVariables::P1);
    static constexpr size_t M2 = static_cast<size_t>(PipeSegmentVariables::M2);

  public:
    Pipe(RealT pressure_base, RealT mass_flow_base, const ModelDataT& data);
    ~Pipe() override;

    void connect(PipeNodes end, NodeT& node);

    int setGridKitComponentID(IdxT component_id) override;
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
    void initializeParameters(RealT pressure_base, const ModelDataT& data);
    void initializeMonitor();

    RealT initialMassFlow() const;

    IdxT localMassFlowIndex(IdxT k) const;

    IdxT massFlowIndex(IdxT k);

    ScalarT massFlow(IdxT k) const;

    typename NodeT::Flow nodeFlow(PipeNodes end) const;

    ScalarT outflow(PipeNodes end) const;

    ScalarT pressure(IdxT j) const;

    IdxT pressureIndex(IdxT j);

    size_t segmentVariables(IdxT k, ScalarT* y, ScalarT* yp) const;

    template <typename T>
    T meanDensity(T left, T right) const;

    ScalarT density(ScalarT p) const;

    ScalarT densitySlope(ScalarT p) const;

    RealT potential(RealT p) const;

    ScalarT linepack() const;

    RealT                                 mass_flow_base_;
    IdxT                                  segments_;
    RealT                                 b1_, beta_, Tp_, Tm_, Kf_;
    RealT                                 m_{};
    Utilities::EnumMap<PipeNodes, NodeT*> nodes_;
    std::unique_ptr<MonitorT>             monitor_;
  };
} // namespace GridKit::Gas
