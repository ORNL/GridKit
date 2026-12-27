#pragma once

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Relay/InverseTimeRelay/InverseTimeRelayData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Relay
    {
      enum class InverseTimeRelayInternalVariables : size_t
      {
        X,
        S,
      };

      enum class InverseTimeRelayExternalVariables : size_t
      {
        IR,
        II,
      };

      enum class InverseTimeRelayCouplingTerms : size_t
      {
      };

      template <typename scalar_type, typename index_type>
      class InverseTimeRelay : public Component<scalar_type, index_type>
      {
        using Component<scalar_type, index_type>::gridkit_component_id_;
        using Component<scalar_type, index_type>::size_;
        using Component<scalar_type, index_type>::w_size_;
        using Component<scalar_type, index_type>::h_size_;
        using Component<scalar_type, index_type>::nnz_;
        using Component<scalar_type, index_type>::alpha_;
        using Component<scalar_type, index_type>::y_;
        using Component<scalar_type, index_type>::yp_;
        using Component<scalar_type, index_type>::w_;
        using Component<scalar_type, index_type>::f_;
        using Component<scalar_type, index_type>::abs_tol_;
        using Component<scalar_type, index_type>::tag_;
        using Component<scalar_type, index_type>::y_indices_;
        using Component<scalar_type, index_type>::w_indices_;
        using Component<scalar_type, index_type>::f_indices_;
        using Component<scalar_type, index_type>::J_rows_buffer_;
        using Component<scalar_type, index_type>::J_cols_buffer_;
        using Component<scalar_type, index_type>::J_vals_buffer_;

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = InverseTimeRelayData<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<InverseTimeRelay, InverseTimeRelayData>;

        static constexpr auto X = static_cast<size_t>(InverseTimeRelayInternalVariables::X);
        static constexpr auto S = static_cast<size_t>(InverseTimeRelayInternalVariables::S);

        static constexpr auto IR = static_cast<size_t>(InverseTimeRelayExternalVariables::IR);
        static constexpr auto II = static_cast<size_t>(InverseTimeRelayExternalVariables::II);

      public:
        explicit InverseTimeRelay(const ModelDataT& data);
        ~InverseTimeRelay() override;

        int  setGridKitComponentID(IdxT) override final;
        int  allocate() override final;
        int  setSignalIndices() override final;
        int  initialize() override final;
        int  tagDifferentiable() override final;
        int  setAbsoluteTolerance(RealT rel_tol) override final;
        void gather() override final;
        int  evaluateResidual() override final;
        int  evaluateJacobian() override final;

        Model::ConfigurationChecks verify() const override final;

        SignalPortsT& getPorts()
        {
          return ports_;
        }

        const Model::VariableMonitorBase* getMonitor() const override;

        __attribute__((always_inline)) inline int evaluateInternalResidual(
            const ScalarT*, const ScalarT*, const ScalarT*, ScalarT*);

      private:
        RealT Ipickup_{0.0};
        RealT TD_{0.0};
        RealT A_{0.0};
        RealT B_{-1.0};
        RealT exponent_{0.0};
        RealT tr_{0.0};
        RealT Ts_{0.0};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;

        void initializeParameters(const ModelDataT& data);
        void initializeMonitor();
      };

    } // namespace Relay
  } // namespace PhasorDynamics
} // namespace GridKit
