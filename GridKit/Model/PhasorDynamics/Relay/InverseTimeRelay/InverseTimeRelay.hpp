/**
 * @file InverseTimeRelay.hpp
 * @brief Inverse-time relay with lockout.
 */
#pragma once

#include <memory>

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
        X, ///< Normalized relay travel
        S, ///< Trip command
      };

      enum class InverseTimeRelayExternalVariables : size_t
      {
        INPUT_REAL, ///< Real input on system base
        INPUT_IMAG, ///< Imaginary input on system base
      };

      template <typename scalar_type, typename index_type>
      class InverseTimeRelay : public Component<scalar_type, index_type>
      {
        using Component<scalar_type, index_type>::abs_tol_;
        using Component<scalar_type, index_type>::allocated_;
        using Component<scalar_type, index_type>::alpha_;
        using Component<scalar_type, index_type>::f_;
        using Component<scalar_type, index_type>::gridkit_component_id_;
        using Component<scalar_type, index_type>::J_cols_buffer_;
        using Component<scalar_type, index_type>::J_rows_buffer_;
        using Component<scalar_type, index_type>::J_vals_buffer_;
        using Component<scalar_type, index_type>::nnz_;
        using Component<scalar_type, index_type>::residual_indices_;
        using Component<scalar_type, index_type>::size_;
        using Component<scalar_type, index_type>::tag_;
        using Component<scalar_type, index_type>::variable_indices_;
        using Component<scalar_type, index_type>::ws_;
        using Component<scalar_type, index_type>::y_;
        using Component<scalar_type, index_type>::yp_;

      private:
        using ScalarT            = scalar_type;
        using IdxT               = index_type;
        using RealT              = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT         = InverseTimeRelayData<RealT, IdxT>;
        using SignalPortsT       = SignalPorts<ScalarT, ModelDataT>;
        using SignalInputsT      = typename ModelDataT::SignalInputs;
        using SignalOutputsT     = typename ModelDataT::SignalOutputs;
        using InternalVariablesT = InverseTimeRelayInternalVariables;
        using ExternalVariablesT = InverseTimeRelayExternalVariables;
        using MonitorT           = Model::VariableMonitor<InverseTimeRelay, InverseTimeRelayData>;

        static constexpr size_t X = static_cast<size_t>(InternalVariablesT::X);
        static constexpr size_t S = static_cast<size_t>(InternalVariablesT::S);

        static constexpr size_t INPUT_REAL = static_cast<size_t>(ExternalVariablesT::INPUT_REAL);
        static constexpr size_t INPUT_IMAG = static_cast<size_t>(ExternalVariablesT::INPUT_IMAG);

      public:
        explicit InverseTimeRelay(const ModelDataT& data);
        ~InverseTimeRelay();

        int setGridKitComponentID(IdxT component_id) override final;
        int allocate() override final;
        int initializeOutputs() override final;
        int initialize() override final;
        int tagDifferentiable() override final;
        int setAbsoluteTolerance(RealT rel_tol) override final;
        int evaluateResidual() override final;
        int evaluateJacobian() override final;

        Model::ConfigurationChecks        verify() const override final;
        const Model::VariableMonitorBase* getMonitor() const override final;

        SignalPortsT& getPorts()
        {
          return ports_;
        }

        __attribute__((always_inline)) inline int evaluateInternalResidual(
            const ScalarT* y, const ScalarT* yp, const ScalarT* wb, const ScalarT* ws, ScalarT* f);

      private:
        void initializeParameters(const ModelDataT& data);
        void initializeMonitor();

        void readInputs();

        RealT pickup_{};
        RealT TD_{};
        RealT A_{};
        RealT B_{};
        RealT alpha_curve_{};
        RealT tr_{};
        RealT Ts_{};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Relay
  } // namespace PhasorDynamics
} // namespace GridKit
