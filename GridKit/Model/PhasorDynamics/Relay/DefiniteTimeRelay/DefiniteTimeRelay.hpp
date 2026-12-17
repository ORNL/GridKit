/**
 * @file DefiniteTimeRelay.hpp
 * @brief Definite-time relay with optional lockout.
 */
#pragma once

#include <array>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Relay/DefiniteTimeRelay/DefiniteTimeRelayData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Relay
    {
      enum class DefiniteTimeRelayInternalVariables : size_t
      {
        X, ///< \f$x\f$ Normalized travel
        S, ///< \f$s\f$ Trip command
      };

      template <typename scalar_type, typename index_type>
      class DefiniteTimeRelay : public Component<scalar_type, index_type>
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
        using Component<scalar_type, index_type>::y_;
        using Component<scalar_type, index_type>::yp_;

        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = DefiniteTimeRelayData<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<DefiniteTimeRelay, DefiniteTimeRelayData>;

      public:
        explicit DefiniteTimeRelay(const ModelDataT& data);
        ~DefiniteTimeRelay() override;

        int setGridKitComponentID(IdxT component_id) override final;
        int allocate() override final;
        int initialize() override final;
        int tagDifferentiable() override final;
        int setAbsoluteTolerance(RealT rel_tol) override final;
        int evaluateResidual() override final;
        int evaluateJacobian() override final;

        Model::ConfigurationChecks verify() const override final;

        SignalPortsT& getPorts()
        {
          return ports_;
        }

        const Model::VariableMonitorBase* getMonitor() const override;

        [[gnu::always_inline]] inline int evaluateInternalResidual(
            const ScalarT* y, const ScalarT* yp, const ScalarT* wb, const ScalarT* ws, ScalarT* f);

      private:
        static constexpr size_t X          = static_cast<size_t>(DefiniteTimeRelayInternalVariables::X);
        static constexpr size_t S          = static_cast<size_t>(DefiniteTimeRelayInternalVariables::S);
        static constexpr size_t MR         = static_cast<size_t>(DefiniteTimeRelaySignalInputs::mr);
        static constexpr size_t MI         = static_cast<size_t>(DefiniteTimeRelaySignalInputs::mi);
        static constexpr size_t NUM_STATES = Utilities::enum_size<DefiniteTimeRelayInternalVariables>();
        static constexpr size_t NUM_INPUTS = Utilities::enum_size<DefiniteTimeRelaySignalInputs>();

        void                            initializeParameters(const ModelDataT& data);
        void                            initializeMonitor();
        std::array<ScalarT, NUM_INPUTS> measurements() const;

        RealT Mpickup_;
        RealT Mref_;
        RealT Ttrip_;
        RealT Tr_;
        RealT Ts_;
        RealT s_lock_;

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Relay
  } // namespace PhasorDynamics
} // namespace GridKit
