/**
 * @file Wtgara.hpp
 * @brief WTGARA computes Type 3 wind turbine mechanical power from blade pitch.
 */
#pragma once

#include <array>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/SignalPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Wind/WTGARA/WtgaraData.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Wind
    {
      enum class WtgaraInternalVariables : size_t
      {
        PMECH, ///< \f$P_\mathrm{m}\f$ Mechanical power [p.u.]
      };

      enum class WtgaraExternalVariables : size_t
      {
        PITCH, ///< \f$\theta\f$ Blade pitch angle [deg]
      };

      /// WTGARA computes Type 3 wind turbine mechanical power from blade pitch.
      template <typename scalar_type, typename index_type>
      class Wtgara : public Component<scalar_type, index_type>
      {
        using Component<scalar_type, index_type>::allocated_;
        using Component<scalar_type, index_type>::size_;
        using Component<scalar_type, index_type>::gridkit_component_id_;
        using Component<scalar_type, index_type>::tag_;
        using Component<scalar_type, index_type>::y_;
        using Component<scalar_type, index_type>::yp_;
        using Component<scalar_type, index_type>::f_;
        using Component<scalar_type, index_type>::abs_tol_;
        using Component<scalar_type, index_type>::variable_indices_;
        using Component<scalar_type, index_type>::residual_indices_;
        using Component<scalar_type, index_type>::ws_;
        using Component<scalar_type, index_type>::ws_indices_;
        using Component<scalar_type, index_type>::J_rows_buffer_;
        using Component<scalar_type, index_type>::J_cols_buffer_;
        using Component<scalar_type, index_type>::J_vals_buffer_;
        using Component<scalar_type, index_type>::nnz_;
        using Component<scalar_type, index_type>::alpha_;
        using Component<scalar_type, index_type>::va_system_base_;
        using Component<scalar_type, index_type>::va_component_base_;

        using ScalarT            = scalar_type;
        using IdxT               = index_type;
        using RealT              = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT         = WtgaraData<RealT, IdxT>;
        using SignalPortsT       = SignalPorts<ScalarT, ModelDataT>;
        using MonitorT           = Model::VariableMonitor<Wtgara, WtgaraData>;
        using InternalVariablesT = WtgaraInternalVariables;
        using ExternalVariablesT = WtgaraExternalVariables;

      public:
        explicit Wtgara(const ModelDataT& data);
        ~Wtgara() override;
        int                        setGridKitComponentID(IdxT component_id) override final;
        int                        allocate() override final;
        int                        initialize() override final;
        int                        tagDifferentiable() override final;
        int                        setAbsoluteTolerance(RealT rel_tol) override final;
        int                        evaluateResidual() override final;
        int                        evaluateJacobian() override final;
        Model::ConfigurationChecks verify() const override final;
        int                        setSignalIndices() override final;

        SignalPortsT& getPorts()
        {
          return ports_;
        }

        const Model::VariableMonitorBase* getMonitor() const override;
        [[gnu::always_inline]] inline int evaluateInternalResidual(const ScalarT* y, [[maybe_unused]] const ScalarT* yp, [[maybe_unused]] const ScalarT* wb, const ScalarT* ws, ScalarT* f);

      private:
        void                      initializeParameters(const ModelDataT& data);
        void                      initializeMonitor();
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;

        RealT mva_{};
        RealT Ka_{0.007};

        RealT theta_ref_{};
        RealT pmech_ref_{};

        // Supplied operating point
        RealT pitch_{};
        RealT pmech_{};
      };
    } // namespace Wind
  } // namespace PhasorDynamics
} // namespace GridKit
