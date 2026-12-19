/**
 * @file Pmu.hpp
 * @brief PMU measures absolute bus frequency from the voltage phasor.
 */
#pragma once

#include <cstddef>
#include <memory>
#include <vector>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Measurement/PMU/PmuData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Measurement
    {
      enum class PmuInternalVariables : size_t
      {
        X,    ///< \f$x\f$ Tracked voltage angle [rad]
        FREQ, ///< \f$f\f$ Absolute frequency [p.u.]
      };

      /// PMU measures absolute bus frequency from the voltage phasor.
      template <typename scalar_type, typename index_type>
      class Pmu : public Component<scalar_type, index_type>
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
        using Component<scalar_type, index_type>::wb_;
        using Component<scalar_type, index_type>::J_rows_buffer_;
        using Component<scalar_type, index_type>::J_cols_buffer_;
        using Component<scalar_type, index_type>::J_vals_buffer_;
        using Component<scalar_type, index_type>::nnz_;
        using Component<scalar_type, index_type>::alpha_;
        using Component<scalar_type, index_type>::freq_system_base_;

        using ScalarT            = scalar_type;
        using IdxT               = index_type;
        using RealT              = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT         = PmuData<RealT, IdxT>;
        using SignalPortsT       = SignalPorts<ScalarT, ModelDataT>;
        using MonitorT           = Model::VariableMonitor<Pmu, PmuData>;
        using InternalVariablesT = PmuInternalVariables;

      public:
        explicit Pmu(const ModelDataT& data);
        ~Pmu() override;
        int                        setGridKitComponentID(IdxT component_id) override final;
        int                        allocate() override final;
        int                        initialize() override final;
        int                        tagDifferentiable() override final;
        int                        setAbsoluteTolerance(RealT rel_tol) override final;
        int                        evaluateResidual() override final;
        int                        evaluateJacobian() override final;
        Model::ConfigurationChecks verify() const override final;

        BusPorts<ScalarT, IdxT, ModelDataT>& getBusPorts()
        {
          return bus_ports_;
        }

        const BusPorts<ScalarT, IdxT, ModelDataT>& getBusPorts() const
        {
          return bus_ports_;
        }

        SignalPortsT& getPorts()
        {
          return ports_;
        }

        const Model::VariableMonitorBase* getMonitor() const override;
        template <typename ValueT>
        [[gnu::always_inline]] inline int evaluateInternalResidual(const ValueT* y, const ValueT* yp, const ValueT* wb, [[maybe_unused]] const ValueT* ws, ValueT* f);

      private:
        std::vector<std::vector<size_t>> jacobian_rows_;

        void                                initializeParameters(const ModelDataT& data);
        void                                initializeMonitor();
        BusPorts<ScalarT, IdxT, ModelDataT> bus_ports_;
        SignalPortsT                        ports_;
        std::unique_ptr<MonitorT>           monitor_;

        RealT T_{0.05};

        // Supplied operating point
        RealT freq_{};
      };
    } // namespace Measurement
  } // namespace PhasorDynamics
} // namespace GridKit
