/**
 * @file TapController.hpp
 * @brief Declaration of the continuous transformer tap controller.
 */

#pragma once

#include <cstddef>
#include <memory>
#include <optional>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/TapController/TapControllerData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    class SteadyStateLayout;

    namespace Controller
    {
      enum class TapControllerInternalVariables : size_t
      {
        TAP
      };
      enum class TapControllerSteadyStateEquations : size_t
      {
        REGULATION
      };

      template <typename scalar_type, typename index_type>
      class TapController : public Component<scalar_type, index_type>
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
        using Component<scalar_type, index_type>::wb_;
        using Component<scalar_type, index_type>::y_;
        using Component<scalar_type, index_type>::yp_;

      private:
        using ScalarT            = scalar_type;
        using IdxT               = index_type;
        using RealT              = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT         = TapControllerData<RealT, IdxT>;
        using SignalPortsT       = SignalPorts<ScalarT, ModelDataT>;
        using MonitorT           = Model::VariableMonitor<TapController, TapControllerData>;
        using InternalVariablesT = TapControllerInternalVariables;

      public:
        __attribute__((always_inline)) inline int evaluateSteadyStateResidual(
            const ScalarT*, const ScalarT*, const ScalarT*, const ScalarT*, ScalarT*);

        explicit TapController(const ModelDataT& data);
        ~TapController();

        int  setGridKitComponentID(IdxT component_id) override final;
        int  allocate() override final;
        int  initialize() override final;
        void setInitialValues(const ModelDataT& data);
        int  tagDifferentiable() override final;
        int  setAbsoluteTolerance(RealT rel_tol) override final;
        int  evaluateResidual() override final;
        int  evaluateJacobian() override final;

        Model::ConfigurationChecks verify() const override final;
        Model::ConfigurationChecks verifyParameters() const;

        /// Operating-point guess read from the controller state entry.
        RealT tap() const
        {
          return tap_;
        }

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

        [[gnu::always_inline]] inline int evaluateInternalResidual(
            const ScalarT* y,
            const ScalarT* yp,
            const ScalarT* wb,
            const ScalarT* ws,
            ScalarT*       f);

      private:
        [[gnu::always_inline]] inline ScalarT tapDisplacement(ScalarT tap, ScalarT vr, ScalarT vi) const;
        BusPorts<ScalarT, IdxT, ModelDataT>   bus_ports_;
        RealT                                 Vref_, Tapmin_, Tapmax_, Dir_, K_, T_, tap_;
        std::optional<RealT>                  Rmax_;

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Controller

    void bindSteadyState(SteadyStateLayout& layout, Controller::TapController<double, size_t>& model, const Controller::TapControllerData<double, size_t>& data);

  } // namespace PhasorDynamics
} // namespace GridKit
