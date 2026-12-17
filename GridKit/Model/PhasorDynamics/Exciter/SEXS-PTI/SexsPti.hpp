/**
 * @file SexsPti.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the SEXS-PTI exciter model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/SEXS-PTI/SexsPtiData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `SexsPti`.
      enum class SexsPtiInternalVariables : size_t
      {
        XLL, ///< Input lead-lag state
        EFD, ///< Exciter field voltage output
        VTR, ///< Terminal voltage error signal
      };

      /// External variables of a `SexsPti`.
      enum class SexsPtiExternalVariables : size_t
      {
        VREF, ///< Voltage reference
        VS,   ///< Stabilizer output signal
        VUEL, ///< Under-excitation limiter signal
        VOEL, ///< Over-excitation limiter signal
      };

      template <typename scalar_type, typename index_type>
      class SexsPti : public Component<scalar_type, index_type>
      {
        using Component<scalar_type, index_type>::gridkit_component_id_;
        using Component<scalar_type, index_type>::alpha_;
        using Component<scalar_type, index_type>::f_;
        using Component<scalar_type, index_type>::nnz_;
        using Component<scalar_type, index_type>::size_;
        using Component<scalar_type, index_type>::tag_;
        using Component<scalar_type, index_type>::abs_tol_;
        using Component<scalar_type, index_type>::time_;
        using Component<scalar_type, index_type>::y_;
        using Component<scalar_type, index_type>::yp_;
        using Component<scalar_type, index_type>::wb_;
        using Component<scalar_type, index_type>::ws_;
        using Component<scalar_type, index_type>::ws_indices_;
        using Component<scalar_type, index_type>::J_rows_buffer_;
        using Component<scalar_type, index_type>::J_cols_buffer_;
        using Component<scalar_type, index_type>::J_vals_buffer_;
        using Component<scalar_type, index_type>::variable_indices_;
        using Component<scalar_type, index_type>::residual_indices_;
        using Component<scalar_type, index_type>::allocated_;

      private:
        using ScalarT        = scalar_type;
        using IdxT           = index_type;
        using RealT          = typename Component<ScalarT, IdxT>::RealT;
        using BusT           = BusBase<ScalarT, IdxT>;
        using ModelDataT     = SexsPtiData<RealT, IdxT>;
        using SignalNodeSetT = SignalNodeSet<ScalarT, IdxT>;
        using SignalPortsT   = SignalPorts<ScalarT, ModelDataT>;
        using MonitorT       = Model::VariableMonitor<SexsPti, SexsPtiData>;

      public:
        explicit SexsPti(const ModelDataT& data);

        BusPorts<ScalarT, IdxT, ModelDataT>& getBusPorts()
        {
          return bus_ports_;
        }

        const BusPorts<ScalarT, IdxT, ModelDataT>& getBusPorts() const
        {
          return bus_ports_;
        }

        ~SexsPti();

        int  setGridKitComponentID(IdxT) override final;
        int  allocate() override final;
        void setInitialValues(const ModelDataT& data);
        int  initialize() override final;

        template <class State>
        void steadyState(State& state) const;

        int tagDifferentiable() override final;
        int setAbsoluteTolerance(RealT rel_tol) override final;
        int evaluateResidual() override final;
        int evaluateJacobian() override final;

        Model::ConfigurationChecks verify() const override final;
        int                        setSignalIndices() override final;

        SignalPortsT& getPorts()
        {
          return ports_;
        }

        const Model::VariableMonitorBase* getMonitor() const override;

        __attribute__((always_inline)) inline int evaluateInternalResidual(
            const ScalarT*, const ScalarT*, const ScalarT*, const ScalarT*, ScalarT*);

      private:
        BusPorts<ScalarT, IdxT, ModelDataT> bus_ports_;

        RealT Ta_{0};
        RealT Tb_{0};
        RealT Te_{0};
        RealT K_{0};
        RealT Efdmax_{0};
        RealT Efdmin_{0};

        SignalPortsT ports_;

        std::unique_ptr<MonitorT> monitor_;

        void initModelParams(const ModelDataT& data);
        void initializeMonitor();

        // Runtime masks keep the limiter terms distinct in Enzyme's sparse Jacobian.
        RealT uel_on_{};
        RealT oel_on_{};

        // Boundary values on system base
        RealT efd_{};
        RealT vs_{};
        RealT vuel_{};
        RealT voel_{};
        RealT vref_{};
      };

    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
