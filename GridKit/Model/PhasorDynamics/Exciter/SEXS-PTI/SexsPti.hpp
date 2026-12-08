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
    class SteadyStateLayout;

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

      enum class SexsPtiSteadyStateEquations : size_t
      {
        REFERENCE,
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
        __attribute__((always_inline)) inline int evaluateSteadyStateResidual(
            const ScalarT*, const ScalarT*, const ScalarT*, const ScalarT*, ScalarT*);
        bool validSteadyState(const ScalarT*, const ScalarT*, const ScalarT*) const;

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
        int  initialize() override final;
        void setInitialValues(const ModelDataT& data);
        int  tagDifferentiable() override final;
        int  setAbsoluteTolerance(RealT rel_tol) override final;
        int  evaluateResidual() override final;
        int  evaluateJacobian() override final;

        Model::ConfigurationChecks verify() const override final;
        Model::ConfigurationChecks verifyParameters() const;

        ScalarT referenceVoltage(ScalarT Ec, ScalarT efd, ScalarT vs, ScalarT vuel, ScalarT voel) const
        {
          return Ec + efd / K_ - vs - vuel - voel;
        }

        bool validFieldVoltage(RealT efd) const
        {
          return efd >= Efdmin_ && efd <= Efdmax_;
        }

        int setSignalIndices() override final;

        SignalPortsT& getPorts()
        {
          return ports_;
        }

        const Model::VariableMonitorBase* getMonitor() const override;

        __attribute__((always_inline)) inline int evaluateInternalResidual(
            const ScalarT*, const ScalarT*, const ScalarT*, const ScalarT*, ScalarT*);

      private:
        RealT efd_{};
        BusPorts<ScalarT, IdxT, ModelDataT> bus_ports_;

        RealT Ta_{0};
        RealT Tb_{0};
        RealT Te_{0};
        RealT K_{0};
        RealT Efdmax_{0};
        RealT Efdmin_{0};

        // Runtime connection masks keep the summing junction Enzyme sparse-solvable
        RealT uel_on_{0};
        RealT oel_on_{0};

        ScalarT vref_set_{0};
        RealT   vs_{};
        RealT   vuel_{};
        RealT   voel_{};

        SignalPortsT ports_;

        std::unique_ptr<MonitorT> monitor_;

        void initModelParams(const ModelDataT& data);
        void initializeMonitor();
      };

    } // namespace Exciter

    void bindSteadyState(SteadyStateLayout& layout, Exciter::SexsPti<double, size_t>& model, const Exciter::SexsPtiData<double, size_t>& data);

  } // namespace PhasorDynamics
} // namespace GridKit
