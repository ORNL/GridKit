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
      class SexsPti final : public Component<scalar_type, index_type>
      {
        using Component<scalar_type, index_type>::gridkit_component_id_;
        using Component<scalar_type, index_type>::f_;
        using Component<scalar_type, index_type>::size_;
        using Component<scalar_type, index_type>::tag_;
        using Component<scalar_type, index_type>::abs_tol_;
        using Component<scalar_type, index_type>::y_;
        using Component<scalar_type, index_type>::yp_;
        using Component<scalar_type, index_type>::wb_;
        using Component<scalar_type, index_type>::p_;
        using Component<scalar_type, index_type>::ws_;
        using Component<scalar_type, index_type>::ws_indices_;
        using Component<scalar_type, index_type>::variable_indices_;
        using Component<scalar_type, index_type>::residual_indices_;
        using Component<scalar_type, index_type>::allocated_;

      public:
        using ComponentT         = Component<scalar_type, index_type>;
        using ScalarT            = scalar_type;
        using IdxT               = index_type;
        using RealT              = typename Component<ScalarT, IdxT>::RealT;
        using BusT               = BusBase<ScalarT, IdxT>;
        using ModelDataT         = SexsPtiData<RealT, IdxT>;
        using SignalNodeSetT     = SignalNodeSet<ScalarT, IdxT>;
        using SignalPortsT       = SignalPorts<ScalarT, ModelDataT>;
        using MonitorT           = Model::VariableMonitor<SexsPti, SexsPtiData>;
        using InternalVariablesT = SexsPtiInternalVariables;
        using DerivedParametersT = Utilities::EmptyEnum;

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

        int setGridKitComponentID(IdxT) override final;
        int allocate() override final;
        int initialize() override final;
        int tagDifferentiable() override final;
        int setAbsoluteTolerance(RealT rel_tol) override final;
        int evaluateResidual() override final;
        int evaluateJacobian() override final;
        int evaluateParameterJacobian() override final;
        int evaluateHessian() override final;

        Model::ConfigurationChecks verify() const override final;
        int                        setSignalIndices() override final;

        SignalPortsT& getPorts()
        {
          return ports_;
        }

        const Model::VariableMonitorBase* getMonitor() const override;

        __attribute__((always_inline)) inline int evaluateInternalResidual(
            const ScalarT* y,
            const ScalarT* yp,
            const ScalarT* wb,
            const ScalarT* ws,
            const ScalarT* p,
            ScalarT*       f) const override final;

      private:
        BusPorts<ScalarT, IdxT, ModelDataT> bus_ports_;

        // Runtime connection masks keep the summing junction Enzyme sparse-solvable
        RealT uel_on_{0};
        RealT oel_on_{0};

        ScalarT vref_set_{0};
        ScalarT vs_set_{0};
        ScalarT vuel_set_{0};
        ScalarT voel_set_{0};

        SignalPortsT ports_;

        std::unique_ptr<MonitorT> monitor_;

        void initModelParams(const ModelDataT& data);
        void initializeMonitor();
      };

    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
