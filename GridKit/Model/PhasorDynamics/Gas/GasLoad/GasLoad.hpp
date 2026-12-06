/**
 * @file GasLoad.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the gas load model.
 */
#pragma once

#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Gas/GasBusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Gas/GasLoad/GasLoadData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Gas
    {
      /// Turbine fuel withdrawal with an optional terminal-pressure output.
      template <typename scalar_type, typename index_type>
      class GasLoad : public Component<scalar_type, index_type>
      {
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using GasBusT      = GasBusBase<ScalarT, IdxT>;
        using ModelDataT   = GasLoadData<RealT, IdxT>;
        using MonitorT     = Model::VariableMonitor<GasLoad, GasLoadData>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;

      public:
        GasLoad(GasBusT* bus, const ModelDataT& data);
        ~GasLoad();

        int  setGridKitComponentID(IdxT component_id) override final;
        IdxT size() override final;
        int  allocate() override final;
        int  initialize() override final;
        int  tagDifferentiable() override final;
        int  setAbsoluteTolerance(RealT rel_tol) override final;
        int  setSignalIndices() override final;
        int  evaluateResidual() override final;
        int  evaluateJacobian() override final;

        Model::ConfigurationChecks verify() const override final;

        const Model::VariableMonitorBase* getMonitor() const override;

        SignalPortsT& getPorts()
        {
          return ports_;
        }

      private:
        const SignalIn<ScalarT, IdxT>& withdrawalInput() const;
        ScalarT                        terminalFlow(const ScalarT& input) const;

        GasBusT*                  bus_;
        SignalPortsT              ports_;
        RealT                     H_{ZERO<RealT>};   ///< Turbine heat rate [MMBtu/MWh]
        RealT                     k_f_{ZERO<RealT>}; ///< Fuel mass per unit of shaft work [kg/MJ]
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Gas
  } // namespace PhasorDynamics
} // namespace GridKit
