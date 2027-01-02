/**
 * @file Bus.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT bus.
 */

#pragma once

#include <cstddef>
#include <format>
#include <memory>
#include <stdexcept>

#include <GridKit/Model/EMT/Bus/BusData.hpp>
#include <GridKit/Model/EMT/BusBase.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Polyphase bus with one current balance per phase
    template <typename scalar_type, typename index_type>
    class Bus final : public BusBase<scalar_type, index_type>
    {
      using BusBase<scalar_type, index_type>::size_;
      using BusBase<scalar_type, index_type>::y_;
      using BusBase<scalar_type, index_type>::f_;
      using BusBase<scalar_type, index_type>::abs_tol_;

      using ScalarT    = scalar_type;
      using IdxT       = index_type;
      using RealT      = typename Model::Evaluator<ScalarT, IdxT>::RealT;
      using ModelDataT = BusData<RealT, IdxT>;
      using MonitorT   = Model::VariableMonitor<Bus, BusData>;

    public:
      explicit Bus(const ModelDataT& data);
      ~Bus() override;

      Model::ConfigurationChecks verify() const override;

      int initialize() override;
      int setAbsoluteTolerance(RealT rel_tol) override;

      /// Zero the current balance, to which the devices at the bus add
      int evaluateResidual() override
      {
        return f_.setToZero();
      }

      /// All derivatives of this balance come from device injections.
      IdxT nnz() override
      {
        return 0;
      }

      int evaluateJacobian() override
      {
        return 0;
      }

      IdxT busID() const override
      {
        return bus_id_;
      }

      /// Base voltage [V]
      RealT baseVoltage() const override
      {
        return KILO<RealT> * base_voltage_kv_;
      }

      const InitialValue<RealT>& initialVoltage() const override
      {
        return v_;
      }

      void setInitialValues(const BusState<RealT>& state) override
      {
        if (state.v.values.size() != num_phases_)
        {
          throw std::invalid_argument(std::format("Bus_{}: expected one voltage per phase", bus_id_));
        }
        v_ = state.v;
      }

      const Model::VariableMonitorBase* getMonitor() const override;

    private:
      void initializeParameters(const ModelDataT& data);
      void initializeMonitor();

      IdxT  bus_id_{0};
      IdxT  num_phases_{0};                ///< Number of phases, typically three
      RealT base_voltage_kv_{ZERO<RealT>}; ///< Base voltage [kV]

      InitialValue<RealT> v_;

      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace EMT
} // namespace GridKit
