/**
 * @file Bus.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT bus.
 */

#pragma once

#include <cstddef>
#include <string_view>

#include <GridKit/Model/EMT/Bus/BusData.hpp>
#include <GridKit/Model/EMT/Component.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Internal variables of a `Bus`
    enum class BusInternalVariables : size_t
    {
      v, ///< Voltage of each phase [V]
    };

    /// Polyphase bus with one current balance per phase
    template <typename scalar_type, typename index_type>
    class Bus final : public Component<scalar_type, index_type>
    {
      using ComponentT = Component<scalar_type, index_type>;
      using IdxT       = index_type;
      using RealT      = typename ComponentT::RealT;
      using SignalT    = typename ComponentT::SignalT;

    public:
      using ModelDataT            = BusData<RealT, IdxT>;
      using InternalVariablesT    = BusInternalVariables;
      using BusesT                = Utilities::EmptyEnum;
      using SignalInputsT         = Utilities::EmptyEnum;
      using SignalOutputsT        = Utilities::EmptyEnum;
      using MonitorableVariablesT = BusMonitorableVariables;

      static constexpr const auto&      MANIFEST   = BUS_MANIFEST;
      static constexpr std::string_view CLASS_NAME = MANIFEST.class_name;

      explicit Bus(const ModelDataT& data);

      /// Phase `phase` of `bus`, as a bus of one phase that shares its variable
      Bus(const Bus& bus, IdxT phase);

      /// Voltage, for the devices at the bus to read
      SignalT voltage() const
      {
        return this->internalSignal(InternalVariablesT::v);
      }

      /// First residual of the current balance, for the devices at the bus to add to
      IdxT balance() const
      {
        return this->residualIndex(InternalVariablesT::v);
      }

      /// Voltage that the state gives
      const InitialValue<RealT>& initialVoltage() const
      {
        return v_;
      }

      /// Base voltage [V]
      RealT baseVoltage() const
      {
        return KILO<RealT> * base_voltage_kv_;
      }

      Model::ConfigurationChecks verify() const override;
      int                        initialize() override;
      int                        setAbsoluteTolerance(RealT rel_tol) override;

    private:
      void initializeMonitor();
      void setInitialValues(const ModelDataT& data);

      InitialValue<RealT> v_;

      IdxT  num_phases_{0};                ///< Number of phases, typically three
      RealT base_voltage_kv_{ZERO<RealT>}; ///< Base voltage [kV]
    };
  } // namespace EMT
} // namespace GridKit
