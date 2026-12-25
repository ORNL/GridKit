/**
 * @file Battery.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT battery.
 */

#pragma once

#include <array>
#include <cstddef>
#include <string_view>

#include <GridKit/Model/EMT/Bus/Bus.hpp>
#include <GridKit/Model/EMT/Component.hpp>
#include <GridKit/Model/EMT/Component/Source/Battery/BatteryData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Internal variables of a `Battery`
    enum class BatteryInternalVariables : size_t
    {
      i, ///< Current out of the positive terminal [A]
    };

    /// Constant voltage behind a resistance between two buses
    template <typename scalar_type, typename index_type>
    class Battery final : public Component<scalar_type, index_type>
    {
      using ComponentT = Component<scalar_type, index_type>;
      using IdxT       = index_type;
      using RealT      = typename ComponentT::RealT;

    public:
      using ModelDataT            = BatteryData<RealT, IdxT>;
      using InternalVariablesT    = BatteryInternalVariables;
      using BusesT                = BatteryBuses;
      using SignalInputsT         = Utilities::EmptyEnum;
      using SignalOutputsT        = Utilities::EmptyEnum;
      using MonitorableVariablesT = BatteryMonitorableVariables;

      static constexpr const auto&      MANIFEST   = BATTERY_MANIFEST;
      static constexpr std::string_view CLASS_NAME = MANIFEST.class_name;

      static constexpr std::array<IdxT, Utilities::enum_size<InternalVariablesT>()> NUM_INTERNAL_VARIABLES{1};
      static constexpr std::array<IdxT, Utilities::enum_size<BusesT>()>             NUM_BUS_VARIABLES{1, 1};
      static constexpr std::array<IdxT, Utilities::enum_size<SignalInputsT>()>      NUM_INPUT_VARIABLES{};

      explicit Battery(const ModelDataT& data);

      Model::ConfigurationChecks verify() const override;
      int                        initialize() override;
      int                        setAbsoluteTolerance(RealT rel_tol) override;

      int evaluateResidual() override;
      int evaluateJacobian() override;

      template <typename T>
      [[gnu::always_inline]] void internalResidual(const T* y, const T* yp, const T* w, const T* wp, T* f) const;

      template <typename T>
      [[gnu::always_inline]] void externalResidual(const T* y, const T* yp, const T* w, const T* wp, T* f) const;

    private:
      using InitialState = typename ComponentT::InitialState;
      int checkInitialState(std::span<InitialState> state) override;

      void initializeMonitor();
      void setInitialValues(const ModelDataT& data);

      RealT i_{ZERO<RealT>};

      static constexpr IdxT I    = static_cast<IdxT>(InternalVariablesT::i);
      static constexpr IdxT VPOS = static_cast<IdxT>(BusesT::vpos);
      static constexpr IdxT VNEG = static_cast<IdxT>(BusesT::vneg);

      RealT E_{ZERO<RealT>}; ///< Open-circuit voltage [V]
      RealT R_{ZERO<RealT>}; ///< Internal resistance [ohm]
    };
  } // namespace EMT
} // namespace GridKit
