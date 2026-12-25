/**
 * @file PvArray.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT photovoltaic array.
 */

#pragma once

#include <array>
#include <cstddef>
#include <string_view>

#include <GridKit/Model/EMT/Bus/Bus.hpp>
#include <GridKit/Model/EMT/Component.hpp>
#include <GridKit/Model/EMT/Component/Source/PvArray/PvArrayData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Internal variables of a `PvArray`
    enum class PvArrayInternalVariables : size_t
    {
      i, ///< Current out of the positive terminal [A]
    };

    /// Photovoltaic array with a five-point current-voltage curve
    template <typename scalar_type, typename index_type>
    class PvArray final : public Component<scalar_type, index_type>
    {
      using ComponentT = Component<scalar_type, index_type>;
      using IdxT       = index_type;
      using RealT      = typename ComponentT::RealT;

    public:
      using ModelDataT            = PvArrayData<RealT, IdxT>;
      using InternalVariablesT    = PvArrayInternalVariables;
      using BusesT                = PvArrayBuses;
      using SignalInputsT         = PvArraySignalInputs;
      using SignalOutputsT        = PvArraySignalOutputs;
      using MonitorableVariablesT = PvArrayMonitorableVariables;

      static constexpr const auto&      MANIFEST   = PVARRAY_MANIFEST;
      static constexpr std::string_view CLASS_NAME = MANIFEST.class_name;
      static constexpr std::array       SIGNAL_OUTPUTS{InternalVariablesT::i};

      static constexpr std::array<IdxT, Utilities::enum_size<InternalVariablesT>()> NUM_INTERNAL_VARIABLES{1};
      static constexpr std::array<IdxT, Utilities::enum_size<BusesT>()>             NUM_BUS_VARIABLES{1, 1};
      static constexpr std::array<IdxT, Utilities::enum_size<SignalInputsT>()>      NUM_INPUT_VARIABLES{1};

      explicit PvArray(const ModelDataT& data);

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

      template <typename T>
      [[gnu::always_inline]] T current(T v) const;

      RealT irradiance_{ZERO<RealT>};
      RealT i_{ZERO<RealT>};

      static constexpr IdxT   I          = static_cast<IdxT>(InternalVariablesT::i);
      static constexpr IdxT   VPOS       = static_cast<IdxT>(BusesT::vpos);
      static constexpr IdxT   VNEG       = static_cast<IdxT>(BusesT::vneg);
      static constexpr IdxT   IRRADIANCE = static_cast<IdxT>(NUM_BUS_VARIABLES.size());
      static constexpr size_t CORNERS{ModelDataT::POINTS - 2}; ///< Points of the curve between its ends

      bool increasing_{false}; ///< Whether the curve falls from short circuit to open circuit

      RealT                      isc_{ZERO<RealT>};   ///< Short-circuit current [A]
      RealT                      voc_{ZERO<RealT>};   ///< Open-circuit voltage [V]
      RealT                      slope_{ZERO<RealT>}; ///< Slope of the first segment [S]
      std::array<RealT, CORNERS> v_{};                ///< Voltage of each corner [V]
      std::array<RealT, CORNERS> bend_{};             ///< Change of slope at each corner [S]
    };
  } // namespace EMT
} // namespace GridKit
