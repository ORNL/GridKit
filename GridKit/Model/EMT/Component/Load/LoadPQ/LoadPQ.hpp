/**
 * @file LoadPQ.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT constant-power load.
 */

#pragma once

#include <array>
#include <cstddef>
#include <string_view>

#include <GridKit/Model/EMT/Bus/Bus.hpp>
#include <GridKit/Model/EMT/Component.hpp>
#include <GridKit/Model/EMT/Component/Load/LoadPQ/LoadPQData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Internal variables of a `LoadPQ`
    enum class LoadPQInternalVariables : size_t
    {
      i,   ///< Current into the bus, size 3 [A]
      vms, ///< Measured square of the line-to-line RMS voltage [V^2]
    };

    /// Three-phase constant-power load, of constant impedance at low voltage
    template <typename scalar_type, typename index_type>
    class LoadPQ final : public Component<scalar_type, index_type>
    {
      using ComponentT = Component<scalar_type, index_type>;
      using IdxT       = index_type;
      using RealT      = typename ComponentT::RealT;

    public:
      using ModelDataT            = LoadPQData<RealT, IdxT>;
      using InternalVariablesT    = LoadPQInternalVariables;
      using BusesT                = LoadPQBuses;
      using SignalInputsT         = Utilities::EmptyEnum;
      using SignalOutputsT        = Utilities::EmptyEnum;
      using MonitorableVariablesT = LoadPQMonitorableVariables;

      static constexpr const auto&      MANIFEST   = LOADPQ_MANIFEST;
      static constexpr std::string_view CLASS_NAME = MANIFEST.class_name;

      static constexpr size_t PHASES{ModelDataT::PHASES};

      static constexpr std::array<IdxT, Utilities::enum_size<InternalVariablesT>()> NUM_INTERNAL_VARIABLES{PHASES, 1};
      static constexpr std::array<IdxT, Utilities::enum_size<BusesT>()>             NUM_BUS_VARIABLES{PHASES};
      static constexpr std::array<IdxT, Utilities::enum_size<SignalInputsT>()>      NUM_INPUT_VARIABLES{};

      explicit LoadPQ(const ModelDataT& data);

      Model::ConfigurationChecks verify() const override;
      int                        initialize() override;
      int                        tagDifferentiable() override;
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

      InitialValue<RealT> i_;

      static constexpr IdxT I   = 0;
      static constexpr IdxT VMS = I + NUM_INTERNAL_VARIABLES[static_cast<size_t>(InternalVariablesT::i)];
      static constexpr IdxT BUS = 0;

      RealT P_{ZERO<RealT>};    ///< Active power of the three phases [W]
      RealT Q_{ZERO<RealT>};    ///< Reactive power of the three phases, positive for lagging current [var]
      RealT Vmin_{ZERO<RealT>}; ///< Line-to-line RMS voltage below which the impedance is constant [V]
      RealT Tv_{ZERO<RealT>};   ///< Voltage measurement time constant [s]
    };
  } // namespace EMT
} // namespace GridKit
