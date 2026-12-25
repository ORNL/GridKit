/**
 * @file Controller.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT controller component.
 */

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <string_view>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/EMT/Component.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Recover the input of Math::clamp, allowing for roundoff at either limit.
    template <typename RealT>
    bool invertClamp(RealT output, RealT lower, RealT upper, RealT& input)
    {
      if (output < lower - INITIAL_STATE_TOLERANCE<RealT> || output > upper + INITIAL_STATE_TOLERANCE<RealT>)
      {
        return false;
      }
      const RealT mu         = Math::MU<RealT>;
      const RealT from_lower = std::max(output - lower, std::numeric_limits<RealT>::epsilon());
      const RealT from_upper = std::max(upper - output, std::numeric_limits<RealT>::epsilon());
      input                  = output + (std::log(-std::expm1(-mu * from_lower)) - std::log(-std::expm1(-mu * from_upper))) / mu;
      return std::isfinite(input);
    }

    /// `N` equal sizes
    template <typename IdxT, size_t N>
    constexpr std::array<IdxT, N> equalSizes(IdxT size)
    {
      std::array<IdxT, N> sizes{};
      sizes.fill(size);
      return sizes;
    }

    /// Sizes of the signal inputs of `ModelDataT`, its `NUM_INPUT_VARIABLES` or 1 for each
    template <typename ModelDataT, typename IdxT>
    constexpr auto inputSizes()
    {
      if constexpr (requires { ModelDataT::NUM_INPUT_VARIABLES; })
      {
        return ModelDataT::NUM_INPUT_VARIABLES;
      }
      else
      {
        return equalSizes<IdxT, Utilities::enum_size<typename ModelDataT::SignalInputs>()>(1);
      }
    }

    /**
     * @brief Controller of `GridKit/Model/Controller` as an EMT component.
     *
     * Every internal variable is of size 1, and so is every signal input
     * unless the data gives `NUM_INPUT_VARIABLES`. A bus is three-phase, and
     * a controller reads its voltage and adds no current.
     *
     * @tparam DataT Controller with its EMT units: the parameters, the ports,
     *         `MANIFEST`, `SIGNAL_OUTPUTS`, `validateInitialValues`,
     *         `initialize`, `tagDifferentiable`
     *         and `internalResidual`, which reads the bus voltages and the
     *         signal inputs in their EMT units and the system bases.
     */
    template <template <typename, typename> class DataT, typename scalar_type, typename index_type>
    class Controller final : public Component<scalar_type, index_type>
    {
      using ComponentT = Component<scalar_type, index_type>;
      using IdxT       = index_type;
      using RealT      = typename ComponentT::RealT;

    public:
      using ModelDataT            = DataT<RealT, IdxT>;
      using InternalVariablesT    = typename ModelDataT::InternalVariables;
      using BusesT                = typename ModelDataT::Buses;
      using SignalInputsT         = typename ModelDataT::SignalInputs;
      using SignalOutputsT        = typename ModelDataT::SignalOutputs;
      using MonitorableVariablesT = InternalVariablesT;

      static constexpr const auto&      MANIFEST       = ModelDataT::MANIFEST;
      static constexpr std::string_view CLASS_NAME     = MANIFEST.class_name;
      static constexpr auto             SIGNAL_OUTPUTS = ModelDataT::SIGNAL_OUTPUTS;

      static constexpr IdxT PHASES{3};

      static constexpr auto NUM_INTERNAL_VARIABLES = equalSizes<IdxT, Utilities::enum_size<InternalVariablesT>()>(1);
      static constexpr auto NUM_BUS_VARIABLES      = equalSizes<IdxT, Utilities::enum_size<BusesT>()>(PHASES);
      static constexpr auto NUM_INPUT_VARIABLES    = inputSizes<ModelDataT, IdxT>();

      explicit Controller(const ModelDataT& data);

      Model::ConfigurationChecks verify() const override;
      int                        initialize() override;
      int                        tagDifferentiable() override;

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

      template <Utilities::SizedEnum PortT>
      const InitialValue<RealT>& initialValue(PortT port) const;

      ModelDataT model_;
    };
  } // namespace EMT
} // namespace GridKit
