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

    /// Sizes of `N` variables of size 1
    template <typename IdxT, size_t N>
    constexpr std::array<IdxT, N> scalarSizes()
    {
      std::array<IdxT, N> sizes{};
      sizes.fill(1);
      return sizes;
    }

    /// Sizes of the inputs of `ModelDataT`, its `NUM_INPUT_VARIABLES` or 1 for each
    template <typename ModelDataT, typename IdxT>
    constexpr auto inputSizes()
    {
      if constexpr (requires { ModelDataT::NUM_INPUT_VARIABLES; })
      {
        return ModelDataT::NUM_INPUT_VARIABLES;
      }
      else
      {
        return scalarSizes<IdxT, Utilities::enum_size<typename ModelDataT::Inputs>()>();
      }
    }

    /**
     * @brief Controller of `GridKit/Model/Controller` as an EMT component.
     *
     * Every internal variable is of size 1, and so is every input unless the
     * model gives `NUM_INPUT_VARIABLES`. A controller has no bus.
     *
     * @tparam ModelT Controller with its EMT units: `CLASS_NAME`, the
     *         parameters, and `internalResidual`, which reads the inputs in
     *         their EMT units and the system bases.
     */
    template <template <typename, typename> class ModelT, typename scalar_type, typename index_type>
    class Controller final : public Component<scalar_type, index_type>
    {
      using ComponentT = Component<scalar_type, index_type>;
      using IdxT       = index_type;
      using RealT      = typename ComponentT::RealT;

    public:
      using ModelDataT         = ModelT<RealT, IdxT>;
      using InternalVariablesT = typename ModelDataT::InternalVariables;
      using BusesT             = Utilities::EmptyEnum;
      using InputsT            = typename ModelDataT::Inputs;
      using OutputsT           = Utilities::EmptyEnum;

      static constexpr std::string_view CLASS_NAME = ModelDataT::CLASS_NAME;

      static constexpr auto NUM_INTERNAL_VARIABLES = scalarSizes<IdxT, Utilities::enum_size<InternalVariablesT>()>();
      static constexpr auto NUM_BUS_VARIABLES      = scalarSizes<IdxT, Utilities::enum_size<BusesT>()>();
      static constexpr auto NUM_INPUT_VARIABLES    = inputSizes<ModelDataT, IdxT>();
      static constexpr auto NUM_OUTPUT_VARIABLES   = scalarSizes<IdxT, Utilities::enum_size<OutputsT>()>();

      explicit Controller(const ModelDataT& data);

      int                        initialize() override;
      Model::ConfigurationChecks verify() const override;
      int                        tagDifferentiable() override;

      int evaluateResidual() override;
      int evaluateJacobian() override;

      template <typename T>
      [[gnu::always_inline]] void internalResidual(const T* y, const T* yp, const T* w, const T* wp, T* f) const;

    private:
      using InitialState  = typename ComponentT::InitialState;
      using InitialValues = typename ModelDataT::InitialValues;

      void setInitialValues(const ModelDataT& data);
      int  initializeSignals(std::span<InitialState> state) override;
      int  checkInitialState(std::span<InitialState> state) override;

      ModelDataT                                            model_;
      std::array<InitialValues, NUM_INPUT_VARIABLES.size()> input_keys_{};
      std::array<RealT, NUM_INTERNAL_VARIABLES.size()>      variables_{};
    };
  } // namespace EMT
} // namespace GridKit
