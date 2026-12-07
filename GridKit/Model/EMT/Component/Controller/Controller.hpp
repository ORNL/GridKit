/**
 * @file Controller.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT controller component.
 */

#pragma once

#include <array>
#include <cstddef>
#include <string_view>

#include <GridKit/Model/EMT/Component.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Sizes of `N` variables of size 1
    template <typename IdxT, size_t N>
    constexpr std::array<IdxT, N> scalarSizes()
    {
      std::array<IdxT, N> sizes{};
      sizes.fill(1);
      return sizes;
    }

    /**
     * @brief Controller of `GridKit/Model/Controller` as an EMT component.
     *
     * Every internal variable and every input is of size 1, and a controller
     * has no bus.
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
      static constexpr auto NUM_INPUT_VARIABLES    = scalarSizes<IdxT, Utilities::enum_size<InputsT>()>();
      static constexpr auto NUM_OUTPUT_VARIABLES   = scalarSizes<IdxT, Utilities::enum_size<OutputsT>()>();

      explicit Controller(const ModelDataT& data);

      Model::ConfigurationChecks verify() const override;
      int                        tagDifferentiable() override;

      int evaluateResidual() override;
      int evaluateJacobian() override;

      template <typename T>
      [[gnu::always_inline]] void internalResidual(const T* y, const T* yp, const T* w, const T* wp, T* f) const;

    private:
      ModelDataT model_;
    };
  } // namespace EMT
} // namespace GridKit
