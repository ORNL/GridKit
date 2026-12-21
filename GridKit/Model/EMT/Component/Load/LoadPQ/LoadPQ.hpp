/**
 * @file LoadPQ.hpp
 * @brief Three-phase constant-power load.
 */
#pragma once

#include <array>

#include <GridKit/Model/EMT/Component.hpp>
#include <GridKit/Model/EMT/Component/Load/LoadPQ/LoadPQData.hpp>

namespace GridKit
{
  namespace EMT
  {
    template <typename scalar_type, typename index_type>
    class LoadPQ final : public Component<scalar_type, index_type>
    {
      using ComponentT = Component<scalar_type, index_type>;
      using RealT      = typename ComponentT::RealT;
      using IdxT       = index_type;

    public:
      using ModelDataT         = LoadPQData<RealT, IdxT>;
      using InternalVariablesT = LoadPQInternalVariables;
      using BusesT             = LoadPQBuses;
      using InputsT            = Utilities::EmptyEnum;
      using OutputsT           = Utilities::EmptyEnum;

      static constexpr std::string_view    CLASS_NAME = LOADPQ_MANIFEST.class_name;
      static constexpr std::array<IdxT, 2> NUM_INTERNAL_VARIABLES{3, 1};
      static constexpr std::array<IdxT, 1> NUM_BUS_VARIABLES{3};
      static constexpr std::array<IdxT, 0> NUM_INPUT_VARIABLES{};
      static constexpr std::array<IdxT, 0> NUM_OUTPUT_VARIABLES{};

      explicit LoadPQ(const ModelDataT& data);
      Model::ConfigurationChecks verify() const override;
      int                        initialize() override;
      int                        tagDifferentiable() override;
      int                        setAbsoluteTolerance(RealT rel_tol) override;
      int                        evaluateResidual() override;
      int                        evaluateJacobian() override;

      template <typename T>
      [[gnu::always_inline]] void internalResidual(const T* y, const T* yp, const T* w, const T* wp, T* f) const;
      template <typename T>
      [[gnu::always_inline]] void externalResidual(const T* y, const T* yp, const T* w, const T* wp, T* f) const;

    private:
      using InitialState = typename ComponentT::InitialState;
      int                 initializeSignals(std::span<InitialState> state) override;
      RealT               P_, Q_, Vmin_, Tv_;
      InitialValue<RealT> i_;
    };
  } // namespace EMT
} // namespace GridKit
