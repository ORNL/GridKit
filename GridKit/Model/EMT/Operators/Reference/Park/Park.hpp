/**
 * @file Park.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT Park transform.
 */

#pragma once

#include <array>
#include <cstddef>
#include <string_view>

#include <GridKit/Model/EMT/Component.hpp>
#include <GridKit/Model/EMT/Operators/Reference/Park/ParkData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Three-phase quantities in rotating coordinates, with their direction
    template <typename scalar_type, typename index_type>
    class Park final : public Component<scalar_type, index_type>
    {
      using ComponentT = Component<scalar_type, index_type>;
      using IdxT       = index_type;
      using RealT      = typename ComponentT::RealT;

    public:
      using ModelDataT         = ParkData<RealT, IdxT>;
      using InternalVariablesT = ParkInternalVariables;
      using BusesT             = Utilities::EmptyEnum;
      using InputsT            = ParkInputs;
      using OutputsT           = Utilities::EmptyEnum;

      static constexpr std::string_view CLASS_NAME = PARK_MANIFEST.class_name;

      static constexpr std::array<IdxT, Utilities::enum_size<ParkInternalVariables>()> NUM_INTERNAL_VARIABLES{2, 2};
      static constexpr std::array<IdxT, Utilities::enum_size<BusesT>()>                NUM_BUS_VARIABLES{};
      static constexpr std::array<IdxT, Utilities::enum_size<ParkInputs>()>            NUM_INPUT_VARIABLES{3, 1};
      static constexpr std::array<IdxT, Utilities::enum_size<OutputsT>()>              NUM_OUTPUT_VARIABLES{};

      explicit Park(const ModelDataT& data);

      int                        initialize() override;
      Model::ConfigurationChecks verify() const override;
      int                        setAbsoluteTolerance(RealT rel_tol) override;

      int evaluateResidual() override;
      int evaluateJacobian() override;

      template <typename T>
      [[gnu::always_inline]] void internalResidual(const T* y, const T* yp, const T* w, const T* wp, T* f) const;

    private:
      using InitialState = typename ComponentT::InitialState;

      void setInitialValues(const ModelDataT& data);
      int  initializeSignals(std::span<InitialState> state) override;
      int  checkInitialState(std::span<InitialState> state) override;

      InitialValue<RealT> abc_;
      RealT               theta_{ZERO<RealT>};
      InitialValue<RealT> dq_;
      InitialValue<RealT> axis_;

      // Local indices of `dq` and `axis`, each d then q
      static constexpr IdxT D      = 0;
      static constexpr IdxT Q      = D + 1;
      static constexpr IdxT AXIS_D = D + NUM_INTERNAL_VARIABLES[static_cast<size_t>(ParkInternalVariables::dq)];
      static constexpr IdxT AXIS_Q = AXIS_D + 1;

      // Offsets of the external values, in ParkInputs order
      static constexpr IdxT ABC   = 0;
      static constexpr IdxT THETA = ABC + NUM_INPUT_VARIABLES[static_cast<size_t>(ParkInputs::abc)];

      RealT base_{ONE<RealT>}; ///< Rated peak magnitude, in the units of the input
    };
  } // namespace EMT
} // namespace GridKit
