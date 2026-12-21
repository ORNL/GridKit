/**
 * @file PvArray.hpp
 * @brief Five-point photovoltaic array.
 */

#pragma once

#include <GridKit/Model/EMT/Component.hpp>
#include <GridKit/Model/EMT/Component/Source/PvArray/PvArrayData.hpp>

namespace GridKit
{
  namespace EMT
  {
    template <typename scalar_type, typename index_type>
    class PvArray final : public Component<scalar_type, index_type>
    {
      using ComponentT = Component<scalar_type, index_type>;
      using IdxT       = index_type;
      using RealT      = typename ComponentT::RealT;

    public:
      using ModelDataT         = PvArrayData<RealT, IdxT>;
      using InternalVariablesT = PvArrayInternalVariables;
      using BusesT             = PvArrayBuses;
      using InputsT            = PvArrayInputs;
      using OutputsT           = Utilities::EmptyEnum;

      static constexpr std::string_view CLASS_NAME = PVARRAY_MANIFEST.class_name;

      static constexpr std::array<IdxT, Utilities::enum_size<InternalVariablesT>()> NUM_INTERNAL_VARIABLES{1};
      static constexpr std::array<IdxT, Utilities::enum_size<BusesT>()>             NUM_BUS_VARIABLES{1, 1};
      static constexpr std::array<IdxT, Utilities::enum_size<InputsT>()>            NUM_INPUT_VARIABLES{1};
      static constexpr std::array<IdxT, Utilities::enum_size<OutputsT>()>           NUM_OUTPUT_VARIABLES{};

      explicit PvArray(const ModelDataT& data);

      int                        initialize() override;
      Model::ConfigurationChecks verify() const override;
      int                        setAbsoluteTolerance(RealT rel_tol) override;

      int evaluateResidual() override;
      int evaluateJacobian() override;

      template <typename T>
      [[gnu::always_inline]] void internalResidual(const T* y, const T* yp, const T* w, const T* wp, T* f) const;

      template <typename T>
      [[gnu::always_inline]] void externalResidual(const T* y, const T* yp, const T* w, const T* wp, T* f) const;

    private:
      using InitialState = typename ComponentT::InitialState;

      int initializeSignals(std::span<InitialState> state) override;
      int checkInitialState(std::span<InitialState> state) override;

      enum : size_t
      {
        I,
      };

      enum : size_t
      {
        VPOS,
        VNEG,
        IRRADIANCE,
      };

      template <typename T>
      [[gnu::always_inline]] T current(T voltage) const;

      std::vector<RealT> voltage_;
      std::vector<RealT> current_;
      RealT              irradiance_{ONE<RealT>};
    };
  } // namespace EMT
} // namespace GridKit
