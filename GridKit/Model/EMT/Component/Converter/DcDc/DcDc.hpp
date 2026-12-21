/**
 * @file DcDc.hpp
 * @brief Bidirectional DC-DC converter with a common negative terminal.
 */

#pragma once

#include <GridKit/Model/EMT/Component.hpp>
#include <GridKit/Model/EMT/Component/Converter/DcDc/DcDcData.hpp>
#include <GridKit/Model/EMT/Operators/Modulation/PWM/Pwm.hpp>

namespace GridKit
{
  namespace EMT
  {
    template <typename scalar_type, typename index_type>
    class DcDc final : public Component<scalar_type, index_type>
    {
      using ComponentT = Component<scalar_type, index_type>;
      using IdxT       = index_type;
      using RealT      = typename ComponentT::RealT;

    public:
      using ModelDataT         = DcDcData<RealT, IdxT>;
      using InternalVariablesT = DcDcInternalVariables;
      using BusesT             = DcDcBuses;
      using InputsT            = DcDcInputs;
      using OutputsT           = Utilities::EmptyEnum;

      static constexpr std::string_view CLASS_NAME = DCDC_MANIFEST.class_name;

      static constexpr std::array<IdxT, Utilities::enum_size<InternalVariablesT>()> NUM_INTERNAL_VARIABLES{1, 1};
      static constexpr std::array<IdxT, Utilities::enum_size<BusesT>()>             NUM_BUS_VARIABLES{1, 1, 1};
      static constexpr std::array<IdxT, Utilities::enum_size<InputsT>()>            NUM_INPUT_VARIABLES{1};
      static constexpr std::array<IdxT, Utilities::enum_size<OutputsT>()>           NUM_OUTPUT_VARIABLES{};

      explicit DcDc(const ModelDataT& data);

      int                        initialize() override;
      Model::ConfigurationChecks verify() const override;
      int                        setAbsoluteTolerance(RealT rel_tol) override;
      int                        tagDifferentiable() override;

      int evaluateResidual() override;
      int evaluateJacobian() override;

      template <PwmSeries series, typename T>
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
        S,
      };

      enum : size_t
      {
        VPOS,
        VNEG,
        VLOW,
        DUTY,
      };

      RealT               R_;
      RealT               L_;
      Pwm<RealT, IdxT, 1> pwm_;
      RealT               i_{ZERO<RealT>};
      RealT               duty_{ZERO<RealT>};
    };
  } // namespace EMT
} // namespace GridKit
