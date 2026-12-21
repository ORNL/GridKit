/**
 * @file Mmc.hpp
 * @brief Modular multilevel converter with six half-bridge arms.
 */

#pragma once

#include <GridKit/Model/EMT/Component.hpp>
#include <GridKit/Model/EMT/Component/Converter/Mmc/MmcData.hpp>
#include <GridKit/Model/EMT/Operators/Modulation/PWM/Pwm.hpp>

namespace GridKit
{
  namespace EMT
  {
    template <typename scalar_type, typename index_type>
    class Mmc final : public Component<scalar_type, index_type>
    {
      using ComponentT   = Component<scalar_type, index_type>;
      using IdxT         = index_type;
      using RealT        = typename ComponentT::RealT;
      using InitialState = typename ComponentT::InitialState;

    public:
      using ModelDataT                             = MmcData<RealT, IdxT>;
      using InternalVariablesT                     = MmcInternalVariables;
      using BusesT                                 = MmcBuses;
      using InputsT                                = MmcInputs;
      using OutputsT                               = Utilities::EmptyEnum;
      static constexpr std::string_view CLASS_NAME = MMC_MANIFEST.class_name;

      explicit Mmc(const ModelDataT& data);
      int                        initialize() override;
      Model::ConfigurationChecks verify() const override;
      int                        setAbsoluteTolerance(RealT rel_tol) override;
      int                        tagDifferentiable() override;
      int                        allocate() override;
      int                        evaluateResidual() override;
      int                        evaluateJacobian() override;

      template <typename T>
      void internalResidual(const T* y, const T* yp, const T* w, const T* wp, T* f) const;
      template <typename T>
      void externalResidual(const T* y, const T* yp, const T* w, const T* wp, T* f) const;

    private:
      int initializeSignals(std::span<InitialState> state) override;
      int checkInitialState(std::span<InitialState> state) override;

      template <typename T>
      T armVoltage(IdxT arm, const T& current, T& variance, const T* y, const T* yp, const T* w, T* f) const;
      template <typename T>
      T cellSupply(IdxT j, bool pv, const T& vc, const T* y, const T* yp, const T* w, T* f) const;

      enum : size_t
      {
        I   = 0,
        IDC = 3,
        ID,
        IQ,
        VD,
        VQ,
        N,
        IC   = N + 6,
        VAVG = IC + 3,
        IBAL = VAVG + 6,
        VC
      };

      enum : size_t
      {
        BUS  = 0,
        VPOS = 3,
        VNEG,
        THETA,
        MD,
        MQ,
        PPV,
        PESS
      };

      ModelDataT                         data_;
      Pwm<RealT, IdxT, 1>                pwm_;
      RealT                              count_;
      IdxT                               pv_, active_, cells_;
      IdxT                               vlow_, il_, outer_, inner_;
      InitialValue<RealT>                i_;
      std::array<InitialValue<RealT>, 4> inputs_;
    };
  } // namespace EMT
} // namespace GridKit
