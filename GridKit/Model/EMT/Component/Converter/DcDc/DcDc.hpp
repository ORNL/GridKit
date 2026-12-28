/**
 * @file DcDc.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT DC-DC converter.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/EMT/Component/Converter/DcDc/DcDcData.hpp>
#include <GridKit/Model/EMT/Device.hpp>
#include <GridKit/Model/EMT/Operators/Modulation/PWM/Pwm.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Internal variables of a `DcDc`
    enum class DcDcInternalVariables : size_t
    {
      I, ///< Inductor current toward the switches [A]
      S, ///< Switching function of the upper switch
    };

    /// External variables of a `DcDc`
    enum class DcDcExternalVariables : size_t
    {
      VPOS, ///< Voltage of the positive rail [V]
      VNEG, ///< Voltage of the negative rail [V]
      VLOW, ///< Voltage of the low side [V]
      DUTY, ///< Duty ratio of the upper switch
    };

    /// Coupling terms of a `DcDc`
    enum class DcDcCouplingTerms : size_t
    {
      IPOS, ///< Current injected into the positive rail [A]
      INEG, ///< Current injected into the negative rail [A]
      ILOW, ///< Current injected into the low side [A]
    };

    /// Half-bridge DC-DC converter with a low-side inductor
    template <typename scalar_type, typename index_type>
    class DcDc final : public Device<scalar_type, index_type, DcDc, DcDcData>
    {
      using Component<scalar_type, index_type>::y_;
      using Component<scalar_type, index_type>::yp_;
      using Component<scalar_type, index_type>::w_;
      using Component<scalar_type, index_type>::abs_tol_;
      using Component<scalar_type, index_type>::time_;

      using Device<scalar_type, index_type, DcDc, DcDcData>::bus_ports_;

      using ScalarT = scalar_type;
      using IdxT    = index_type;
      using RealT   = typename Component<ScalarT, IdxT>::RealT;

    public:
      using ModelDataT         = DcDcData<RealT, IdxT>;
      using InternalVariablesT = DcDcInternalVariables;
      using ExternalVariablesT = DcDcExternalVariables;
      using CouplingTermsT     = DcDcCouplingTerms;

      static constexpr const auto& MANIFEST = DCDC_MANIFEST;

    private:
      using MonitorT = Model::VariableMonitor<DcDc, DcDcData>;

      static constexpr auto I = static_cast<size_t>(DcDcInternalVariables::I);
      static constexpr auto S = static_cast<size_t>(DcDcInternalVariables::S);

      static constexpr auto VPOS = static_cast<size_t>(DcDcExternalVariables::VPOS);
      static constexpr auto VNEG = static_cast<size_t>(DcDcExternalVariables::VNEG);
      static constexpr auto VLOW = static_cast<size_t>(DcDcExternalVariables::VLOW);
      static constexpr auto DUTY = static_cast<size_t>(DcDcExternalVariables::DUTY);

      static constexpr auto IPOS = static_cast<size_t>(DcDcCouplingTerms::IPOS);
      static constexpr auto INEG = static_cast<size_t>(DcDcCouplingTerms::INEG);
      static constexpr auto ILOW = static_cast<size_t>(DcDcCouplingTerms::ILOW);

    public:
      explicit DcDc(const ModelDataT& data);
      ~DcDc() override;

      Model::ConfigurationChecks verify() const override;

      int initialize() override;
      int setAbsoluteTolerance(RealT rel_tol) override;
      int evaluateJacobian() override;

      template <typename value_type, PwmSeries... series>
      [[gnu::always_inline]] inline int evaluateInternalResidual(const value_type* y, const value_type* yp, const value_type* w, value_type* f) const;

      template <typename value_type>
      [[gnu::always_inline]] inline int evaluateCouplingResidual(const value_type* y, const value_type* yp, const value_type* w, value_type* h) const;

    private:
      void initializeParameters(const ModelDataT& data);
      void initializeMonitor();

      const Model::VariableMonitorBase* getMonitor() const override;

      RealT R_{0.0}; ///< Inductor resistance [ohm]
      RealT L_{0.0}; ///< Inductance [H]

      Pwm<RealT, IdxT, 1> pwm_; ///< Pulse-width modulation of the leg

      RealT duty_{0.0};
      RealT i_{0.0};

      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace EMT
} // namespace GridKit
