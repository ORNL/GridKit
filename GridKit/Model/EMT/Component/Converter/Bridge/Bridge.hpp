/**
 * @file Bridge.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT two-level converter.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/EMT/Component/Converter/Bridge/BridgeData.hpp>
#include <GridKit/Model/EMT/Device.hpp>
#include <GridKit/Model/EMT/Operators/Modulation/PWM/Pwm.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Internal variables of a `Bridge`
    enum class BridgeInternalVariables : size_t
    {
      IA,  ///< Converter-side current, phase a [A]
      IB,  ///< Converter-side current, phase b [A]
      IC,  ///< Converter-side current, phase c [A]
      VOA, ///< Capacitor voltage, phase a [V]
      VOB, ///< Capacitor voltage, phase b [V]
      VOC, ///< Capacitor voltage, phase c [V]
      IGA, ///< Grid-side current into the bus, phase a [A]
      IGB, ///< Grid-side current into the bus, phase b [A]
      IGC, ///< Grid-side current into the bus, phase c [A]
      SA,  ///< Switching function of the upper switch, phase a
      SB,  ///< Switching function of the upper switch, phase b
      SC,  ///< Switching function of the upper switch, phase c
      ID,  ///< Converter-side current on the d axis [A]
      IQ,  ///< Converter-side current on the q axis [A]
      VOD, ///< Capacitor voltage on the d axis [V]
      VOQ, ///< Capacitor voltage on the q axis [V]
    };

    /// External variables of a `Bridge`
    enum class BridgeExternalVariables : size_t
    {
      VA,    ///< Bus voltage, phase a [V]
      VB,    ///< Bus voltage, phase b [V]
      VC,    ///< Bus voltage, phase c [V]
      VPOS,  ///< Voltage of the positive rail [V]
      VNEG,  ///< Voltage of the negative rail [V]
      THETA, ///< Angle of the d axis [rad]
      MD,    ///< Modulation signal on the d axis
      MQ,    ///< Modulation signal on the q axis
    };

    /// Coupling terms of a `Bridge`
    enum class BridgeCouplingTerms : size_t
    {
      IGA,  ///< Current injected into phase a of the bus [A]
      IGB,  ///< Current injected into phase b of the bus [A]
      IGC,  ///< Current injected into phase c of the bus [A]
      IPOS, ///< Current injected into the positive rail [A]
      INEG, ///< Current injected into the negative rail [A]
    };

    /// Three-phase two-level converter with an LCL filter
    template <typename scalar_type, typename index_type>
    class Bridge final : public Device<scalar_type, index_type, Bridge, BridgeData>
    {
      using Component<scalar_type, index_type>::y_;
      using Component<scalar_type, index_type>::yp_;
      using Component<scalar_type, index_type>::w_;
      using Component<scalar_type, index_type>::abs_tol_;
      using Component<scalar_type, index_type>::time_;

      using Device<scalar_type, index_type, Bridge, BridgeData>::bus_ports_;

      using ScalarT = scalar_type;
      using IdxT    = index_type;
      using RealT   = typename Component<ScalarT, IdxT>::RealT;

    public:
      using ModelDataT         = BridgeData<RealT, IdxT>;
      using InternalVariablesT = BridgeInternalVariables;
      using ExternalVariablesT = BridgeExternalVariables;
      using CouplingTermsT     = BridgeCouplingTerms;

      static constexpr const auto& MANIFEST = BRIDGE_MANIFEST;

    private:
      using MonitorT = Model::VariableMonitor<Bridge, BridgeData>;

      static constexpr auto IA  = static_cast<size_t>(BridgeInternalVariables::IA);
      static constexpr auto IB  = static_cast<size_t>(BridgeInternalVariables::IB);
      static constexpr auto IC  = static_cast<size_t>(BridgeInternalVariables::IC);
      static constexpr auto VOA = static_cast<size_t>(BridgeInternalVariables::VOA);
      static constexpr auto VOB = static_cast<size_t>(BridgeInternalVariables::VOB);
      static constexpr auto VOC = static_cast<size_t>(BridgeInternalVariables::VOC);
      static constexpr auto IGA = static_cast<size_t>(BridgeInternalVariables::IGA);
      static constexpr auto IGB = static_cast<size_t>(BridgeInternalVariables::IGB);
      static constexpr auto IGC = static_cast<size_t>(BridgeInternalVariables::IGC);
      static constexpr auto SA  = static_cast<size_t>(BridgeInternalVariables::SA);
      static constexpr auto SB  = static_cast<size_t>(BridgeInternalVariables::SB);
      static constexpr auto SC  = static_cast<size_t>(BridgeInternalVariables::SC);
      static constexpr auto ID  = static_cast<size_t>(BridgeInternalVariables::ID);
      static constexpr auto IQ  = static_cast<size_t>(BridgeInternalVariables::IQ);
      static constexpr auto VOD = static_cast<size_t>(BridgeInternalVariables::VOD);
      static constexpr auto VOQ = static_cast<size_t>(BridgeInternalVariables::VOQ);

      static constexpr auto VA    = static_cast<size_t>(BridgeExternalVariables::VA);
      static constexpr auto VB    = static_cast<size_t>(BridgeExternalVariables::VB);
      static constexpr auto VC    = static_cast<size_t>(BridgeExternalVariables::VC);
      static constexpr auto VPOS  = static_cast<size_t>(BridgeExternalVariables::VPOS);
      static constexpr auto VNEG  = static_cast<size_t>(BridgeExternalVariables::VNEG);
      static constexpr auto THETA = static_cast<size_t>(BridgeExternalVariables::THETA);
      static constexpr auto MD    = static_cast<size_t>(BridgeExternalVariables::MD);
      static constexpr auto MQ    = static_cast<size_t>(BridgeExternalVariables::MQ);

      static constexpr auto H_IGA = static_cast<size_t>(BridgeCouplingTerms::IGA);
      static constexpr auto H_IGB = static_cast<size_t>(BridgeCouplingTerms::IGB);
      static constexpr auto H_IGC = static_cast<size_t>(BridgeCouplingTerms::IGC);
      static constexpr auto IPOS  = static_cast<size_t>(BridgeCouplingTerms::IPOS);
      static constexpr auto INEG  = static_cast<size_t>(BridgeCouplingTerms::INEG);

    public:
      explicit Bridge(const ModelDataT& data);
      ~Bridge() override;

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

      RealT Np_{1.0}; ///< Number of identical converters in parallel at the bus, each with its own DC link
      RealT Rs_{0.0}; ///< Converter-side resistance [ohm]
      RealT Ls_{0.0}; ///< Converter-side inductance [H]
      RealT C_{0.0};  ///< Filter capacitance [F]
      RealT G_{0.0};  ///< Conductance in parallel with the filter capacitor [S]
      RealT Rd_{0.0}; ///< Damping resistance in series with the filter capacitor [ohm]
      RealT Rg_{0.0}; ///< Grid-side resistance [ohm]
      RealT Lg_{0.0}; ///< Grid-side inductance [H]

      Pwm<RealT, IdxT, 3> pwm_; ///< Pulse-width modulation of the legs

      RealT               theta_{0.0};
      InitialValue<RealT> mdq_;
      InitialValue<RealT> i_;
      InitialValue<RealT> vo_;
      InitialValue<RealT> ig_;
      InitialValue<RealT> idq_;
      InitialValue<RealT> vodq_;

      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace EMT
} // namespace GridKit
