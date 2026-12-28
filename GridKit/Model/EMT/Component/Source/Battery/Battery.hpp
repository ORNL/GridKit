/**
 * @file Battery.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT battery.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/EMT/Component/Source/Battery/BatteryData.hpp>
#include <GridKit/Model/EMT/Device.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Internal variables of a `Battery`
    enum class BatteryInternalVariables : size_t
    {
      I, ///< Current out of the positive terminal [A]
    };

    /// External variables of a `Battery`
    enum class BatteryExternalVariables : size_t
    {
      VPOS, ///< Voltage of the positive terminal [V]
      VNEG, ///< Voltage of the negative terminal [V]
    };

    /// Coupling terms of a `Battery`
    enum class BatteryCouplingTerms : size_t
    {
      IPOS, ///< Current injected into the positive terminal [A]
      INEG, ///< Current injected into the negative terminal [A]
    };

    /// Battery with a constant open-circuit voltage
    template <typename scalar_type, typename index_type>
    class Battery final : public Device<scalar_type, index_type, Battery, BatteryData>
    {
      using Component<scalar_type, index_type>::y_;
      using Component<scalar_type, index_type>::yp_;
      using Component<scalar_type, index_type>::abs_tol_;

      using Device<scalar_type, index_type, Battery, BatteryData>::bus_ports_;

      using ScalarT = scalar_type;
      using IdxT    = index_type;
      using RealT   = typename Component<ScalarT, IdxT>::RealT;

    public:
      using ModelDataT         = BatteryData<RealT, IdxT>;
      using InternalVariablesT = BatteryInternalVariables;
      using ExternalVariablesT = BatteryExternalVariables;
      using CouplingTermsT     = BatteryCouplingTerms;

      static constexpr const auto& MANIFEST = BATTERY_MANIFEST;

    private:
      using MonitorT = Model::VariableMonitor<Battery, BatteryData>;

      static constexpr auto I = static_cast<size_t>(BatteryInternalVariables::I);

      static constexpr auto VPOS = static_cast<size_t>(BatteryExternalVariables::VPOS);
      static constexpr auto VNEG = static_cast<size_t>(BatteryExternalVariables::VNEG);

      static constexpr auto IPOS = static_cast<size_t>(BatteryCouplingTerms::IPOS);
      static constexpr auto INEG = static_cast<size_t>(BatteryCouplingTerms::INEG);

    public:
      explicit Battery(const ModelDataT& data);
      ~Battery() override;

      Model::ConfigurationChecks verify() const override;

      int initialize() override;
      int setAbsoluteTolerance(RealT rel_tol) override;
      int evaluateJacobian() override;

      template <typename value_type>
      [[gnu::always_inline]] inline int evaluateInternalResidual(const value_type* y, const value_type* yp, const value_type* w, value_type* f) const;

      template <typename value_type>
      [[gnu::always_inline]] inline int evaluateCouplingResidual(const value_type* y, const value_type* yp, const value_type* w, value_type* h) const;

    private:
      void initializeParameters(const ModelDataT& data);
      void initializeMonitor();

      const Model::VariableMonitorBase* getMonitor() const override;

      RealT E_{0.0}; ///< Open-circuit voltage [V]
      RealT R_{0.0}; ///< Internal resistance [ohm]

      RealT i_{0.0};

      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace EMT
} // namespace GridKit
