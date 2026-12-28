/**
 * @file DcPowerControl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT DC-DC converter power control.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/EMT/Component/Controller/DcPowerControl/DcPowerControlData.hpp>
#include <GridKit/Model/EMT/Device.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Internal variables of a `DcPowerControl`
    enum class DcPowerControlInternalVariables : size_t
    {
      P,    ///< Measured power from the low side on the system base [p.u.]
      X,    ///< Integral state
      DUTY, ///< Duty ratio of the upper switch
    };

    /// External variables of a `DcPowerControl`
    enum class DcPowerControlExternalVariables : size_t
    {
      VLOW, ///< Voltage of the low side [V]
      VNEG, ///< Voltage of the negative rail [V]
      I,    ///< Current from the low side [A]
      PREF, ///< Power order from the low side on the system base [p.u.]
    };

    /// DC-DC converter power control
    template <typename scalar_type, typename index_type>
    class DcPowerControl final : public Device<scalar_type, index_type, DcPowerControl, DcPowerControlData>
    {
      using Component<scalar_type, index_type>::y_;
      using Component<scalar_type, index_type>::yp_;
      using Component<scalar_type, index_type>::w_;

      using Device<scalar_type, index_type, DcPowerControl, DcPowerControlData>::bus_ports_;

      using ScalarT = scalar_type;
      using IdxT    = index_type;
      using RealT   = typename Component<ScalarT, IdxT>::RealT;

    public:
      using ModelDataT         = DcPowerControlData<RealT, IdxT>;
      using InternalVariablesT = DcPowerControlInternalVariables;
      using ExternalVariablesT = DcPowerControlExternalVariables;
      using CouplingTermsT     = Utilities::EmptyEnum;

      static constexpr const auto& MANIFEST = DCPOWERCONTROL_MANIFEST;

    private:
      using MonitorT = Model::VariableMonitor<DcPowerControl, DcPowerControlData>;

      static constexpr auto P    = static_cast<size_t>(DcPowerControlInternalVariables::P);
      static constexpr auto X    = static_cast<size_t>(DcPowerControlInternalVariables::X);
      static constexpr auto DUTY = static_cast<size_t>(DcPowerControlInternalVariables::DUTY);

      static constexpr auto VLOW = static_cast<size_t>(DcPowerControlExternalVariables::VLOW);
      static constexpr auto VNEG = static_cast<size_t>(DcPowerControlExternalVariables::VNEG);
      static constexpr auto I    = static_cast<size_t>(DcPowerControlExternalVariables::I);
      static constexpr auto PREF = static_cast<size_t>(DcPowerControlExternalVariables::PREF);

    public:
      explicit DcPowerControl(const ModelDataT& data);
      ~DcPowerControl() override;

      Model::ConfigurationChecks verify() const override;

      int initialize() override;
      int evaluateJacobian() override;

      template <typename value_type>
      [[gnu::always_inline]] inline int evaluateInternalResidual(const value_type* y, const value_type* yp, const value_type* w, value_type* f) const;

    private:
      void initializeParameters(const ModelDataT& data);
      void initializeMonitor();

      const Model::VariableMonitorBase* getMonitor() const override;

      RealT Tp_{0.0}; ///< Power measurement time constant [s]
      RealT Kp_{0.0}; ///< Proportional gain
      RealT Ki_{0.0}; ///< Integral gain [1/s]

      RealT i_{0.0};
      RealT pref_{0.0};
      RealT duty_{0.0};

      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace EMT
} // namespace GridKit
