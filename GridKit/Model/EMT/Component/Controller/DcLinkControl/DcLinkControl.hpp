/**
 * @file DcLinkControl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT DC-link voltage and reactive-power control.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/EMT/Component/Controller/DcLinkControl/DcLinkControlData.hpp>
#include <GridKit/Model/EMT/Device.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Internal variables of a `DcLinkControl`
    enum class DcLinkControlInternalVariables : size_t
    {
      XV,    ///< Integral state of the voltage control [p.u.]
      XQ,    ///< Integral state of the reactive-power control [p.u.]
      IPCMD, ///< Active-current order on the system base [p.u.]
      IQCMD, ///< Reactive-current order on the system base [p.u.]
    };

    /// External variables of a `DcLinkControl`
    enum class DcLinkControlExternalVariables : size_t
    {
      VPOS, ///< Voltage of the positive rail [V]
      VNEG, ///< Voltage of the negative rail [V]
      VREF, ///< DC-link voltage reference [V]
      Q,    ///< Reactive power into the network on the system base [p.u.]
      QREF, ///< Reactive-power order on the system base [p.u.]
    };

    /// DC-link voltage and reactive-power control
    template <typename scalar_type, typename index_type>
    class DcLinkControl final : public Device<scalar_type, index_type, DcLinkControl, DcLinkControlData>
    {
      using Component<scalar_type, index_type>::y_;
      using Component<scalar_type, index_type>::yp_;
      using Component<scalar_type, index_type>::w_;

      using Device<scalar_type, index_type, DcLinkControl, DcLinkControlData>::bus_ports_;

      using ScalarT = scalar_type;
      using IdxT    = index_type;
      using RealT   = typename Component<ScalarT, IdxT>::RealT;

    public:
      using ModelDataT         = DcLinkControlData<RealT, IdxT>;
      using InternalVariablesT = DcLinkControlInternalVariables;
      using ExternalVariablesT = DcLinkControlExternalVariables;
      using CouplingTermsT     = Utilities::EmptyEnum;

      static constexpr const auto& MANIFEST = DCLINKCONTROL_MANIFEST;

    private:
      using MonitorT = Model::VariableMonitor<DcLinkControl, DcLinkControlData>;

      static constexpr auto XV    = static_cast<size_t>(DcLinkControlInternalVariables::XV);
      static constexpr auto XQ    = static_cast<size_t>(DcLinkControlInternalVariables::XQ);
      static constexpr auto IPCMD = static_cast<size_t>(DcLinkControlInternalVariables::IPCMD);
      static constexpr auto IQCMD = static_cast<size_t>(DcLinkControlInternalVariables::IQCMD);

      static constexpr auto VPOS = static_cast<size_t>(DcLinkControlExternalVariables::VPOS);
      static constexpr auto VNEG = static_cast<size_t>(DcLinkControlExternalVariables::VNEG);
      static constexpr auto VREF = static_cast<size_t>(DcLinkControlExternalVariables::VREF);
      static constexpr auto Q    = static_cast<size_t>(DcLinkControlExternalVariables::Q);
      static constexpr auto QREF = static_cast<size_t>(DcLinkControlExternalVariables::QREF);

    public:
      explicit DcLinkControl(const ModelDataT& data);
      ~DcLinkControl() override;

      Model::ConfigurationChecks verify() const override;

      int initialize() override;
      int evaluateJacobian() override;

      template <typename value_type>
      [[gnu::always_inline]] inline int evaluateInternalResidual(const value_type* y, const value_type* yp, const value_type* w, value_type* f) const;

    private:
      void initializeParameters(const ModelDataT& data);
      void initializeMonitor();

      const Model::VariableMonitorBase* getMonitor() const override;

      RealT Kvp_{0.0};  ///< Voltage proportional gain [p.u./V]
      RealT Kvi_{0.0};  ///< Voltage integral gain [p.u./(V s)]
      RealT Kqp_{0.0};  ///< Reactive-power proportional gain [p.u.]
      RealT Kqi_{0.0};  ///< Reactive-power integral gain [p.u./s]
      RealT Imax_{0.0}; ///< Current limit on the system base [p.u.]

      RealT vref_{0.0};
      RealT q_{0.0};
      RealT qref_{0.0};
      RealT ipcmd_{0.0};
      RealT iqcmd_{0.0};

      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace EMT
} // namespace GridKit
