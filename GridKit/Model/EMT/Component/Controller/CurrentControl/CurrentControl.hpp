/**
 * @file CurrentControl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT converter current control.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/EMT/Component/Controller/CurrentControl/CurrentControlData.hpp>
#include <GridKit/Model/EMT/Device.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Internal variables of a `CurrentControl`
    enum class CurrentControlInternalVariables : size_t
    {
      XD,  ///< Integral state on the d axis [V]
      XQ,  ///< Integral state on the q axis [V]
      VFD, ///< Measured voltage on the d axis [V]
      VFQ, ///< Measured voltage on the q axis [V]
      MD,  ///< Modulation signal on the d axis
      MQ,  ///< Modulation signal on the q axis
    };

    /// External variables of a `CurrentControl`
    enum class CurrentControlExternalVariables : size_t
    {
      VPOS,  ///< Voltage of the positive rail [V]
      VNEG,  ///< Voltage of the negative rail [V]
      VD,    ///< Voltage beyond the inductor on the d axis [V]
      VQ,    ///< Voltage beyond the inductor on the q axis [V]
      ID,    ///< Inductor current on the d axis [A]
      IQ,    ///< Inductor current on the q axis [A]
      OMEGA, ///< Angular frequency of the axes [rad/s]
      IPCMD, ///< Active-current order on the system base [p.u.]
      IQCMD, ///< Reactive-current order on the system base [p.u.]
    };

    /// Converter current control on the d and q axes
    template <typename scalar_type, typename index_type>
    class CurrentControl final : public Device<scalar_type, index_type, CurrentControl, CurrentControlData>
    {
      using Component<scalar_type, index_type>::y_;
      using Component<scalar_type, index_type>::yp_;
      using Component<scalar_type, index_type>::w_;
      using Component<scalar_type, index_type>::abs_tol_;

      using Device<scalar_type, index_type, CurrentControl, CurrentControlData>::bus_ports_;

      using ScalarT = scalar_type;
      using IdxT    = index_type;
      using RealT   = typename Component<ScalarT, IdxT>::RealT;

    public:
      using ModelDataT         = CurrentControlData<RealT, IdxT>;
      using InternalVariablesT = CurrentControlInternalVariables;
      using ExternalVariablesT = CurrentControlExternalVariables;
      using CouplingTermsT     = Utilities::EmptyEnum;

      static constexpr const auto& MANIFEST = CURRENTCONTROL_MANIFEST;

    private:
      using MonitorT = Model::VariableMonitor<CurrentControl, CurrentControlData>;

      static constexpr auto XD  = static_cast<size_t>(CurrentControlInternalVariables::XD);
      static constexpr auto XQ  = static_cast<size_t>(CurrentControlInternalVariables::XQ);
      static constexpr auto VFD = static_cast<size_t>(CurrentControlInternalVariables::VFD);
      static constexpr auto VFQ = static_cast<size_t>(CurrentControlInternalVariables::VFQ);
      static constexpr auto MD  = static_cast<size_t>(CurrentControlInternalVariables::MD);
      static constexpr auto MQ  = static_cast<size_t>(CurrentControlInternalVariables::MQ);

      static constexpr auto VPOS  = static_cast<size_t>(CurrentControlExternalVariables::VPOS);
      static constexpr auto VNEG  = static_cast<size_t>(CurrentControlExternalVariables::VNEG);
      static constexpr auto VD    = static_cast<size_t>(CurrentControlExternalVariables::VD);
      static constexpr auto VQ    = static_cast<size_t>(CurrentControlExternalVariables::VQ);
      static constexpr auto ID    = static_cast<size_t>(CurrentControlExternalVariables::ID);
      static constexpr auto IQ    = static_cast<size_t>(CurrentControlExternalVariables::IQ);
      static constexpr auto OMEGA = static_cast<size_t>(CurrentControlExternalVariables::OMEGA);
      static constexpr auto IPCMD = static_cast<size_t>(CurrentControlExternalVariables::IPCMD);
      static constexpr auto IQCMD = static_cast<size_t>(CurrentControlExternalVariables::IQCMD);

    public:
      explicit CurrentControl(const ModelDataT& data);
      ~CurrentControl() override;

      Model::ConfigurationChecks verify() const override;

      int initialize() override;
      int setAbsoluteTolerance(RealT rel_tol) override;
      int evaluateJacobian() override;

      template <typename value_type>
      [[gnu::always_inline]] inline int evaluateInternalResidual(const value_type* y, const value_type* yp, const value_type* w, value_type* f) const;

    private:
      void initializeParameters(const ModelDataT& data);
      void initializeMonitor();

      const Model::VariableMonitorBase* getMonitor() const override;

      RealT V_{0.0};    ///< Rated line-to-line RMS voltage [V]
      RealT Kp_{0.0};   ///< Proportional gain [ohm]
      RealT Ki_{0.0};   ///< Integral gain [ohm/s]
      RealT L_{0.0};    ///< Inductance whose coupling is canceled [H]
      RealT C_{0.0};    ///< Filter capacitance whose current is added to the orders [F]
      RealT G_{0.0};    ///< Filter conductance whose current is added to the orders [S]
      RealT Tv_{0.0};   ///< Voltage measurement time constant, or zero [s]
      RealT Mmax_{1.0}; ///< Largest modulation signal

      InitialValue<RealT> vdq_;
      InitialValue<RealT> idq_;
      RealT               omega_{0.0};
      RealT               ipcmd_{0.0};
      RealT               iqcmd_{0.0};
      InitialValue<RealT> mdq_;

      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace EMT
} // namespace GridKit
