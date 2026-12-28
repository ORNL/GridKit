/**
 * @file MmcControl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT power control with frequency and voltage support.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/EMT/Component/Controller/MmcControl/MmcControlData.hpp>
#include <GridKit/Model/EMT/Device.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Internal variables of an `MmcControl`
    enum class MmcControlInternalVariables : size_t
    {
      DF,    ///< Measured frequency below the system frequency [p.u.]
      IPCMD, ///< Active-current order on the system base [p.u.]
      IQCMD, ///< Reactive-current order on the system base [p.u.]
    };

    /// External variables of an `MmcControl`
    enum class MmcControlExternalVariables : size_t
    {
      VT,      ///< Terminal voltage magnitude [p.u.]
      OMEGA,   ///< Angular frequency of the terminal voltage [rad/s]
      PREF,    ///< Active-power order on the system base [p.u.]
      QREF,    ///< Reactive-power order on the system base [p.u.]
      VREF,    ///< Voltage reference [p.u.]
      SUPPORT, ///< Share of the frequency and voltage support
    };

    /// Power control with frequency and voltage support
    template <typename scalar_type, typename index_type>
    class MmcControl final : public Device<scalar_type, index_type, MmcControl, MmcControlData>
    {
      using Component<scalar_type, index_type>::y_;
      using Component<scalar_type, index_type>::yp_;
      using Component<scalar_type, index_type>::w_;

      using ScalarT = scalar_type;
      using IdxT    = index_type;
      using RealT   = typename Component<ScalarT, IdxT>::RealT;

    public:
      using ModelDataT         = MmcControlData<RealT, IdxT>;
      using InternalVariablesT = MmcControlInternalVariables;
      using ExternalVariablesT = MmcControlExternalVariables;
      using CouplingTermsT     = Utilities::EmptyEnum;

      static constexpr const auto& MANIFEST = MMCCONTROL_MANIFEST;

    private:
      using MonitorT = Model::VariableMonitor<MmcControl, MmcControlData>;

      static constexpr auto DF    = static_cast<size_t>(MmcControlInternalVariables::DF);
      static constexpr auto IPCMD = static_cast<size_t>(MmcControlInternalVariables::IPCMD);
      static constexpr auto IQCMD = static_cast<size_t>(MmcControlInternalVariables::IQCMD);

      static constexpr auto VT      = static_cast<size_t>(MmcControlExternalVariables::VT);
      static constexpr auto OMEGA   = static_cast<size_t>(MmcControlExternalVariables::OMEGA);
      static constexpr auto PREF    = static_cast<size_t>(MmcControlExternalVariables::PREF);
      static constexpr auto QREF    = static_cast<size_t>(MmcControlExternalVariables::QREF);
      static constexpr auto VREF    = static_cast<size_t>(MmcControlExternalVariables::VREF);
      static constexpr auto SUPPORT = static_cast<size_t>(MmcControlExternalVariables::SUPPORT);

    public:
      explicit MmcControl(const ModelDataT& data);
      ~MmcControl() override;

      Model::ConfigurationChecks verify() const override;

      int initialize() override;
      int evaluateJacobian() override;

      template <typename value_type>
      [[gnu::always_inline]] inline int evaluateInternalResidual(const value_type* y, const value_type* yp, const value_type* w, value_type* f) const;

    private:
      void initializeParameters(const ModelDataT& data);
      void initializeMonitor();

      const Model::VariableMonitorBase* getMonitor() const override;

      static constexpr RealT V_MIN{0.05}; ///< Lowest voltage that divides the power [p.u.]

      RealT Imax_{0.0}; ///< Current limit on the system base [p.u.]
      RealT Tf_{0.0};   ///< Frequency measurement time constant [s]
      RealT Kd_{0.0};   ///< Damping gain [p.u.]
      RealT Ki_{0.0};   ///< Inertia gain [s]
      RealT Kv_{0.0};   ///< Voltage support gain [p.u.]

      RealT vt_{0.0};
      RealT omega_{0.0};
      RealT pref_{0.0};
      RealT qref_{0.0};
      RealT vref_{0.0};
      RealT support_{0.0};
      RealT ipcmd_{0.0};
      RealT iqcmd_{0.0};

      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace EMT
} // namespace GridKit
