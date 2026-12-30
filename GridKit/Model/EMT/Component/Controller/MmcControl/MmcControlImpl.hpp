/**
 * @file MmcControlImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an EMT power control with frequency and voltage support.
 *
 * The model equations are in the `README.md` of this directory.
 */

#pragma once

#include <cmath>
#include <numbers>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/EMT/Component/Controller/MmcControl/MmcControl.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Constructor for a power control with frequency and voltage support
     *
     * System sizes:
     * - Number of equations = 3
     * - Number of independent variables = 3
     */
    template <typename scalar_type, typename index_type>
    MmcControl<scalar_type, index_type>::MmcControl(const ModelDataT& data)
    {
      this->size_   = Utilities::enum_size<InternalVariablesT>();
      this->w_size_ = Utilities::enum_size<ExternalVariablesT>();

      this->inputs_[MmcControlSignalInputs::vt]      = {VT, 1};
      this->inputs_[MmcControlSignalInputs::omega]   = {OMEGA, 1};
      this->inputs_[MmcControlSignalInputs::pref]    = {PREF, 1};
      this->inputs_[MmcControlSignalInputs::qref]    = {QREF, 1};
      this->inputs_[MmcControlSignalInputs::vref]    = {VREF, 1};
      this->inputs_[MmcControlSignalInputs::support] = {SUPPORT, 1};
      this->outputs_[MmcControlSignalOutputs::ipcmd] = {IPCMD, 1};
      this->outputs_[MmcControlSignalOutputs::iqcmd] = {IQCMD, 1};

      initializeParameters(data);
      if (!data.monitored_variables.empty())
      {
        monitor_ = std::make_unique<MonitorT>(data);
        initializeMonitor();
      }
    }

    template <typename scalar_type, typename index_type>
    MmcControl<scalar_type, index_type>::~MmcControl() = default;

    template <typename scalar_type, typename index_type>
    void MmcControl<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using ParameterT    = typename ModelDataT::Parameters;
      using InitialValueT = typename ModelDataT::InitialValues;

      const Model::ParameterReader reader(data, "MmcControl");

      Imax_ = reader.readReal(ParameterT::Imax).value_or(Imax_);
      Tf_   = reader.readReal(ParameterT::Tf).value_or(Tf_);
      Kd_   = reader.readReal(ParameterT::Kd).value_or(Kd_);
      Ki_   = reader.readReal(ParameterT::Ki).value_or(Ki_);
      Kv_   = reader.readReal(ParameterT::Kv).value_or(Kv_);

      if (!data.initial_values.empty())
      {
        vt_      = requireInitialReal(data, InitialValueT::vt);
        omega_   = requireInitialReal(data, InitialValueT::omega);
        pref_    = requireInitialReal(data, InitialValueT::pref);
        qref_    = requireInitialReal(data, InitialValueT::qref);
        vref_    = requireInitialReal(data, InitialValueT::vref);
        support_ = requireInitialReal(data, InitialValueT::support);
        ipcmd_   = requireInitialReal(data, InitialValueT::ipcmd);
        iqcmd_   = requireInitialReal(data, InitialValueT::iqcmd);
      }
    }

    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks MmcControl<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("MmcControl");
      checks.check(Imax_ > ZERO<RealT> && Tf_ > ZERO<RealT>, "Imax and Tf must be positive");
      checks.check(Kd_ >= ZERO<RealT> && Ki_ >= ZERO<RealT> && Kv_ >= ZERO<RealT>, "Kd, Ki and Kv must be nonnegative");
      return checks;
    }

    /// Initialize the measured frequency.
    template <typename scalar_type, typename index_type>
    int MmcControl<scalar_type, index_type>::initialize()
    {
      const RealT omega_base = TWO<RealT> * std::numbers::pi_v<RealT> * this->freq_system_base_;

      auto* y = y_.getData();
      auto* w = w_.getData();

      w[VT]      = vt_;
      w[OMEGA]   = omega_;
      w[PREF]    = pref_;
      w[QREF]    = qref_;
      w[VREF]    = vref_;
      w[SUPPORT] = support_;

      yp_.setToZero();

      y[DF]    = ONE<RealT> - omega_ / omega_base;
      y[IPCMD] = ipcmd_;
      y[IQCMD] = iqcmd_;

      return 0;
    }

    /// Internal residual
    template <typename scalar_type, typename index_type>
    template <typename value_type>
    [[gnu::always_inline]] inline int MmcControl<scalar_type, index_type>::evaluateInternalResidual(
        const value_type* y, const value_type* yp, const value_type* w, value_type* f) const
    {
      const RealT omega_base = TWO<RealT> * std::numbers::pi_v<RealT> * this->freq_system_base_;

      const value_type rate = (ONE<RealT> - w[OMEGA] / omega_base - y[DF]) / Tf_;
      const value_type p    = w[PREF] + w[SUPPORT] * (Kd_ * y[DF] + Ki_ * rate);
      const value_type q    = w[QREF] + w[SUPPORT] * Kv_ * (w[VREF] - w[VT]);

      // The current stays within `Imax`, and the voltage that divides the power above its floor
      const value_type v     = Math::max(w[VT], V_MIN);
      const value_type scale = std::sqrt(Math::max(v * v, (p * p + q * q) / (Imax_ * Imax_)));

      f[DF]    = -yp[DF] + rate;
      f[IPCMD] = -y[IPCMD] + p / scale;
      f[IQCMD] = -y[IQCMD] + q / scale;

      return 0;
    }

    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* MmcControl<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    template <typename scalar_type, typename index_type>
    void MmcControl<scalar_type, index_type>::initializeMonitor()
    {
      using VariableT = typename ModelDataT::MonitorableVariables;

      monitor_->set(VariableT::df, [this]
                    { return y_.getData()[DF]; });
      monitor_->set(VariableT::ipcmd, [this]
                    { return y_.getData()[IPCMD]; });
      monitor_->set(VariableT::iqcmd, [this]
                    { return y_.getData()[IQCMD]; });
    }
  } // namespace EMT
} // namespace GridKit
