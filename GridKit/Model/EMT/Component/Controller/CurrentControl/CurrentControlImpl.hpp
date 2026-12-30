/**
 * @file CurrentControlImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an EMT converter current control.
 *
 * The model equations are in the `README.md` of this directory.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/EMT/Component/Controller/CurrentControl/CurrentControl.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Constructor for a converter current control
     *
     * System sizes:
     * - Number of equations = 6
     * - Number of independent variables = 6
     */
    template <typename scalar_type, typename index_type>
    CurrentControl<scalar_type, index_type>::CurrentControl(const ModelDataT& data)
    {
      this->size_   = Utilities::enum_size<InternalVariablesT>();
      this->w_size_ = Utilities::enum_size<ExternalVariablesT>();

      this->buses_[CurrentControlBuses::vpos]          = {.voltage = VPOS};
      this->buses_[CurrentControlBuses::vneg]          = {.voltage = VNEG};
      this->inputs_[CurrentControlSignalInputs::vdq]   = {VD, 2};
      this->inputs_[CurrentControlSignalInputs::idq]   = {ID, 2};
      this->inputs_[CurrentControlSignalInputs::omega] = {OMEGA, 1};
      this->inputs_[CurrentControlSignalInputs::ipcmd] = {IPCMD, 1};
      this->inputs_[CurrentControlSignalInputs::iqcmd] = {IQCMD, 1};
      this->outputs_[CurrentControlSignalOutputs::mdq] = {MD, 2};

      initializeParameters(data);
      if (!data.monitored_variables.empty())
      {
        monitor_ = std::make_unique<MonitorT>(data);
        initializeMonitor();
      }
    }

    template <typename scalar_type, typename index_type>
    CurrentControl<scalar_type, index_type>::~CurrentControl() = default;

    template <typename scalar_type, typename index_type>
    void CurrentControl<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using ParameterT    = typename ModelDataT::Parameters;
      using InitialValueT = typename ModelDataT::InitialValues;

      const Model::ParameterReader reader(data, "CurrentControl");

      V_    = reader.readReal(ParameterT::V).value_or(V_);
      Kp_   = reader.readReal(ParameterT::Kp).value_or(Kp_);
      Ki_   = reader.readReal(ParameterT::Ki).value_or(Ki_);
      L_    = reader.readReal(ParameterT::L).value_or(L_);
      C_    = reader.readReal(ParameterT::C).value_or(C_);
      G_    = reader.readReal(ParameterT::G).value_or(G_);
      Tv_   = reader.readReal(ParameterT::Tv).value_or(Tv_);
      Mmax_ = reader.readReal(ParameterT::Mmax).value_or(Mmax_);

      if (!data.initial_values.empty())
      {
        vdq_   = requireInitialReals(data, InitialValueT::vdq, 2);
        idq_   = requireInitialReals(data, InitialValueT::idq, 2);
        omega_ = requireInitialReal(data, InitialValueT::omega);
        ipcmd_ = requireInitialReal(data, InitialValueT::ipcmd);
        iqcmd_ = requireInitialReal(data, InitialValueT::iqcmd);
        mdq_   = requireInitialReals(data, InitialValueT::mdq, 2);
      }
    }

    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks CurrentControl<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("CurrentControl");
      bus_ports_.verify(checks, {1, 1});
      checks.check(V_ > ZERO<RealT>, "V must be positive");
      checks.check(Kp_ > ZERO<RealT> && Ki_ > ZERO<RealT>, "Kp and Ki must be positive");
      checks.check(L_ > ZERO<RealT>, "L must be positive");
      checks.check(C_ >= ZERO<RealT> && G_ >= ZERO<RealT> && Tv_ >= ZERO<RealT>, "C, G and Tv must be nonnegative");
      checks.check(Mmax_ > ZERO<RealT>, "Mmax must be positive");
      return checks;
    }

    /// Recover the integral states from the modulation signals at zero current error.
    template <typename scalar_type, typename index_type>
    int CurrentControl<scalar_type, index_type>::initialize()
    {
      yp_.setToZero();
      if (this->initializeVariables(MD, 2, mdq_) != 0)
      {
        return 1;
      }

      const RealT half_dc = HALF<RealT> * (bus_ports_[CurrentControlBuses::vpos].initialVoltage().values[0][0] - bus_ports_[CurrentControlBuses::vneg].initialVoltage().values[0][0]);
      if (half_dc <= ZERO<RealT>)
      {
        Log::error() << "CurrentControl: the DC link requires a positive voltage\n";
        return 1;
      }

      auto* y = y_.getData();
      auto* w = w_.getData();

      w[VD]    = vdq_.values[0][0];
      w[VQ]    = vdq_.values[1][0];
      w[ID]    = idq_.values[0][0];
      w[IQ]    = idq_.values[1][0];
      w[OMEGA] = omega_;
      w[IPCMD] = ipcmd_;
      w[IQCMD] = iqcmd_;

      y[XD]  = half_dc * y[MD] - w[VD] + omega_ * L_ * w[IQ];
      y[XQ]  = half_dc * y[MQ] - w[VQ] - omega_ * L_ * w[ID];
      y[VFD] = w[VD];
      y[VFQ] = w[VQ];

      return 0;
    }

    /// Set the tolerances of the voltages from the rated voltage.
    template <typename scalar_type, typename index_type>
    int CurrentControl<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      abs_tol_.setToConst(rel_tol * V_);
      std::fill_n(abs_tol_.getData() + MD, 2, rel_tol);
      return 0;
    }

    /// Internal residual
    template <typename scalar_type, typename index_type>
    template <typename value_type>
    [[gnu::always_inline]] inline int CurrentControl<scalar_type, index_type>::evaluateInternalResidual(
        const value_type* y, const value_type* yp, const value_type* w, value_type* f) const
    {
      const value_type vdc = w[VPOS] - w[VNEG];
      const value_type wl  = w[OMEGA] * L_;
      const value_type wc  = w[OMEGA] * C_;

      // Current errors, with the current of the filter added to the orders
      const RealT      peak_current = std::sqrt(TWO<RealT> / THREE<RealT>) * this->va_system_base_ / V_;
      const value_type ed           = peak_current * w[IPCMD] + G_ * y[VFD] - wc * y[VFQ] - w[ID];
      const value_type eq           = -peak_current * w[IQCMD] + G_ * y[VFQ] + wc * y[VFD] - w[IQ];
      const value_type ud           = y[VFD] - wl * w[IQ] + Kp_ * ed + y[XD];
      const value_type uq           = y[VFQ] + wl * w[ID] + Kp_ * eq + y[XQ];

      // DC-link voltage at which the modulation signals stay within `Mmax`
      const RealT      k     = TWO<RealT> / Mmax_;
      const value_type v_mod = std::sqrt(Math::max(vdc * vdc, k * k * (ud * ud + uq * uq)));
      const value_type share = vdc / v_mod;

      f[XD]  = -yp[XD] + Ki_ * (ed + ud * (share - ONE<RealT>) / Kp_);
      f[XQ]  = -yp[XQ] + Ki_ * (eq + uq * (share - ONE<RealT>) / Kp_);
      f[VFD] = -Tv_ * yp[VFD] - y[VFD] + w[VD];
      f[VFQ] = -Tv_ * yp[VFQ] - y[VFQ] + w[VQ];
      f[MD]  = -y[MD] + TWO<RealT> * ud / v_mod;
      f[MQ]  = -y[MQ] + TWO<RealT> * uq / v_mod;

      return 0;
    }

    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* CurrentControl<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    template <typename scalar_type, typename index_type>
    void CurrentControl<scalar_type, index_type>::initializeMonitor()
    {
      using VariableT = typename ModelDataT::MonitorableVariables;

      monitor_->set(VariableT::xdq, 2, [this](IdxT axis)
                    { return y_.getData()[XD + axis]; });
      monitor_->set(VariableT::vf, 2, [this](IdxT axis)
                    { return y_.getData()[VFD + axis]; });
      monitor_->set(VariableT::mdq, 2, [this](IdxT axis)
                    { return y_.getData()[MD + axis]; });
    }
  } // namespace EMT
} // namespace GridKit
