/**
 * @file DcLinkControlImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an EMT DC-link voltage and reactive-power control.
 *
 * The model equations are in the `README.md` of this directory.
 */

#pragma once

#include <cmath>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/EMT/Component/Controller/DcLinkControl/DcLinkControl.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Constructor for a DC-link voltage and reactive-power control
     *
     * System sizes:
     * - Number of equations = 4
     * - Number of independent variables = 4
     */
    template <typename scalar_type, typename index_type>
    DcLinkControl<scalar_type, index_type>::DcLinkControl(const ModelDataT& data)
    {
      this->size_   = Utilities::enum_size<InternalVariablesT>();
      this->w_size_ = Utilities::enum_size<ExternalVariablesT>();

      this->buses_[DcLinkControlBuses::vpos]            = {.voltage = VPOS};
      this->buses_[DcLinkControlBuses::vneg]            = {.voltage = VNEG};
      this->inputs_[DcLinkControlSignalInputs::vref]    = {VREF, 1};
      this->inputs_[DcLinkControlSignalInputs::q]       = {Q, 1};
      this->inputs_[DcLinkControlSignalInputs::qref]    = {QREF, 1};
      this->outputs_[DcLinkControlSignalOutputs::ipcmd] = {IPCMD, 1};
      this->outputs_[DcLinkControlSignalOutputs::iqcmd] = {IQCMD, 1};

      initializeParameters(data);
      if (!data.monitored_variables.empty())
      {
        monitor_ = std::make_unique<MonitorT>(data);
        initializeMonitor();
      }
    }

    template <typename scalar_type, typename index_type>
    DcLinkControl<scalar_type, index_type>::~DcLinkControl() = default;

    template <typename scalar_type, typename index_type>
    void DcLinkControl<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using ParameterT    = typename ModelDataT::Parameters;
      using InitialValueT = typename ModelDataT::InitialValues;

      const Model::ParameterReader reader(data, "DcLinkControl");

      Kvp_  = reader.readReal(ParameterT::Kvp).value_or(Kvp_);
      Kvi_  = reader.readReal(ParameterT::Kvi).value_or(Kvi_);
      Kqp_  = reader.readReal(ParameterT::Kqp).value_or(Kqp_);
      Kqi_  = reader.readReal(ParameterT::Kqi).value_or(Kqi_);
      Imax_ = reader.readReal(ParameterT::Imax).value_or(Imax_);

      if (!data.initial_values.empty())
      {
        vref_  = requireInitialReal(data, InitialValueT::vref);
        q_     = requireInitialReal(data, InitialValueT::q);
        qref_  = requireInitialReal(data, InitialValueT::qref);
        ipcmd_ = requireInitialReal(data, InitialValueT::ipcmd);
        iqcmd_ = requireInitialReal(data, InitialValueT::iqcmd);
      }
    }

    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks DcLinkControl<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("DcLinkControl");
      bus_ports_.verify(checks, {1, 1});
      checks.check(Kvp_ > ZERO<RealT> && Kvi_ > ZERO<RealT>, "Kvp and Kvi must be positive");
      checks.check(Kqp_ > ZERO<RealT> && Kqi_ > ZERO<RealT>, "Kqp and Kqi must be positive");
      checks.check(Imax_ > ZERO<RealT>, "Imax must be positive");
      return checks;
    }

    /// Recover the integral states from the current orders at zero error.
    template <typename scalar_type, typename index_type>
    int DcLinkControl<scalar_type, index_type>::initialize()
    {
      auto* y = y_.getData();
      auto* w = w_.getData();

      w[VREF] = vref_;
      w[Q]    = q_;
      w[QREF] = qref_;

      yp_.setToZero();

      y[XV]    = ipcmd_;
      y[XQ]    = iqcmd_;
      y[IPCMD] = ipcmd_;
      y[IQCMD] = iqcmd_;

      return 0;
    }

    /// Internal residual
    template <typename scalar_type, typename index_type>
    template <typename value_type>
    [[gnu::always_inline]] inline int DcLinkControl<scalar_type, index_type>::evaluateInternalResidual(
        const value_type* y, const value_type* yp, const value_type* w, value_type* f) const
    {
      // A high DC-link voltage calls for more active current into the network
      const value_type ip = y[XV] + Kvp_ * (w[VPOS] - w[VNEG] - w[VREF]);
      const value_type iq = y[XQ] + Kqp_ * (w[QREF] - w[Q]);

      const value_type scale = std::sqrt(Math::max(ONE<RealT>, (ip * ip + iq * iq) / (Imax_ * Imax_)));

      // The integral states follow the limited orders
      f[XV]    = -yp[XV] + Kvi_ / Kvp_ * (y[IPCMD] - y[XV]);
      f[XQ]    = -yp[XQ] + Kqi_ / Kqp_ * (y[IQCMD] - y[XQ]);
      f[IPCMD] = -y[IPCMD] + ip / scale;
      f[IQCMD] = -y[IQCMD] + iq / scale;

      return 0;
    }

    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* DcLinkControl<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    template <typename scalar_type, typename index_type>
    void DcLinkControl<scalar_type, index_type>::initializeMonitor()
    {
      using VariableT = typename ModelDataT::MonitorableVariables;

      monitor_->set(VariableT::xv, [this]
                    { return y_.getData()[XV]; });
      monitor_->set(VariableT::xq, [this]
                    { return y_.getData()[XQ]; });
      monitor_->set(VariableT::ipcmd, [this]
                    { return y_.getData()[IPCMD]; });
      monitor_->set(VariableT::iqcmd, [this]
                    { return y_.getData()[IQCMD]; });
    }
  } // namespace EMT
} // namespace GridKit
