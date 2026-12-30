/**
 * @file PmuImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an EMT phasor measurement unit.
 *
 * The model equations are in the `README.md` of this directory.
 */

#pragma once

#include <array>
#include <cmath>
#include <numbers>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/EMT/Operators/Reference/Pmu/Pmu.hpp>
#include <GridKit/Model/EMT/Operators/Reference/ThreePhase.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Construct a three-phase phasor measurement unit.
     * @param[in] data Gains, operating point and requested monitors.
     */
    template <typename scalar_type, typename index_type>
    Pmu<scalar_type, index_type>::Pmu(const ModelDataT& data)
    {
      initializeParameters(data);

      this->size_                             = Utilities::enum_size<InternalVariablesT>();
      this->w_size_                           = Utilities::enum_size<ExternalVariablesT>();
      this->buses_[PmuBuses::bus]             = {.voltage = VA};
      this->inputs_[PmuSignalInputs::i]       = {IA, 3};
      this->outputs_[PmuSignalOutputs::vrms]  = {VRMS, 1};
      this->outputs_[PmuSignalOutputs::theta] = {THETA, 1};
      this->outputs_[PmuSignalOutputs::omega] = {OMEGA, 1};
      this->outputs_[PmuSignalOutputs::freq]  = {FREQ, 1};
      this->outputs_[PmuSignalOutputs::p]     = {P, 1};
      this->outputs_[PmuSignalOutputs::q]     = {Q, 1};

      if (!data.monitored_variables.empty())
      {
        monitor_ = std::make_unique<MonitorT>(data);
        initializeMonitor();
      }
    }

    template <typename scalar_type, typename index_type>
    Pmu<scalar_type, index_type>::~Pmu() = default;

    /**
     * @brief Read the loop gains and any supplied initial values.
     * @param[in] data Model data in terminal order.
     */
    template <typename scalar_type, typename index_type>
    void Pmu<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using ParameterT    = typename ModelDataT::Parameters;
      using InitialValueT = typename ModelDataT::InitialValues;

      const Model::ParameterReader reader(data, "Pmu");

      kp_ = reader.readReal(ParameterT::Kp).value_or(kp_);
      ki_ = reader.readReal(ParameterT::Ki).value_or(ki_);

      if (!data.initial_values.empty())
      {
        i_     = requireInitialValue(data, InitialValueT::i, 3);
        vrms_  = requireInitialReal(data, InitialValueT::vrms);
        theta_ = requireInitialReal(data, InitialValueT::theta);
        omega_ = requireInitialReal(data, InitialValueT::omega);
        freq_  = requireInitialReal(data, InitialValueT::freq);
        p_     = requireInitialReal(data, InitialValueT::p);
        q_     = requireInitialReal(data, InitialValueT::q);
      }
    }

    /// Check the terminal width and loop gains.
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Pmu<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Pmu");
      bus_ports_.verify(checks, {3});
      checks.check(kp_ > ZERO<RealT>, "Kp must be positive");
      checks.check(ki_ > ZERO<RealT>, "Ki must be positive");
      return checks;
    }

    /**
     * @brief Initialize the phasor measurement unit from its supplied measurements.
     * @pre The device is bound and the state has been supplied.
     * @return 0 on success, negative for missing or inconsistent initial values.
     */
    template <typename scalar_type, typename index_type>
    int Pmu<scalar_type, index_type>::initialize()
    {
      if (i_.omega != ZERO<RealT> && !this->getPorts().in[PmuSignalInputs::i].connected())
      {
        Log::error() << "Pmu: an open current input requires constant values\n";
        return -1;
      }
      const RealT omega_base = TWO<RealT> * std::numbers::pi_v<RealT> * this->freq_system_base_;

      auto* y  = y_.getData();
      auto* yp = yp_.getData();
      auto* w  = this->w_.getData();

      const auto v_base = bus_ports_[PmuBuses::bus].baseVoltage();
      const auto v      = bus_ports_[PmuBuses::bus].initialVoltage();
      if (i_.values.size() != 3 || v.values.size() != 3 || vrms_ < ZERO<RealT>)
      {
        return -1;
      }
      std::array<RealT, 3> vi, ii;
      for (size_t k = 0; k < 3; ++k)
      {
        w[VA + k] = v.values[k][0];
        w[IA + k] = i_.values[k][0];
        vi[k]     = v.values[k][1];
        ii[k]     = i_.values[k][1];
      }
      const auto voltage = park(w + VA, theta_);
      const auto imag    = park(vi.data(), theta_);
      if (std::abs(voltage.q + imag.d) > INITIAL_STATE_TOLERANCE<RealT> * v_base
          || (v.omega != ZERO<RealT> && vrms_ > ZERO<RealT> && std::abs(v.omega - omega_) > INITIAL_STATE_TOLERANCE<RealT> * omega_base))
      {
        return -1;
      }

      yp_.setToZero();

      y[VMS]    = vrms_ * vrms_;
      y[P]      = p_;
      y[Q]      = q_;
      y[THETA]  = theta_;
      y[X]      = omega_ - omega_base - kp_ * voltage.q;
      y[VRMS]   = vrms_;
      y[OMEGA]  = omega_;
      y[FREQ]   = freq_;
      yp[THETA] = omega_;
      yp[X]     = ki_ * voltage.q;

      if (v.omega != ZERO<RealT>)
      {
        // Twice the base frequency times the instantaneous ripple about the cycle mean.
        const auto current    = park(w + IA, theta_);
        const auto quadrature = park(ii.data(), theta_);
        const auto dot        = [](auto a, auto b)
        { return a.d * b.d + a.q * b.q; };
        const auto reactive = [](auto a, auto b)
        { return a.q * b.d - a.d * b.q; };
        const RealT rate = THREE<RealT> * HALF<RealT> * this->freq_system_base_;
        yp[VMS]          = rate * (dot(voltage, voltage) - dot(imag, imag)) / (v_base * v_base);
        yp[P]            = rate * (dot(voltage, current) - dot(imag, quadrature)) / this->va_system_base_;
        yp[Q]            = rate * (reactive(voltage, current) - reactive(imag, quadrature)) / this->va_system_base_;
      }
      this->w_.setDataUpdated();
      y_.setDataUpdated();
      return yp_.setDataUpdated();
    }

    /**
     * @brief Scale frequency tolerances by the system angular frequency.
     * The mean-square voltage uses the square of the voltage tolerance.
     * @param[in] rel_tol Relative solver tolerance.
     * @return Status of the tolerance vector update.
     */
    template <typename scalar_type, typename index_type>
    int Pmu<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      const RealT omega_base = TWO<RealT> * std::numbers::pi_v<RealT> * this->freq_system_base_;

      auto* abs_tol = abs_tol_.getData();

      abs_tol[VMS]   = rel_tol * rel_tol;
      abs_tol[P]     = rel_tol;
      abs_tol[Q]     = rel_tol;
      abs_tol[THETA] = rel_tol;
      abs_tol[X]     = rel_tol * omega_base;
      abs_tol[VRMS]  = rel_tol;
      abs_tol[OMEGA] = rel_tol * omega_base;
      abs_tol[FREQ]  = rel_tol;
      return abs_tol_.setDataUpdated();
    }

    /**
     * @brief Evaluate the phasor measurement unit equations.
     * @tparam value_type Scalar used to evaluate the residual.
     * @param[in] y Filtered voltage and powers, loop states, RMS voltage and frequency.
     * @param[in] yp Time derivatives of y.
     * @param[in] w Bus voltages followed by measured currents, in phase order.
     * @param[out] f Residuals in internal variable order.
     * @return 0 on success.
     */
    template <typename scalar_type, typename index_type>
    template <typename value_type>
    [[gnu::always_inline]] inline int Pmu<scalar_type, index_type>::evaluateInternalResidual(
        const value_type* y, const value_type* yp, const value_type* w, value_type* f) const
    {
      const RealT rate       = TWO<RealT> * this->freq_system_base_;
      const RealT omega_base = TWO<RealT> * std::numbers::pi_v<RealT> * this->freq_system_base_;

      const RealT      v_base = bus_ports_[PmuBuses::bus].baseVoltage();
      const value_type v_mean = (w[VA] + w[VB] + w[VC]) / THREE<RealT>;
      const value_type va     = w[VA] - v_mean;
      const value_type vb     = w[VB] - v_mean;
      const value_type vc     = w[VC] - v_mean;

      const value_type squared = (va * va + vb * vb + vc * vc) / (v_base * v_base);
      const value_type p       = (va * w[IA] + vb * w[IB] + vc * w[IC]) / this->va_system_base_;
      const value_type q       = ((vb - vc) * w[IA] + (vc - va) * w[IB] + (va - vb) * w[IC])
                           / (std::numbers::sqrt3_v<RealT> * this->va_system_base_);

      const value_type vq = park(w + VA, y[THETA]).q;

      // Keep the VMS entry with a zero derivative on a dead bus.
      value_type vrms = ZERO<RealT> * y[VMS];
      if (y[VMS] > ZERO<RealT>)
      {
        vrms = std::sqrt(y[VMS]);
      }

      f[VMS]   = -yp[VMS] + rate * (squared - y[VMS]);
      f[P]     = -yp[P] + rate * (p - y[P]);
      f[Q]     = -yp[Q] + rate * (q - y[Q]);
      f[THETA] = -yp[THETA] + y[OMEGA];
      f[X]     = -yp[X] + ki_ * vq;
      f[VRMS]  = -y[VRMS] + vrms;
      f[OMEGA] = -y[OMEGA] + omega_base + kp_ * vq + y[X];
      f[FREQ]  = -y[FREQ] + y[OMEGA] / omega_base;

      return 0;
    }

    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* Pmu<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    template <typename scalar_type, typename index_type>
    void Pmu<scalar_type, index_type>::initializeMonitor()
    {
      using VariableT = typename ModelDataT::MonitorableVariables;

      monitor_->set(VariableT::vms, [this]
                    { return y_.getData()[VMS]; });
      monitor_->set(VariableT::p, [this]
                    { return y_.getData()[P]; });
      monitor_->set(VariableT::q, [this]
                    { return y_.getData()[Q]; });
      monitor_->set(VariableT::theta, [this]
                    { return y_.getData()[THETA]; });
      monitor_->set(VariableT::x, [this]
                    { return y_.getData()[X]; });
      monitor_->set(VariableT::vrms, [this]
                    { return y_.getData()[VRMS]; });
      monitor_->set(VariableT::omega, [this]
                    { return y_.getData()[OMEGA]; });
      monitor_->set(VariableT::freq, [this]
                    { return y_.getData()[FREQ]; });
    }
  } // namespace EMT
} // namespace GridKit
