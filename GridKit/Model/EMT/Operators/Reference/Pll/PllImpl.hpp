/**
 * @file PllImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an EMT phase-locked loop.
 *
 * The model equations are in the `README.md` of this directory.
 */

#pragma once

#include <numbers>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/EMT/Operators/Reference/Pll/Pll.hpp>
#include <GridKit/Model/EMT/Operators/Reference/ThreePhase.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Construct a three-phase phase-locked loop.
     * @param[in] data Loop gains and device identity.
     */
    template <typename scalar_type, typename index_type>
    Pll<scalar_type, index_type>::Pll(const ModelDataT& data)
      : monitor_(std::make_unique<MonitorT>(data))
    {
      initializeParameters(data);

      this->size_                             = Utilities::enum_size<InternalVariablesT>();
      this->w_size_                           = Utilities::enum_size<ExternalVariablesT>();
      this->buses_[PllBuses::bus]             = {.voltage = VA};
      this->outputs_[PllSignalOutputs::theta] = {THETA, 1};
      this->outputs_[PllSignalOutputs::omega] = {OMEGA, 1};

      initializeMonitor();
    }

    template <typename scalar_type, typename index_type>
    Pll<scalar_type, index_type>::~Pll() = default;

    /**
     * @brief Read the loop gains.
     * @param[in] data Model data in terminal order.
     */
    template <typename scalar_type, typename index_type>
    void Pll<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using ParameterT = typename ModelDataT::Parameters;

      const Model::ParameterReader reader(data, "Pll");

      kp_ = reader.readReal(ParameterT::Kp).value_or(kp_);
      ki_ = reader.readReal(ParameterT::Ki).value_or(ki_);
    }

    /// Read the supplied measurements before allocation.
    template <typename scalar_type, typename index_type>
    void Pll<scalar_type, index_type>::setInitialValues(const DeviceState<RealT>& state)
    {
      using InitialValueT = typename ModelDataT::InitialValues;
      const Model::InitialValueReader<ModelDataT, DeviceState<RealT>> values(state, MANIFEST);

      theta_ = requireInitialReal(values, InitialValueT::theta);
      omega_ = requireInitialReal(values, InitialValueT::omega);
    }

    /// Check the terminal width and loop gains.
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Pll<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Pll");
      bus_ports_.verify(checks, {3});
      checks.check(kp_ > ZERO<RealT>, "Kp must be positive");
      checks.check(ki_ > ZERO<RealT>, "Ki must be positive");
      return checks;
    }

    /**
     * @brief Initialize the phase-locked loop from its supplied measurements.
     * @pre The device is bound and the state has been supplied.
     * @return 0 on success, negative for missing or inconsistent initial values.
     */
    template <typename scalar_type, typename index_type>
    int Pll<scalar_type, index_type>::initialize()
    {
      if (!theta_)
      {
        Log::error() << "Pll: missing initial values\n";
        return -1;
      }

      const RealT omega_base = TWO<RealT> * std::numbers::pi_v<RealT> * this->freq_system_base_;
      auto*       y          = y_.getData();
      auto*       yp         = yp_.getData();

      yp_.setToZero();

      y[THETA]  = *theta_;
      y[X]      = omega_ - omega_base;
      y[OMEGA]  = omega_;
      yp[THETA] = omega_;
      y_.setDataUpdated();
      return yp_.setDataUpdated();
    }

    /**
     * @brief Scale frequency tolerances by the system angular frequency.
     * @param[in] rel_tol Relative solver tolerance.
     * @return Status of the tolerance vector update.
     */
    template <typename scalar_type, typename index_type>
    int Pll<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      const RealT omega_base = TWO<RealT> * std::numbers::pi_v<RealT> * this->freq_system_base_;

      auto* abs_tol = abs_tol_.getData();

      abs_tol[THETA] = rel_tol;
      abs_tol[X]     = rel_tol * omega_base;
      abs_tol[OMEGA] = rel_tol * omega_base;
      return abs_tol_.setDataUpdated();
    }

    /**
     * @brief Evaluate the phase-locked loop equations.
     * @tparam value_type Scalar used to evaluate the residual.
     * @param[in] y Angle, integrator state and frequency.
     * @param[in] yp Time derivatives of y.
     * @param[in] w Bus voltages in terminal order.
     * @param[out] f Residuals in internal variable order.
     * @return 0 on success.
     */
    template <typename scalar_type, typename index_type>
    template <typename value_type>
    [[gnu::always_inline]] inline int Pll<scalar_type, index_type>::evaluateInternalResidual(
        const value_type* y, const value_type* yp, const value_type* w, value_type* f) const
    {
      const RealT omega_base = TWO<RealT> * std::numbers::pi_v<RealT> * this->freq_system_base_;

      const value_type vq = park(w + VA, y[THETA]).q;

      f[THETA] = -yp[THETA] + y[OMEGA];
      f[X]     = -yp[X] + ki_ * vq;
      f[OMEGA] = -y[OMEGA] + omega_base + kp_ * vq + y[X];

      return 0;
    }

    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* Pll<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    template <typename scalar_type, typename index_type>
    void Pll<scalar_type, index_type>::initializeMonitor()
    {
      using VariableT = typename ModelDataT::MonitorableVariables;

      monitor_->set(VariableT::theta, [this]
                    { return y_.getData()[THETA]; });
      monitor_->set(VariableT::x, [this]
                    { return y_.getData()[X]; });
      monitor_->set(VariableT::omega, [this]
                    { return y_.getData()[OMEGA]; });
    }
  } // namespace EMT
} // namespace GridKit
