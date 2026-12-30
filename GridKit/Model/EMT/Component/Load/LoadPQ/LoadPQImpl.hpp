/**
 * @file LoadPQImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an EMT constant-power load.
 *
 * The model equations are in the `README.md` of this directory.
 */

#pragma once

#include <numbers>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/EMT/Component/Load/LoadPQ/LoadPQ.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Constructor for a constant-power load
     *
     * System sizes:
     * - Number of equations = 4
     * - Number of independent variables = 4
     */
    template <typename scalar_type, typename index_type>
    LoadPQ<scalar_type, index_type>::LoadPQ(const ModelDataT& data)
    {
      this->size_   = Utilities::enum_size<InternalVariablesT>();
      this->w_size_ = Utilities::enum_size<ExternalVariablesT>();
      this->h_size_ = Utilities::enum_size<CouplingTermsT>();

      this->buses_[LoadPQBuses::bus] = {.voltage = VA, .current = H_IA};

      initializeParameters(data);
      if (!data.monitored_variables.empty())
      {
        monitor_ = std::make_unique<MonitorT>(data);
        initializeMonitor();
      }
    }

    template <typename scalar_type, typename index_type>
    LoadPQ<scalar_type, index_type>::~LoadPQ() = default;

    template <typename scalar_type, typename index_type>
    void LoadPQ<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using ParameterT    = typename ModelDataT::Parameters;
      using InitialValueT = typename ModelDataT::InitialValues;

      const Model::ParameterReader reader(data, "LoadPQ");

      P_    = reader.readReal(ParameterT::P).value_or(P_);
      Q_    = reader.readReal(ParameterT::Q).value_or(Q_);
      Vmin_ = reader.readReal(ParameterT::Vmin).value_or(Vmin_);
      Tv_   = reader.readReal(ParameterT::Tv).value_or(Tv_);

      if (!data.initial_values.empty())
      {
        i_ = requireInitialValue(data, InitialValueT::i, 3);
      }
    }

    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks LoadPQ<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("LoadPQ");
      bus_ports_.verify(checks, {3});
      checks.check(Vmin_ > ZERO<RealT>, "Vmin must be positive");
      checks.check(Tv_ > ZERO<RealT>, "Tv must be positive");
      return checks;
    }

    /// Initialize the measured voltage and its derivative from the phasors of the bus voltage.
    template <typename scalar_type, typename index_type>
    int LoadPQ<scalar_type, index_type>::initialize()
    {
      if (this->initializeVariables(IA, 3, i_) != 0)
      {
        return 1;
      }

      const auto  v     = bus_ports_[LoadPQBuses::bus].initialVoltage().values;
      const RealT v0_re = (v[0][0] + v[1][0] + v[2][0]) / THREE<RealT>;
      const RealT v0_im = (v[0][1] + v[1][1] + v[2][1]) / THREE<RealT>;

      // Square of the voltage, its mean over a cycle and its present value
      RealT mean    = ZERO<RealT>;
      RealT present = ZERO<RealT>;
      for (const auto& [re, im] : v)
      {
        mean    += HALF<RealT> * ((re - v0_re) * (re - v0_re) + (im - v0_im) * (im - v0_im)) / (Vmin_ * Vmin_);
        present += (re - v0_re) * (re - v0_re) / (Vmin_ * Vmin_);
      }
      y_.getData()[VMS]  = mean;
      yp_.getData()[VMS] = (present - mean) / Tv_;

      return 0;
    }

    /// Set the tolerances from the system power base and the bus base voltage.
    template <typename scalar_type, typename index_type>
    int LoadPQ<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      const RealT v_base = bus_ports_[LoadPQBuses::bus].baseVoltage();
      abs_tol_.setToConst(rel_tol * this->va_system_base_ / v_base);
      abs_tol_.getData()[VMS] = rel_tol * v_base * v_base / (Vmin_ * Vmin_);
      return 0;
    }

    /// Internal residual
    template <typename scalar_type, typename index_type>
    template <typename value_type>
    [[gnu::always_inline]] inline int LoadPQ<scalar_type, index_type>::evaluateInternalResidual(
        const value_type* y, const value_type* yp, const value_type* w, value_type* f) const
    {
      // The load has no neutral, so it draws no zero-sequence current
      const value_type v0 = (w[VA] + w[VB] + w[VC]) / THREE<RealT>;
      const value_type va = w[VA] - v0;
      const value_type vb = w[VB] - v0;
      const value_type vc = w[VC] - v0;

      const RealT      v2_min = Vmin_ * Vmin_;
      const value_type v2     = v2_min * Math::max(y[VMS], ONE<RealT>);

      f[IA]  = -y[IA] - (P_ * va + Q_ * (vb - vc) / std::numbers::sqrt3_v<RealT>) / v2;
      f[IB]  = -y[IB] - (P_ * vb + Q_ * (vc - va) / std::numbers::sqrt3_v<RealT>) / v2;
      f[IC]  = -y[IC] - (P_ * vc + Q_ * (va - vb) / std::numbers::sqrt3_v<RealT>) / v2;
      f[VMS] = -yp[VMS] + ((va * va + vb * vb + vc * vc) / v2_min - y[VMS]) / Tv_;

      return 0;
    }

    /// Coupling residual, the phase currents
    template <typename scalar_type, typename index_type>
    template <typename value_type>
    [[gnu::always_inline]] inline int LoadPQ<scalar_type, index_type>::evaluateCouplingResidual(
        const value_type* y, [[maybe_unused]] const value_type* yp, [[maybe_unused]] const value_type* w, value_type* h) const
    {
      h[H_IA] = y[IA];
      h[H_IB] = y[IB];
      h[H_IC] = y[IC];
      return 0;
    }

    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* LoadPQ<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    template <typename scalar_type, typename index_type>
    void LoadPQ<scalar_type, index_type>::initializeMonitor()
    {
      using VariableT = typename ModelDataT::MonitorableVariables;

      monitor_->set(VariableT::i, 3, [this](IdxT phase)
                    { return y_.getData()[IA + phase]; });
      monitor_->set(VariableT::vms, [this]
                    { return Vmin_ * Vmin_ * y_.getData()[VMS]; });
    }
  } // namespace EMT
} // namespace GridKit
