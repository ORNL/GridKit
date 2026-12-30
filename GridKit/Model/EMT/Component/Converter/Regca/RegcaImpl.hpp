/**
 * @file RegcaImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an EMT renewable energy generator/converter model.
 *
 * The model equations are in the `README.md` of this directory.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <numbers>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Constants.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/EMT/Component/Converter/Regca/Regca.hpp>
#include <GridKit/Model/EMT/Operators/Reference/ThreePhase.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Constructor for a renewable energy generator/converter model
     *
     * System sizes:
     * - Number of equations = 6
     * - Number of independent variables = 6
     */
    template <typename scalar_type, typename index_type>
    Regca<scalar_type, index_type>::Regca(const ModelDataT& data)
    {
      this->size_   = Utilities::enum_size<InternalVariablesT>();
      this->w_size_ = Utilities::enum_size<ExternalVariablesT>();
      this->h_size_ = Utilities::enum_size<CouplingTermsT>();

      this->buses_[RegcaBuses::bus]           = {.current = H_IA};
      this->inputs_[RegcaSignalInputs::vt]    = {VT, 1};
      this->inputs_[RegcaSignalInputs::theta] = {THETA, 1};
      this->inputs_[RegcaSignalInputs::ipcmd] = {IPCMD, 1};
      this->inputs_[RegcaSignalInputs::iqcmd] = {IQCMD, 1};
      this->outputs_[RegcaSignalOutputs::i]   = {IA, 3};

      initializeParameters(data);
      if (!data.monitored_variables.empty())
      {
        monitor_ = std::make_unique<MonitorT>(data);
        initializeMonitor();
      }
    }

    template <typename scalar_type, typename index_type>
    Regca<scalar_type, index_type>::~Regca() = default;

    template <typename scalar_type, typename index_type>
    void Regca<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using ParameterT    = typename ModelDataT::Parameters;
      using InitialValueT = typename ModelDataT::InitialValues;

      const Model::ParameterReader reader(data, "Regca");

      mva_    = reader.readReal(ParameterT::mva).value_or(mva_);
      Tg_     = reader.readReal(ParameterT::Tg).value_or(Tg_);
      TM_     = reader.readReal(ParameterT::TM).value_or(TM_);
      Rqmax_  = reader.readReal(ParameterT::Rqmax).value_or(Rqmax_);
      Rqmin_  = reader.readReal(ParameterT::Rqmin).value_or(Rqmin_);
      Rpmax_  = reader.readReal(ParameterT::Rpmax).value_or(Rpmax_);
      IL1_    = reader.readReal(ParameterT::IL1).value_or(IL1_);
      VL0_    = reader.readReal(ParameterT::VL0).value_or(VL0_);
      VL1_    = reader.readReal(ParameterT::VL1).value_or(VL1_);
      VA0_    = reader.readReal(ParameterT::VA0).value_or(VA0_);
      VA1_    = reader.readReal(ParameterT::VA1).value_or(VA1_);
      Vhvmax_ = reader.readReal(ParameterT::Vhvmax).value_or(Vhvmax_);
      Khv_    = reader.readReal(ParameterT::Khv).value_or(Khv_);
      Qmin_   = reader.readReal(ParameterT::Qmin).value_or(Qmin_);

      rq_max_on_ = static_cast<RealT>(Rqmax_ > ZERO<RealT>);
      rq_min_on_ = static_cast<RealT>(Rqmin_ < ZERO<RealT>);

      if (!data.initial_values.empty())
      {
        vt_    = requireInitialReal(data, InitialValueT::vt);
        theta_ = requireInitialReal(data, InitialValueT::theta);
        ipcmd_ = requireInitialReal(data, InitialValueT::ipcmd);
        iqcmd_ = requireInitialReal(data, InitialValueT::iqcmd);
        i_     = requireInitialValue(data, InitialValueT::i, 3);
      }
    }

    template <typename scalar_type, typename index_type>
    auto Regca<scalar_type, index_type>::peakCurrentBase() const -> RealT
    {
      const RealT voltage = bus_ports_[RegcaBuses::bus].baseVoltage();
      return std::sqrt(TWO<RealT> / THREE<RealT>) * MEGA<RealT> * mva_ / voltage;
    }

    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Regca<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Regca");
      bus_ports_.verify(checks, {3});
      checks.check(mva_ > ZERO<RealT>, "mva must be positive");
      checks.check(Tg_ > ZERO<RealT>, "Tg must be positive");
      checks.check(TM_ > ZERO<RealT>, "TM must be positive");
      checks.check(Rqmin_ <= ZERO<RealT> && ZERO<RealT> <= Rqmax_, "Rqmin <= 0 <= Rqmax is required");
      checks.check(Rpmax_ > ZERO<RealT>, "Rpmax must be positive");
      checks.check(IL1_ > ZERO<RealT>, "IL1 must be positive");
      checks.check(ZERO<RealT> <= VL0_ && VL0_ < VL1_, "0 <= VL0 < VL1 is required");
      checks.check(ZERO<RealT> <= VA0_ && VA0_ < VA1_, "0 <= VA0 < VA1 is required");
      checks.check(Vhvmax_ > ZERO<RealT>, "Vhvmax must be positive");
      checks.check(Khv_ >= ZERO<RealT>, "Khv must be nonnegative");
      checks.check(Qmin_ <= ZERO<RealT>, "Qmin must be nonpositive");
      checks.check(this->getPorts().in[RegcaSignalInputs::theta].connected(), "theta input signal must be assigned");
      return checks;
    }

    /**
     * @brief Restore the converter currents and the open control inputs.
     * @pre The bus and signal ports are bound.
     * @return 0 on success, negative for missing or unbalanced initial currents.
     */
    template <typename scalar_type, typename index_type>
    int Regca<scalar_type, index_type>::initialize()
    {
      yp_.setToZero();
      if (const int status = this->initializeVariables(IA, 3, i_))
      {
        return status;
      }

      if (i_.omega > ZERO<RealT>)
      {
        const auto [re, im] = i_.values.front();
        constexpr RealT s   = HALF<RealT> * std::numbers::sqrt3_v<RealT>;
        if (!i_.matches({i_.omega, {{re, im}, {-HALF<RealT> * re + s * im, -HALF<RealT> * im - s * re}, {-HALF<RealT> * re - s * im, -HALF<RealT> * im + s * re}}}))
        {
          Log::error() << "Regca: expected balanced current phasors\n";
          return -1;
        }
      }

      auto* w = w_.getData();
      if (!this->getPorts().in[RegcaSignalInputs::vt].connected())
      {
        w[VT] = vt_;
      }
      if (!this->getPorts().in[RegcaSignalInputs::ipcmd].connected())
      {
        w[IPCMD] = ipcmd_;
      }
      if (!this->getPorts().in[RegcaSignalInputs::iqcmd].connected())
      {
        w[IQCMD] = iqcmd_;
      }
      w_.setDataUpdated();

      auto*       y       = y_.getData();
      const auto  current = park(y + IA, theta_);
      const RealT peak    = peakCurrentBase();
      y[IL]               = Math::linseg(vt_, VL0_, VL1_, IL1_);
      y[IP]               = current.d / peak;
      y[IQ]               = -current.q / peak;
      return y_.setDataUpdated();
    }

    /// Set the per unit tolerances, those of the phase currents from the system power base and the bus base voltage.
    template <typename scalar_type, typename index_type>
    int Regca<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      const auto& bus = bus_ports_[RegcaBuses::bus];
      abs_tol_.setToConst(rel_tol);
      std::fill_n(abs_tol_.getData() + IA, 3, rel_tol * this->va_system_base_ / bus.baseVoltage());
      return abs_tol_.setDataUpdated();
    }

    /**
     * @brief Evaluate the current controls and the three phase injections.
     * @tparam value_type Scalar used to evaluate the residual.
     * @param[in] y Ceiling, active and reactive currents, and phase currents.
     * @param[in] yp Time derivatives of the internal variables.
     * @param[in] w Terminal voltage, angle and current orders.
     * @param[out] f Residuals in internal variable order.
     * @return 0 on success.
     */
    template <typename scalar_type, typename index_type>
    template <typename value_type>
    [[gnu::always_inline]] inline int Regca<scalar_type, index_type>::evaluateInternalResidual(
        const value_type* y, const value_type* yp, const value_type* w, value_type* f) const
    {
      const RealT      scale = this->va_system_base_ / (MEGA<RealT> * mva_);
      const RealT      peak  = peakCurrentBase();
      const value_type vt    = w[VT];
      const value_type ipcmd = scale * w[IPCMD];
      const value_type iqcmd = scale * w[IQCMD];

      const value_type target    = Math::linseg(vt, VL0_, VL1_, IL1_);
      const value_type available = y[IL] * Math::linseg(vt, VA0_, VA1_, ONE<RealT>);
      const value_type absorbed  = Khv_ * Math::ramp(vt - Vhvmax_);
      // Keep both inputs in the sparse derivative even when one limit is active.
      const value_type ip_order  = HALF<RealT> * (ipcmd + available - std::abs(ipcmd - available));
      const value_type floor     = HALF<RealT> * (iqcmd + Qmin_ - std::abs(iqcmd - Qmin_));
      const value_type iq_order  = HALF<RealT> * (iqcmd - absorbed + floor + std::abs(iqcmd - absorbed - floor));
      const value_type iq_rate   = (iq_order - y[IQ]) / Tg_;

      // Active and reactive current in stationary coordinates
      const value_type c     = std::cos(w[THETA]);
      const value_type s     = std::sin(w[THETA]);
      const value_type alpha = y[IP] * c + y[IQ] * s;
      const value_type beta  = y[IP] * s - y[IQ] * c;

      f[IL] = -yp[IL] + Math::min((target - y[IL]) / TM_, Rpmax_);
      f[IP] = -yp[IP] + (ip_order - y[IP]) / Tg_;
      f[IQ] = -yp[IQ] + iq_rate + rq_max_on_ * (Math::min(iq_rate, Rqmax_) - iq_rate) + rq_min_on_ * (Math::max(iq_rate, Rqmin_) - iq_rate);
      f[IA] = -y[IA] + peak * alpha;
      f[IB] = -y[IB] - peak * (alpha - std::numbers::sqrt3_v<RealT> * beta) / TWO<RealT>;
      f[IC] = -y[IC] - peak * (alpha + std::numbers::sqrt3_v<RealT> * beta) / TWO<RealT>;

      return 0;
    }

    /// Add the three phase currents to the bus balances in terminal order.
    template <typename scalar_type, typename index_type>
    template <typename value_type>
    [[gnu::always_inline]] inline int Regca<scalar_type, index_type>::evaluateCouplingResidual(
        const value_type* y, [[maybe_unused]] const value_type* yp, [[maybe_unused]] const value_type* w, value_type* h) const
    {
      h[H_IA] = y[IA];
      h[H_IB] = y[IB];
      h[H_IC] = y[IC];
      return 0;
    }

    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* Regca<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    template <typename scalar_type, typename index_type>
    void Regca<scalar_type, index_type>::initializeMonitor()
    {
      using VariableT = typename ModelDataT::MonitorableVariables;

      monitor_->set(VariableT::il, [this]
                    { return y_.getData()[IL] * (MEGA<RealT> * mva_ / this->va_system_base_); });
      monitor_->set(VariableT::ip, [this]
                    { return y_.getData()[IP] * (MEGA<RealT> * mva_ / this->va_system_base_); });
      monitor_->set(VariableT::iq, [this]
                    { return y_.getData()[IQ] * (MEGA<RealT> * mva_ / this->va_system_base_); });
      monitor_->set(VariableT::i, 3, [this](IdxT phase)
                    { return y_.getData()[IA + phase]; });
    }
  } // namespace EMT
} // namespace GridKit
