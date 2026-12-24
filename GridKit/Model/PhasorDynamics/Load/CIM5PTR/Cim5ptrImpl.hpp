/**
 * @file Cim5ptrImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the CIM5PTR load model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>
#include <limits>
#include <numbers>
#include <numeric>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Load/CIM5PTR/Cim5ptr.hpp>
#include <GridKit/Model/PhasorDynamics/Load/CIM5PTR/Cim5ptrData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    using Log = ::GridKit::Utilities::Logger;

    /**
     * @brief Construct a CIM5PTR load from model data
     *
     * @param[in] data Parameters and monitored-variable selections.
     */
    template <typename scalar_type, typename index_type>
    Cim5ptr<scalar_type, index_type>::Cim5ptr(const ModelDataT& data)
      : monitor_(std::make_unique<MonitorT>(data))
    {
      initializeParameters(data);
      initializeMonitor();
      size_ = static_cast<IdxT>(Utilities::enum_size<Cim5ptrInternalVariables>());
    }

    template <typename scalar_type, typename index_type>
    Cim5ptr<scalar_type, index_type>::~Cim5ptr()
    {
    }

    /**
     * @brief Set the component ID
     */
    template <typename scalar_type, typename index_type>
    int Cim5ptr<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
    {
      gridkit_component_id_ = component_id;
      return 0;
    }

    /**
     * @brief Allocate the model vectors
     */
    template <typename scalar_type, typename index_type>
    int Cim5ptr<scalar_type, index_type>::allocate()
    {
      if (!allocated_)
      {
        this->allocateVectors(size_);
      }
      auto size = static_cast<size_t>(size_);

      tag_.assign(size, false);
      variable_indices_.resize(size);
      residual_indices_.resize(size);

      wb_.resize(2);
      wb_.setToZero();
      h_.resize(2);
      h_.setToZero();

      const auto signal_size = Utilities::enum_size<Cim5ptrExternalVariables>();
      ws_.resize(static_cast<IdxT>(signal_size));
      ws_.setToZero();
      ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

      for (IdxT j = 0; j < size_; ++j)
      {
        this->setVariableIndex(j, j);
        this->setResidualIndex(j, j);
      }

      allocated_ = true;
      return 0;
    }

    /**
     * @brief Validate the CIM5PTR configuration
     *
     * Operating-point feasibility is checked by initialize().
     *
     * @return The configuration checks; passed() when valid.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Cim5ptr<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Cim5ptr");

      bus_ports_.verify(checks);

      checks.check(Xa_ > ZERO<RealT> && Xm_ > ZERO<RealT> && X1_ > ZERO<RealT> && R1_ > ZERO<RealT>, "Xa, Xm, X1, and R1 must be positive");
      checks.check((R2_ > ZERO<RealT> && X2_ > ZERO<RealT>) || (R2_ == ZERO<RealT> && X2_ == ZERO<RealT>), "R2 and X2 must both be positive or both be zero");
      checks.check(H_ > ZERO<RealT>, "H must be positive");
      checks.check(MBase_ > ZERO<RealT> || LF_ > ZERO<RealT>, "LF must be positive when MBase is zero");
      checks.check(V2off_ < V1off_, "V2off must be less than V1off");
      checks.check(V1on_ == V1off_ && V2on_ == V2off_, "V1on must equal V1off and V2on must equal V2off; a separate reconnection curve is not modeled");
      checks.check(Frecon_ == ONE<RealT>, "Frecon must be 1; partial reconnection is not modeled");

      auto check_attached_signal = [&]<Cim5ptrSignalInputs variable>(const char* name)
      {
        if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
        {
          checks.fail(std::format("{} signal attached with no linked source", name));
        }
      };

      check_attached_signal.template operator()<Cim5ptrSignalInputs::freq>("freq");

      return checks;
    }

    /**
     * @brief Initialize the steady state from the terminal current
     *
     * @return Zero on success; nonzero when the configuration or operating point is rejected.
     */
    template <typename scalar_type, typename index_type>
    int Cim5ptr<scalar_type, index_type>::initialize()
    {
      const auto OMEGA = static_cast<size_t>(Cim5ptrInternalVariables::OMEGA);
      const auto EPR   = static_cast<size_t>(Cim5ptrInternalVariables::EPR);
      const auto EPI   = static_cast<size_t>(Cim5ptrInternalVariables::EPI);
      const auto EKR   = static_cast<size_t>(Cim5ptrInternalVariables::EKR);
      const auto EKI   = static_cast<size_t>(Cim5ptrInternalVariables::EKI);
      const auto VM    = static_cast<size_t>(Cim5ptrInternalVariables::VM);
      const auto FRAC  = static_cast<size_t>(Cim5ptrInternalVariables::FRAC);
      const auto MIR   = static_cast<size_t>(Cim5ptrInternalVariables::MIR);
      const auto MII   = static_cast<size_t>(Cim5ptrInternalVariables::MII);
      const auto IR    = static_cast<size_t>(Cim5ptrInternalVariables::IR);
      const auto II    = static_cast<size_t>(Cim5ptrInternalVariables::II);

      bool ret = this->verifyAndLog();
      if (!ret)
      {
        Log::error() << "Cim5ptr: cannot initialize with invalid configuration\n";
        return 1;
      }

      auto* y = y_.getData();

      const RealT vr = static_cast<RealT>(Vr());
      const RealT vi = static_cast<RealT>(Vi());
      const RealT ec = std::sqrt(vr * vr + vi * vi);
      const RealT ir = ir_;
      const RealT ii = ii_;

      if (auto port = ports_.in.template get<Cim5ptrSignalInputs::freq>())
      {
        freq_set_ = static_cast<RealT>(port.readSignal());
      }

      const RealT freq = static_cast<RealT>(freq_set_);

      ret = std::isfinite(vr) && std::isfinite(vi) && std::isfinite(ir) && std::isfinite(ii) && std::isfinite(freq);
      if (!ret)
      {
        Log::error() << "Cim5ptr: initial values must be finite\n";
        return 1;
      }

      ret = ec > ZERO<RealT>;
      if (!ret)
      {
        Log::error() << "Cim5ptr: initial bus voltage must be nonzero\n";
        return 1;
      }

      ret = ec > V1off_;
      if (!ret)
      {
        Log::error() << "Cim5ptr: initial terminal voltage must exceed V1off\n";
        return 1;
      }

      const RealT vm   = ec;
      const RealT frac = Math::linseg(vm, V2off_, V1off_, ONE<RealT>);
      const RealT p    = -(vr * ir + vi * ii);

      ret = p > ZERO<RealT>;
      if (!ret)
      {
        Log::error() << "Cim5ptr: initial active power must be drawn from the bus\n";
        return 1;
      }

      RealT mbase = MBase_ * static_cast<RealT>(1.0e6);
      if (mbase == ZERO<RealT>)
      {
        mbase = p * va_system_base_ / LF_;
      }
      this->setComponentBase(mbase);

      const RealT load = this->toComponentBase(p) / frac;
      const RealT b1   = ONE<RealT> / R1_;
      RealT       b2{ZERO<RealT>};
      if (R2_ > ZERO<RealT>)
      {
        b2 = ONE<RealT> / R2_;
      }

      RealT mir{ZERO<RealT>};
      RealT mii{ZERO<RealT>};
      RealT emr{ZERO<RealT>};
      RealT emi{ZERO<RealT>};

      // Solve the steady-state circuit and return the active power
      auto power = [&](RealT slip) -> RealT
      {
        const RealT g1 = slip * b1 / (ONE<RealT> + slip * slip * X1_ * X1_ * b1 * b1);
        const RealT g2 = slip * b2 / (ONE<RealT> + slip * slip * X2_ * X2_ * b2 * b2);
        const RealT gr = g1 + g2;
        const RealT gi = -(ONE<RealT> / Xm_ + slip * (X1_ * b1 * g1 + X2_ * b2 * g2));
        const RealT xq = Lpp_ - freq * dLpp_;
        const RealT zr = freq + Ra_ * gr - xq * gi;
        const RealT zi = Ra_ * gi + xq * gr;
        const RealT z2 = zr * zr + zi * zi;

        emr = (vr * zr + vi * zi) / z2;
        emi = (vi * zr - vr * zi) / z2;
        mir = emr * gr - emi * gi;
        mii = emr * gi + emi * gr;
        return vr * mir + vi * mii;
      };

      ret = power(ZERO<RealT>) < load;
      if (!ret)
      {
        Log::error() << "Cim5ptr: initial active power must exceed the no-load loss\n";
        return 1;
      }

      constexpr RealT step  = static_cast<RealT>(1.0e-3);
      RealT           upper = step;
      while (upper < ONE<RealT> && power(upper) < load)
      {
        upper += step;
      }

      ret = upper < ONE<RealT>;
      if (!ret)
      {
        Log::error() << "Cim5ptr: initial active power must not exceed the pull-out power\n";
        return 1;
      }

      const RealT slip = bisect(upper - step, upper, [&](RealT value)
                                { return power(value) - load; });
      power(slip);

      // Rotor voltages behind the air gap
      const RealT a1  = slip * X1_ * b1;
      const RealT k1  = Xm_ / ((Xm_ + X1_) * (ONE<RealT> + a1 * a1));
      const RealT epr = k1 * (emr + a1 * emi);
      const RealT epi = k1 * (emi - a1 * emr);
      const RealT a2  = slip * tau2_;
      const RealT k2  = ONE<RealT> / (ONE<RealT> + a2 * a2);
      const RealT esr = epr - dLp_ * mii;
      const RealT esi = epi + dLp_ * mir;
      const RealT ekr = k2 * (esr + a2 * esi);
      const RealT eki = k2 * (esi - a2 * esr);

      Bsh_              = ((vi * mir - vr * mii) + this->toComponentBase(vi * ir - vr * ii) / frac) / (ec * ec);
      Tload_            = ((c1_ * epr + c2_ * ekr) * mir + (c1_ * epi + c2_ * eki) * mii) / std::pow(ONE<RealT> - slip, Etrq_);
      const RealT omega = -slip;

      y[OMEGA] = omega;
      y[EPR]   = epr;
      y[EPI]   = epi;
      y[EKR]   = ekr;
      y[EKI]   = eki;
      y[VM]    = vm;
      y[FRAC]  = frac;
      y[MIR]   = mir;
      y[MII]   = mii;
      y[IR]    = ir;
      y[II]    = ii;

      y_.setDataUpdated();
      yp_.setToConst(static_cast<ScalarT>(ZERO<RealT>));

      // For DependencyTracking::Variable, set variable numbers
      if constexpr (std::is_same_v<scalar_type, DependencyTracking::Variable>)
      {
        this->initializeDependencyTrackingVariableNumbers();
      }

      return 0;
    }

    /**
     * @brief Identify the differential variables
     */
    template <typename scalar_type, typename index_type>
    int Cim5ptr<scalar_type, index_type>::tagDifferentiable()
    {
      const auto OMEGA = static_cast<size_t>(Cim5ptrInternalVariables::OMEGA);
      const auto EPR   = static_cast<size_t>(Cim5ptrInternalVariables::EPR);
      const auto EPI   = static_cast<size_t>(Cim5ptrInternalVariables::EPI);
      const auto EKR   = static_cast<size_t>(Cim5ptrInternalVariables::EKR);
      const auto EKI   = static_cast<size_t>(Cim5ptrInternalVariables::EKI);
      const auto VM    = static_cast<size_t>(Cim5ptrInternalVariables::VM);
      const auto FRAC  = static_cast<size_t>(Cim5ptrInternalVariables::FRAC);

      std::fill(tag_.begin(), tag_.end(), false);
      tag_[OMEGA] = true;
      tag_[EPR]   = true;
      tag_[EPI]   = true;
      tag_[EKR]   = true;
      tag_[EKI]   = true;
      tag_[VM]    = true;
      tag_[FRAC]  = true;
      return 0;
    }

    /**
     * @brief Set every absolute tolerance to the solver relative tolerance
     */
    template <typename scalar_type, typename index_type>
    int Cim5ptr<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
      return 0;
    }

    /**
     * @brief Set the system variable indices of the connected signal inputs
     */
    template <typename scalar_type, typename index_type>
    int Cim5ptr<scalar_type, index_type>::setSignalIndices()
    {
      const auto FREQ = static_cast<size_t>(Cim5ptrExternalVariables::FREQ);

      std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
      if (auto port = ports_.in.template get<Cim5ptrSignalInputs::freq>())
      {
        ws_indices_[FREQ] = port.signalVariableIndex();
      }

      return 0;
    }

    /**
     * @brief Refresh the interface values and evaluate the residuals
     */
    template <typename scalar_type, typename index_type>
    int Cim5ptr<scalar_type, index_type>::evaluateResidual()
    {
      const auto FREQ = static_cast<size_t>(Cim5ptrExternalVariables::FREQ);

      auto* ws = ws_.getData();

      ws[FREQ] = freq_set_;

      if (auto port = ports_.in.template get<Cim5ptrSignalInputs::freq>())
      {
        ws[FREQ] = port.readSignal();
      }

      auto* wb = wb_.getData();
      wb[0]    = Vr();
      wb[1]    = Vi();

      const auto* y  = y_.getData();
      const auto* yp = yp_.getData();
      auto*       f  = f_.getData();

      evaluateInternalResidual(y, yp, wb, ws, f);
      f_.setDataUpdated();

      auto* h = h_.getData();
      evaluateBusResidual(y, yp, wb, h);
      Ir() += h[0];
      Ii() += h[1];
      if (auto bus = bus_ports_.template get<ModelDataT::Buses::bus>(); bus->size() > 0)
      {
        bus->getResidual().setDataUpdated();
      }

      return 0;
    }

    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* Cim5ptr<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    /**
     * @brief Evaluate the internal residual
     *
     * The body is free of branches so sparse automatic differentiation sees a fixed structure.
     *
     * @param[in] y Internal variables.
     * @param[in] yp Internal derivatives.
     * @param[in] wb Terminal-bus voltage components.
     * @param[in] ws Signal values.
     * @param[out] f Internal residuals.
     */
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Cim5ptr<scalar_type, index_type>::evaluateInternalResidual(
        const ScalarT* y,
        const ScalarT* yp,
        const ScalarT* wb,
        const ScalarT* ws,
        ScalarT*       f)
    {
      const auto OMEGA = static_cast<size_t>(Cim5ptrInternalVariables::OMEGA);
      const auto EPR   = static_cast<size_t>(Cim5ptrInternalVariables::EPR);
      const auto EPI   = static_cast<size_t>(Cim5ptrInternalVariables::EPI);
      const auto EKR   = static_cast<size_t>(Cim5ptrInternalVariables::EKR);
      const auto EKI   = static_cast<size_t>(Cim5ptrInternalVariables::EKI);
      const auto VM    = static_cast<size_t>(Cim5ptrInternalVariables::VM);
      const auto FRAC  = static_cast<size_t>(Cim5ptrInternalVariables::FRAC);
      const auto MIR   = static_cast<size_t>(Cim5ptrInternalVariables::MIR);
      const auto MII   = static_cast<size_t>(Cim5ptrInternalVariables::MII);
      const auto IR    = static_cast<size_t>(Cim5ptrInternalVariables::IR);
      const auto II    = static_cast<size_t>(Cim5ptrInternalVariables::II);

      const auto FREQ = static_cast<size_t>(Cim5ptrExternalVariables::FREQ);

      const ScalarT omega = y[OMEGA];
      const ScalarT epr   = y[EPR];
      const ScalarT epi   = y[EPI];
      const ScalarT ekr   = y[EKR];
      const ScalarT eki   = y[EKI];
      const ScalarT vm    = y[VM];
      const ScalarT frac  = y[FRAC];
      const ScalarT mir   = y[MIR];
      const ScalarT mii   = y[MII];
      const ScalarT ir    = y[IR];
      const ScalarT ii    = y[II];

      const ScalarT omega_dot = yp[OMEGA];
      const ScalarT epr_dot   = yp[EPR];
      const ScalarT epi_dot   = yp[EPI];
      const ScalarT ekr_dot   = yp[EKR];
      const ScalarT eki_dot   = yp[EKI];
      const ScalarT vm_dot    = yp[VM];
      const ScalarT frac_dot  = yp[FRAC];

      const ScalarT freq = ws[FREQ];

      const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);
      const ScalarT vr = wb[0];
      const ScalarT vi = wb[1];

      const ScalarT w0    = static_cast<ScalarT>(TWO<RealT> * std::numbers::pi_v<RealT> * freq_system_base_);
      const ScalarT wr    = ONE<RealT> + omega;
      const ScalarT eppr  = c1_ * epr + c2_ * ekr;
      const ScalarT eppi  = c1_ * epi + c2_ * eki;
      const ScalarT exr   = epr - ekr - dLp_ * mii;
      const ScalarT exi   = epi - eki + dLp_ * mir;
      const ScalarT te    = eppr * mir + eppi * mii;
      const ScalarT tm    = Tload_ * std::exp(HALF<RealT> * Etrq_ * std::log(wr * wr + std::numeric_limits<RealT>::epsilon()));
      const ScalarT dfrac = Math::linseg(vm, V2off_, V1off_, ONE<RealT>) - frac;
      const ScalarT ttrip = Teps_ + (Tdelay_ - Teps_) * Math::linseg(vm, ZERO<RealT>, Vtw_, ONE<RealT>);
      const ScalarT tused = ttrip + (Trecon_ - ttrip) * Math::sigmoid(dfrac);

      f[OMEGA] = -omega_dot + (te - tm) / (TWO<RealT> * H_);
      f[EPR]   = -epr_dot + w0 * (-(epr + dLs_ * (mii + g_ * exr)) / tau1_ - omega * epi);
      f[EPI]   = -epi_dot + w0 * (-(epi - dLs_ * (mir - g_ * exi)) / tau1_ + omega * epr);
      f[EKR]   = -ekr_dot + w0 * (exr / tau2_ - omega * eki);
      f[EKI]   = -eki_dot + w0 * (exi / tau2_ + omega * ekr);
      f[VM]    = -vm_dot + (ec - vm) / Tv_;
      f[FRAC]  = -frac_dot + dfrac / tused;
      f[MIR]   = -vr + freq * eppr + Ra_ * mir - Lpp_ * mii;
      f[MII]   = -vi + freq * eppi + Ra_ * mii + Lpp_ * mir;
      f[IR]    = -this->toComponentBase(ir) - frac * (mir - Bsh_ * vi);
      f[II]    = -this->toComponentBase(ii) - frac * (mii + Bsh_ * vr);

      return 0;
    }

    /**
     * @brief Evaluate the terminal-current contribution to the bus
     *
     * @param[in] y Internal variables.
     * @param[in] yp Internal derivatives.
     * @param[in] wb Terminal-bus voltage components.
     * @param[out] h Bus-current contributions on system base.
     */
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Cim5ptr<scalar_type, index_type>::evaluateBusResidual(
        const ScalarT*                  y,
        [[maybe_unused]] const ScalarT* yp,
        [[maybe_unused]] const ScalarT* wb,
        ScalarT*                        h)
    {
      const auto IR = static_cast<size_t>(Cim5ptrInternalVariables::IR);
      const auto II = static_cast<size_t>(Cim5ptrInternalVariables::II);

      h[0] = y[IR];
      h[1] = y[II];

      return 0;
    }

    //
    //  Private methods
    //

    /**
     * @brief Bisect a bracketed nondecreasing residual to machine rounding
     *
     * Used only by initialize().
     *
     * @param[in] a Lower endpoint.
     * @param[in] b Upper endpoint.
     * @param[in] residual Residual callable.
     * @return The endpoint with the smaller residual magnitude.
     */
    template <typename scalar_type, typename index_type>
    template <typename FuncT>
    typename Cim5ptr<scalar_type, index_type>::RealT Cim5ptr<scalar_type, index_type>::bisect(RealT a, RealT b, FuncT residual)
    {
      while (true)
      {
        const RealT mid = std::midpoint(a, b);
        if (mid <= a || b <= mid)
        {
          break;
        }
        if (residual(mid) <= ZERO<RealT>)
        {
          a = mid;
        }
        else
        {
          b = mid;
        }
      }
      if (std::abs(residual(a)) <= std::abs(residual(b)))
      {
        return a;
      }
      return b;
    }

    /**
     * @brief Read the parameters out of the model data
     *
     * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
     *
     * @param[in] data Parameters and monitored-variable selections.
     */
    template <typename scalar_type, typename index_type>
    void Cim5ptr<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using Params       = typename ModelDataT::Parameters;
      using InitialValue = typename ModelDataT::InitialValues;

      const Model::InitialValueReader initial_values(data, "Cim5ptr");
      const Model::ParameterReader    reader(data, "Cim5ptr");

      ir_     = initial_values.readReal(InitialValue::ir).value_or(ir_);
      ii_     = initial_values.readReal(InitialValue::ii).value_or(ii_);
      LF_     = reader.readReal(Params::LF).value_or(LF_);
      MBase_  = reader.readNonNegative(Params::MBase).value_or(MBase_);
      Ra_     = reader.readNonNegative(Params::Ra).value_or(Ra_);
      Xa_     = reader.readReal(Params::Xa).value_or(Xa_);
      Xm_     = reader.readReal(Params::Xm).value_or(Xm_);
      R1_     = reader.readReal(Params::R1).value_or(R1_);
      X1_     = reader.readReal(Params::X1).value_or(X1_);
      R2_     = reader.readNonNegative(Params::R2).value_or(R2_);
      X2_     = reader.readNonNegative(Params::X2).value_or(X2_);
      H_      = reader.readReal(Params::H).value_or(H_);
      Etrq_   = reader.readNonNegative(Params::Etrq).value_or(Etrq_);
      Tv_     = reader.readNonNegative(Params::Tv).value_or(Tv_);
      V1off_  = reader.readReal(Params::V1off).value_or(V1off_);
      V2off_  = reader.readNonNegative(Params::V2off).value_or(V2off_);
      V1on_   = reader.readReal(Params::V1on).value_or(V1on_);
      V2on_   = reader.readReal(Params::V2on).value_or(V2on_);
      Frecon_ = reader.readReal(Params::Frecon).value_or(Frecon_);
      Tdelay_ = reader.readNonNegative(Params::Tdelay).value_or(Tdelay_);
      Vtd_    = reader.readNonNegative(Params::Vtd).value_or(Vtd_);
      Trecon_ = reader.readNonNegative(Params::Trecon).value_or(Trecon_);

      setDerivedParameters();
    }

    /**
     * @brief Bind the monitorable variables
     */
    template <typename scalar_type, typename index_type>
    void Cim5ptr<scalar_type, index_type>::initializeMonitor()
    {
      using Variable = typename ModelDataT::MonitorableVariables;

      monitor_->set(Variable::ir, [this]
                    { return y_.getData()[static_cast<size_t>(Cim5ptrInternalVariables::IR)]; });
      monitor_->set(Variable::ii, [this]
                    { return y_.getData()[static_cast<size_t>(Cim5ptrInternalVariables::II)]; });
      monitor_->set(Variable::p, [this]
                    { return Vr() * y_.getData()[static_cast<size_t>(Cim5ptrInternalVariables::IR)] + Vi() * y_.getData()[static_cast<size_t>(Cim5ptrInternalVariables::II)]; });
      monitor_->set(Variable::q, [this]
                    { return Vi() * y_.getData()[static_cast<size_t>(Cim5ptrInternalVariables::IR)] - Vr() * y_.getData()[static_cast<size_t>(Cim5ptrInternalVariables::II)]; });
      monitor_->set(Variable::omega, [this]
                    { return y_.getData()[static_cast<size_t>(Cim5ptrInternalVariables::OMEGA)]; });
      monitor_->set(Variable::frac, [this]
                    { return y_.getData()[static_cast<size_t>(Cim5ptrInternalVariables::FRAC)]; });
    }

    /**
     * @brief Log the time constant warning
     *
     * @note Printed at most once per model type.
     */
    template <typename scalar_type, typename index_type>
    void Cim5ptr<scalar_type, index_type>::logTimeConstantWarning()
    {
      Log::warning() << "Cim5ptr: Tv, Tdelay, and Trecon below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
    }

    /**
     * @brief Resolve the parameter-derived constants
     */
    template <typename scalar_type, typename index_type>
    void Cim5ptr<scalar_type, index_type>::setDerivedParameters()
    {
      if (Tv_ < TIME_CONSTANT_MINIMUM || Tdelay_ < TIME_CONSTANT_MINIMUM || Trecon_ < TIME_CONSTANT_MINIMUM)
      {
        static std::atomic<bool> time_constant_warning_flag_{false};
        if (!time_constant_warning_flag_.exchange(true))
        {
          logTimeConstantWarning();
        }
      }

      Tv_     = std::max(Tv_, TIME_CONSTANT_MINIMUM);
      Tdelay_ = std::max(Tdelay_, TIME_CONSTANT_MINIMUM);
      Trecon_ = std::max(Trecon_, TIME_CONSTANT_MINIMUM);

      Teps_ = TIME_CONSTANT_MINIMUM;
      Vtw_  = std::max(Vtd_, static_cast<RealT>(1.0e-3));
      dLp_  = Xm_ * X1_ / (Xm_ + X1_);
      dLpp_ = dLp_;
      tau2_ = ONE<RealT>;
      if (R2_ > ZERO<RealT>)
      {
        dLpp_ = dLp_ * X2_ / (dLp_ + X2_);
        tau2_ = (X2_ + dLp_) / R2_;
      }
      dLs_  = Xm_ - dLp_;
      Lpp_  = Xa_ + dLpp_;
      tau1_ = (X1_ + Xm_) / R1_;
      c1_   = dLpp_ / dLp_;
      c2_   = ONE<RealT> - c1_;
      g_    = c2_ / dLp_;
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Cim5ptr<scalar_type, index_type>::Vr()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Cim5ptr<scalar_type, index_type>::Vi()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Cim5ptr<scalar_type, index_type>::Ir()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Ir();
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Cim5ptr<scalar_type, index_type>::Ii()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Ii();
    }
  } // namespace PhasorDynamics
} // namespace GridKit
