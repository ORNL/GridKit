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
     * @brief Initialize from the values of the state file
     *
     * @return Zero on success; nonzero when the configuration is invalid.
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

      if (!this->verifyAndLog())
      {
        Log::error() << "Cim5ptr: cannot initialize with invalid configuration\n";
        return 1;
      }

      auto* y = y_.getData();

      const ScalarT vr = Vr();
      const ScalarT vi = Vi();
      const ScalarT ec = std::sqrt(vr * vr + vi * vi);
      const ScalarT ir{ir_};
      const ScalarT ii{ii_};
      const ScalarT omega{speed_};
      const ScalarT freq{freq_};

      const ScalarT p = -(vr * ir + vi * ii);
      ScalarT       mbase{MBase_ * static_cast<RealT>(1.0e6)};
      if (mbase == ZERO<RealT>)
      {
        mbase = p * va_system_base_ / LF_;
      }
      if (mbase <= ZERO<RealT>)
      {
        Log::error() << "Cim5ptr: the motor base needs active power drawn from the bus\n";
        return 1;
      }
      this->setComponentBase(static_cast<RealT>(mbase));

      const ScalarT frac = Math::linseg(ec, V2off_, V1off_, ONE<RealT>);
      const ScalarT a    = tau2_ * omega;
      const ScalarT mii  = -bsh_ * vr - this->toComponentBase(ii) / frac;
      const ScalarT mir  = bsh_ * vi - this->toComponentBase(ir) / frac;
      const ScalarT eppi = (vi - Ra_ * mii - Lpp_ * mir) / freq;
      const ScalarT ni   = eppi + c1_ * dLp_ * mir;
      const ScalarT eppr = (vr - Ra_ * mir + Lpp_ * mii) / freq;
      const ScalarT nr   = eppr - c1_ * dLp_ * mii;
      const ScalarT eki  = (ni + c1_ * a * nr) / (ONE<RealT> + c1_ * c1_ * a * a);
      const ScalarT ekr  = (nr - c1_ * a * ni) / (ONE<RealT> + c1_ * c1_ * a * a);
      const ScalarT te   = eppr * mir + eppi * mii;
      const ScalarT wr   = ONE<RealT> + omega;
      Tload_             = static_cast<RealT>(te / std::pow(static_cast<RealT>(wr), Etrq_));

      y[OMEGA] = speed_;
      y[EPR]   = ekr + a * eki + dLp_ * mii;
      y[EPI]   = eki - a * ekr - dLp_ * mir;
      y[EKR]   = ekr;
      y[EKI]   = eki;
      y[VM]    = ec;
      y[FRAC]  = frac;
      y[MIR]   = mir;
      y[MII]   = mii;
      y[IR]    = ir_;
      y[II]    = ii_;

      ports_.in.template get<Cim5ptrSignalInputs::freq>().writeValue(ScalarT{freq_});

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
     * @brief Set the system variable indices of the signal inputs
     */
    template <typename scalar_type, typename index_type>
    int Cim5ptr<scalar_type, index_type>::setSignalIndices()
    {
      const auto FREQ = static_cast<size_t>(Cim5ptrExternalVariables::FREQ);

      ws_indices_[FREQ] = ports_.in.template get<Cim5ptrSignalInputs::freq>().signalVariableIndex();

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

      ws[FREQ] = ports_.in.template get<Cim5ptrSignalInputs::freq>().readSignal();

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
      f[IR]    = -this->toComponentBase(ir) - frac * (mir - bsh_ * vi);
      f[II]    = -this->toComponentBase(ii) - frac * (mii + bsh_ * vr);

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
     * @brief Read the parameters and initial values out of the model data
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

      ir_    = initial_values.readReal(InitialValue::ir).value_or(ir_);
      ii_    = initial_values.readReal(InitialValue::ii).value_or(ii_);
      speed_ = initial_values.readReal(InitialValue::speed).value_or(speed_);
      bsh_   = initial_values.readReal(InitialValue::bsh).value_or(bsh_);
      freq_  = initial_values.readReal(InitialValue::freq).value_or(freq_);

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
