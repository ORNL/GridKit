/**
 * @file Cim5ptrImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the CIM5PTR load model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Load/CIM5PTR/Cim5ptr.hpp>
#include <GridKit/Model/PhasorDynamics/Load/CIM5PTR/Cim5ptrData.hpp>
#include <GridKit/Model/PhasorDynamics/TimeConstants.hpp>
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
      size_   = static_cast<IdxT>(Utilities::enum_size<Cim5ptrInternalVariables>());
      w_size_ = static_cast<IdxT>(Utilities::enum_size<Cim5ptrExternalVariables>());
      h_size_ = static_cast<IdxT>(Utilities::enum_size<Cim5ptrCouplingTerms>());

      initializeParameters(data);
      initializeMonitor();
    }

    template <typename scalar_type, typename index_type>
    Cim5ptr<scalar_type, index_type>::~Cim5ptr() = default;

    /**
     * @brief Validate the CIM5PTR configuration
     *
     * @return The configuration checks; passed() when valid.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Cim5ptr<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Cim5ptr");

      bus_ports_.verify(checks, this->parent_);

      checks.check(Xa_ > ZERO<RealT> && Xm_ > ZERO<RealT> && X1_ > ZERO<RealT> && R1_ > ZERO<RealT>, "Xa, Xm, X1, and R1 must be positive");
      checks.check((R2_ > ZERO<RealT> && X2_ > ZERO<RealT>) || (R2_ == ZERO<RealT> && X2_ == ZERO<RealT>), "R2 and X2 must both be positive or both be zero");
      checks.check(H_ > ZERO<RealT>, "H must be positive");
      checks.check(MBase_ > ZERO<RealT> || LF_ > ZERO<RealT>, "LF must be positive when MBase is zero");
      checks.check(V2off_ < V1off_, "V2off must be less than V1off");
      checks.check(V1on_ == V1off_ && V2on_ == V2off_, "V1on must equal V1off and V2on must equal V2off; a separate reconnection curve is not modeled");
      checks.check(Frecon_ == ONE<RealT>, "Frecon must be 1; partial reconnection is not modeled");

      this->verifySignalInputs(ports_, checks);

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
      if (!this->verifyAndLog())
      {
        Log::error() << "Cim5ptr: cannot initialize with invalid configuration\n";
        return 1;
      }
      if (!in_service_)
      {
        return this->initializeOutOfService();
      }

      auto*       y   = y_.getData();
      auto*       w   = w_.getData();
      const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
      w[VR]           = bus->Vr();
      w[VI]           = bus->Vi();

      const ScalarT vr = w[VR];
      const ScalarT vi = w[VI];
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
      y[Y_IR]  = ir_;
      y[Y_II]  = ii_;

      w[FREQ] = ScalarT{freq_};

      w_.setDataUpdated();
      auto* h = h_.getData();
      h[H_IR] = y[Y_IR];
      h[H_II] = y[Y_II];
      h_.setDataUpdated();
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
      std::fill(tag_.begin(), tag_.end(), false);
      tag_[OMEGA] = in_service_;
      tag_[EPR]   = in_service_;
      tag_[EPI]   = in_service_;
      tag_[EKR]   = in_service_;
      tag_[EKI]   = in_service_;
      tag_[VM]    = in_service_;
      tag_[FRAC]  = in_service_;
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int Cim5ptr<scalar_type, index_type>::setIndices()
    {
      this->setInputIndices(ports_);
      auto*       w_indices = w_indices_.getData();
      auto*       h_indices = h_indices_.getData();
      const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
      bus.setVoltageIndices(&w_indices[VR]);
      bus.setCurrentIndices(&h_indices[H_IR], &h_.getData()[H_IR]);
      h_indices_.setDataUpdated();
      return w_indices_.setDataUpdated();
    }

    template <typename scalar_type, typename index_type>
    void Cim5ptr<scalar_type, index_type>::gather()
    {
      this->gatherInputs(ports_);
      auto*       w   = w_.getData();
      const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
      w[VR]           = bus->Vr();
      w[VI]           = bus->Vi();
      w_.setDataUpdated();
    }

    template <typename scalar_type, typename index_type>
    void Cim5ptr<scalar_type, index_type>::scatter()
    {
      const auto* h   = h_.getData();
      const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
      if (bus.canScatter())
      {
        bus->Ir() += h[H_IR];
        bus->Ii() += h[H_II];
      }
    }

    template <typename scalar_type, typename index_type>
    int Cim5ptr<scalar_type, index_type>::evaluateResidual()
    {
      return this->evaluateResiduals(*this);
    }

    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* Cim5ptr<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Cim5ptr<scalar_type, index_type>::evaluateInternalResidual(
        const ScalarT* y,
        const ScalarT* yp,
        const ScalarT* w,
        ScalarT*       f)
    {
      if (!in_service_)
      {
        return this->evaluateOutOfService(y, f);
      }

      const ScalarT omega = y[OMEGA];
      const ScalarT epr   = y[EPR];
      const ScalarT epi   = y[EPI];
      const ScalarT ekr   = y[EKR];
      const ScalarT eki   = y[EKI];
      const ScalarT vm    = y[VM];
      const ScalarT frac  = y[FRAC];
      const ScalarT mir   = y[MIR];
      const ScalarT mii   = y[MII];
      const ScalarT ir    = y[Y_IR];
      const ScalarT ii    = y[Y_II];

      const ScalarT omega_dot = yp[OMEGA];
      const ScalarT epr_dot   = yp[EPR];
      const ScalarT epi_dot   = yp[EPI];
      const ScalarT ekr_dot   = yp[EKR];
      const ScalarT eki_dot   = yp[EKI];
      const ScalarT vm_dot    = yp[VM];
      const ScalarT frac_dot  = yp[FRAC];

      const ScalarT freq = w[FREQ];

      const ScalarT ec = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);
      const ScalarT vr = w[VR];
      const ScalarT vi = w[VI];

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
      f[Y_IR]  = -this->toComponentBase(ir) - frac * (mir - bsh_ * vi);
      f[Y_II]  = -this->toComponentBase(ii) - frac * (mii + bsh_ * vr);
      return 0;
    }

    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Cim5ptr<scalar_type, index_type>::evaluateCouplingResidual(
        const ScalarT* y,
        const ScalarT*,
        const ScalarT*,
        ScalarT* h)
    {
      h[H_IR] = in_service_ ? y[Y_IR] : ScalarT{0};
      h[H_II] = in_service_ ? y[Y_II] : ScalarT{0};
      return 0;
    }

    //
    //  Private methods
    //

    /**
     * @brief Read the parameters and initial values out of the model data
     *
     * Omitted parameters keep their defaults. The operating point supplies the required values.
     *
     * @param[in] data Parameters and monitored-variable selections.
     */
    template <typename scalar_type, typename index_type>
    void Cim5ptr<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using Params       = typename ModelDataT::Parameters;
      using InitialValue = typename ModelDataT::InitialValues;

      const Model::InitialValueReader initial_values(data, "Cim5ptr");
      in_service_ = initial_values.readBool(InitialValue::in_service).value_or(true);
      const Model::ParameterReader reader(data, "Cim5ptr");

      ir_    = in_service_ ? initial_values.requireReal(InitialValue::ir) : ZERO<RealT>;
      ii_    = in_service_ ? initial_values.requireReal(InitialValue::ii) : ZERO<RealT>;
      speed_ = initial_values.requireReal(InitialValue::speed);
      bsh_   = initial_values.requireReal(InitialValue::bsh);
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
                    { return y_.getData()[Y_IR]; });
      monitor_->set(Variable::ii, [this]
                    { return y_.getData()[Y_II]; });
      monitor_->set(Variable::p, [this]
                    { return w_.getData()[VR] * y_.getData()[Y_IR] + w_.getData()[VI] * y_.getData()[Y_II]; });
      monitor_->set(Variable::q, [this]
                    { return w_.getData()[VI] * y_.getData()[Y_IR] - w_.getData()[VR] * y_.getData()[Y_II]; });
      monitor_->set(Variable::omega, [this]
                    { return y_.getData()[OMEGA]; });
      monitor_->set(Variable::frac, [this]
                    { return y_.getData()[FRAC]; });
    }

    /**
     * @brief Resolve the parameter-derived constants
     */
    template <typename scalar_type, typename index_type>
    void Cim5ptr<scalar_type, index_type>::setDerivedParameters()
    {
      floorTimeConstants<CIM5PTR_MANIFEST>({&Tv_, &Tdelay_, &Trecon_});

      Teps_ = TIME_CONSTANT_MINIMUM<RealT>;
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

  } // namespace PhasorDynamics
} // namespace GridKit
