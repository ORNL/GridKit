/**
 * @file Cim6Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the CIM6 load model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Load/CIM6/Cim6.hpp>
#include <GridKit/Model/PhasorDynamics/Load/CIM6/Cim6Data.hpp>
#include <GridKit/Model/PhasorDynamics/ModelMath.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    using Log = ::GridKit::Utilities::Logger;

    /**
     * @brief Construct a CIM6 load from model data
     *
     * @param[in] data Parameters and monitored-variable selections.
     */
    template <typename scalar_type, typename index_type>
    Cim6<scalar_type, index_type>::Cim6(const ModelDataT& data)
      : monitor_(std::make_unique<MonitorT>(data))
    {
      size_   = static_cast<IdxT>(Utilities::enum_size<Cim6InternalVariables>());
      w_size_ = static_cast<IdxT>(Utilities::enum_size<Cim6ExternalVariables>());
      h_size_ = static_cast<IdxT>(Utilities::enum_size<Cim6CouplingTerms>());

      initializeParameters(data);
      initializeMonitor();
    }

    template <typename scalar_type, typename index_type>
    Cim6<scalar_type, index_type>::~Cim6() = default;

    /**
     * @brief Validate the CIM6 configuration
     *
     * @return The configuration checks; passed() when valid.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Cim6<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Cim6");

      bus_ports_.verify(checks, this->parent_);

      checks.check(IT_ == 1 || IT_ == 2, "IT must be 1 or 2");
      checks.check(Xa_ > ZERO<RealT> && Xm_ > ZERO<RealT> && X1_ > ZERO<RealT> && R1_ > ZERO<RealT>, "Xa, Xm, X1, and R1 must be positive");
      checks.check((R2_ > ZERO<RealT> && X2_ > ZERO<RealT>) || (R2_ == ZERO<RealT> && X2_ == ZERO<RealT>), "R2 and X2 must both be positive or both be zero");
      checks.check(Mbase_ > ZERO<RealT> || Pmult_ > ZERO<RealT>, "Pmult must be positive when Mbase is zero");
      checks.check(H_ > ZERO<RealT>, "H must be positive");

      const bool sb_disabled = SE1_ == ZERO<RealT> && SE2_ == ZERO<RealT>;
      const bool sb_ordered  = (E2_ > E1_ && SE2_ > SE1_) || (E2_ < E1_ && SE2_ < SE1_);
      checks.check(SE1_ >= ZERO<RealT> && SE2_ >= ZERO<RealT>, "SE1 and SE2 must be non-negative");
      checks.check(sb_disabled || (E1_ > ZERO<RealT> && E2_ > ZERO<RealT> && sb_ordered), "E1/E2 must be positive and ordered consistently with SE1/SE2");

      return checks;
    }

    /**
     * @brief Initialize from the values of the state file
     *
     * @return Zero on success; nonzero when the configuration is invalid.
     */
    template <typename scalar_type, typename index_type>
    int Cim6<scalar_type, index_type>::initialize()
    {
      if (!this->verifyAndLog())
      {
        Log::error() << "Cim6: cannot initialize with invalid configuration\n";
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
      w_.setDataUpdated();

      const ScalarT vr = w[VR];
      const ScalarT vi = w[VI];
      const ScalarT ir{ir_};
      const ScalarT ii{ii_};
      const ScalarT omega{speed_};

      const ScalarT p = -(vr * ir + vi * ii);
      ScalarT       mbase{Mbase_ * static_cast<RealT>(1.0e6)};
      if (mbase == ZERO<RealT>)
      {
        mbase = Pmult_ * p * va_system_base_;
      }
      if (mbase <= ZERO<RealT>)
      {
        Log::error() << "Cim6: the motor base needs active power drawn from the bus\n";
        return 1;
      }
      this->setComponentBase(static_cast<RealT>(mbase));

      const ScalarT a    = tau2_ * omega;
      const ScalarT mii  = -bsh_ * vr - this->toComponentBase(ii);
      const ScalarT mir  = bsh_ * vi - this->toComponentBase(ir);
      const ScalarT eppi = vi - Ra_ * mii - Lpp_ * mir;
      const ScalarT ni   = eppi + c1_ * dLp_ * mir;
      const ScalarT eppr = vr - Ra_ * mir + Lpp_ * mii;
      const ScalarT nr   = eppr - c1_ * dLp_ * mii;
      const ScalarT eki  = (ni + c1_ * a * nr) / (ONE<RealT> + c1_ * c1_ * a * a);
      const ScalarT ekr  = (nr - c1_ * a * ni) / (ONE<RealT> + c1_ * c1_ * a * a);
      const ScalarT te   = eppr * mir + eppi * mii;
      const ScalarT wr   = ONE<RealT> + omega;
      Tload_             = static_cast<RealT>(te / (A_ * wr * wr + B_ * wr + C0_ + D_ * std::pow(static_cast<RealT>(wr), E_)));

      y[OMEGA] = speed_;
      y[EPR]   = ekr + a * eki + dLp_ * mii;
      y[EPI]   = eki - a * ekr - dLp_ * mir;
      y[EKR]   = ekr;
      y[EKI]   = eki;
      y[MIR]   = mir;
      y[MII]   = mii;
      y[Y_IR]  = ir_;
      y[Y_II]  = ii_;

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
    int Cim6<scalar_type, index_type>::tagDifferentiable()
    {
      std::fill(tag_.begin(), tag_.end(), false);
      tag_[OMEGA] = in_service_;
      tag_[EPR]   = in_service_;
      tag_[EPI]   = in_service_;
      tag_[EKR]   = in_service_;
      tag_[EKI]   = in_service_;
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int Cim6<scalar_type, index_type>::setIndices()
    {
      auto*       w_indices = w_indices_.getData();
      auto*       h_indices = h_indices_.getData();
      const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
      bus.setVoltageIndices(&w_indices[VR]);
      bus.setCurrentIndices(&h_indices[H_IR], &h_.getData()[H_IR]);
      h_indices_.setDataUpdated();
      return w_indices_.setDataUpdated();
    }

    template <typename scalar_type, typename index_type>
    void Cim6<scalar_type, index_type>::gather()
    {
      auto*       w   = w_.getData();
      const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
      w[VR]           = bus->Vr();
      w[VI]           = bus->Vi();
      w_.setDataUpdated();
    }

    template <typename scalar_type, typename index_type>
    void Cim6<scalar_type, index_type>::scatter()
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
    int Cim6<scalar_type, index_type>::evaluateResidual()
    {
      return this->evaluateResiduals(*this);
    }

    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* Cim6<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Cim6<scalar_type, index_type>::evaluateInternalResidual(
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
      const ScalarT mir   = y[MIR];
      const ScalarT mii   = y[MII];
      const ScalarT ir    = y[Y_IR];
      const ScalarT ii    = y[Y_II];

      const ScalarT omega_dot = yp[OMEGA];
      const ScalarT epr_dot   = yp[EPR];
      const ScalarT epi_dot   = yp[EPI];
      const ScalarT ekr_dot   = yp[EKR];
      const ScalarT eki_dot   = yp[EKI];

      const ScalarT vr = w[VR];
      const ScalarT vi = w[VI];

      const ScalarT w0   = static_cast<ScalarT>(TWO<RealT> * std::numbers::pi_v<RealT> * freq_system_base_);
      const ScalarT wr   = ONE<RealT> + omega;
      const ScalarT eppr = c1_ * epr + c2_ * ekr;
      const ScalarT eppi = c1_ * epi + c2_ * eki;
      const ScalarT epp  = std::sqrt(eppr * eppr + eppi * eppi + std::numeric_limits<RealT>::epsilon());
      const ScalarT sat  = SB_ * Math::qramp(epp - SA_) / epp;
      const ScalarT exr  = epr - ekr - dLp_ * mii;
      const ScalarT exi  = epi - eki + dLp_ * mir;
      const ScalarT te   = eppr * mir + eppi * mii;
      const ScalarT wexp = std::exp(HALF<RealT> * E_ * std::log(wr * wr + std::numeric_limits<RealT>::epsilon()));
      const ScalarT tm   = Tload_ * (A_ * wr * wr + B_ * wr + C0_ + D_ * wexp);

      f[OMEGA] = -omega_dot + (te - tm) / (TWO<RealT> * H_);
      f[EPR]   = -epr_dot + w0 * (-(epr + dLs_ * (mii + g_ * exr) + sat * eppr) / tau1_ - omega * epi);
      f[EPI]   = -epi_dot + w0 * (-(epi - dLs_ * (mir - g_ * exi) + sat * eppi) / tau1_ + omega * epr);
      f[EKR]   = -ekr_dot + w0 * (exr / tau2_ - omega * eki);
      f[EKI]   = -eki_dot + w0 * (exi / tau2_ + omega * ekr);
      f[MIR]   = -vr + eppr + Ra_ * mir - Lpp_ * mii;
      f[MII]   = -vi + eppi + Ra_ * mii + Lpp_ * mir;
      f[Y_IR]  = -this->toComponentBase(ir) - mir + bsh_ * vi;
      f[Y_II]  = -this->toComponentBase(ii) - mii - bsh_ * vr;
      return 0;
    }

    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Cim6<scalar_type, index_type>::evaluateCouplingResidual(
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
    void Cim6<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using Params       = typename ModelDataT::Parameters;
      using InitialValue = typename ModelDataT::InitialValues;

      const Model::InitialValueReader initial_values(data, "Cim6");
      in_service_ = initial_values.readBool(InitialValue::in_service).value_or(true);
      const Model::ParameterReader reader(data, "Cim6");

      ir_    = in_service_ ? initial_values.requireReal(InitialValue::ir) : ZERO<RealT>;
      ii_    = in_service_ ? initial_values.requireReal(InitialValue::ii) : ZERO<RealT>;
      speed_ = initial_values.requireReal(InitialValue::speed);
      bsh_   = initial_values.requireReal(InitialValue::bsh);

      IT_    = reader.readInteger(Params::IT).value_or(IT_);
      Ra_    = reader.readNonNegative(Params::Ra).value_or(Ra_);
      Xa_    = reader.readReal(Params::Xa).value_or(Xa_);
      Xm_    = reader.readReal(Params::Xm).value_or(Xm_);
      R1_    = reader.readReal(Params::R1).value_or(R1_);
      X1_    = reader.readReal(Params::X1).value_or(X1_);
      R2_    = reader.readNonNegative(Params::R2).value_or(R2_);
      X2_    = reader.readNonNegative(Params::X2).value_or(X2_);
      E1_    = reader.readReal(Params::E1).value_or(E1_);
      SE1_   = reader.readNonNegative(Params::SE1).value_or(SE1_);
      E2_    = reader.readReal(Params::E2).value_or(E2_);
      SE2_   = reader.readNonNegative(Params::SE2).value_or(SE2_);
      Mbase_ = reader.readNonNegative(Params::Mbase).value_or(Mbase_);
      Pmult_ = reader.readReal(Params::Pmult).value_or(Pmult_);
      H_     = reader.readReal(Params::H).value_or(H_);
      A_     = reader.readReal(Params::A).value_or(A_);
      B_     = reader.readReal(Params::B).value_or(B_);
      D_     = reader.readReal(Params::D).value_or(D_);
      E_     = reader.readNonNegative(Params::E).value_or(E_);
      C0_    = reader.readReal(Params::C0).value_or(C0_);

      setDerivedParameters();
    }

    /**
     * @brief Bind the monitorable variables
     */
    template <typename scalar_type, typename index_type>
    void Cim6<scalar_type, index_type>::initializeMonitor()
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
    }

    /**
     * @brief Resolve the parameter-derived constants
     */
    template <typename scalar_type, typename index_type>
    void Cim6<scalar_type, index_type>::setDerivedParameters()
    {
      std::tie(SA_, SB_) = saturationCoefficients(E1_, SE1_, E2_, SE2_);

      X1p_ = X1_;
      X2p_ = X2_;
      R1p_ = R1_;
      R2p_ = R2_;
      if (IT_ == 2 && R2_ > ZERO<RealT> && X1_ > ZERO<RealT> && X2_ > ZERO<RealT>)
      {
        const RealT a    = X1_ * X2_;
        const RealT b    = X1_ * (R1_ + R2_) + R1_ * X2_;
        const RealT root = std::sqrt(b * b - FOUR<RealT> * a * R1_ * R2_);
        const RealT slow = TWO<RealT> * R1_ * R2_ / (b + root);
        const RealT fast = (b + root) / (TWO<RealT> * a);
        X1p_             = root / (R1_ + R2_ - slow * X2_);
        X2p_             = root / (fast * X2_ - R1_ - R2_);
        R1p_             = slow * X1p_;
        R2p_             = fast * X2p_;
      }
      dLp_  = Xm_ * X1p_ / (Xm_ + X1p_);
      dLpp_ = dLp_;
      if (R2p_ > ZERO<RealT>)
      {
        dLpp_ = dLp_ * X2p_ / (dLp_ + X2p_);
      }
      dLs_  = Xm_ - dLp_;
      Lpp_  = Xa_ + dLpp_;
      tau1_ = (X1p_ + Xm_) / R1p_;
      tau2_ = ONE<RealT>;
      if (R2p_ > ZERO<RealT>)
      {
        tau2_ = (X2p_ + dLp_) / R2p_;
      }
      c1_ = dLpp_ / dLp_;
      c2_ = ONE<RealT> - c1_;
      g_  = c2_ / dLp_;
    }

  } // namespace PhasorDynamics
} // namespace GridKit
