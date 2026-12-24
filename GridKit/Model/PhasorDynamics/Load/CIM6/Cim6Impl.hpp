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
      initializeParameters(data);
      initializeMonitor();
      size_ = static_cast<IdxT>(Utilities::enum_size<Cim6InternalVariables>());
    }

    template <typename scalar_type, typename index_type>
    Cim6<scalar_type, index_type>::~Cim6()
    {
    }

    /**
     * @brief Set the component ID
     */
    template <typename scalar_type, typename index_type>
    int Cim6<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
    {
      gridkit_component_id_ = component_id;
      return 0;
    }

    /**
     * @brief Allocate the model vectors
     */
    template <typename scalar_type, typename index_type>
    int Cim6<scalar_type, index_type>::allocate()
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

      for (IdxT j = 0; j < size_; ++j)
      {
        this->setVariableIndex(j, j);
        this->setResidualIndex(j, j);
      }

      allocated_ = true;
      return 0;
    }

    /**
     * @brief Validate the CIM6 configuration
     *
     * @return The configuration checks; passed() when valid.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Cim6<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Cim6");

      bus_ports_.verify(checks);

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
      const auto OMEGA = static_cast<size_t>(Cim6InternalVariables::OMEGA);
      const auto EPR   = static_cast<size_t>(Cim6InternalVariables::EPR);
      const auto EPI   = static_cast<size_t>(Cim6InternalVariables::EPI);
      const auto EKR   = static_cast<size_t>(Cim6InternalVariables::EKR);
      const auto EKI   = static_cast<size_t>(Cim6InternalVariables::EKI);
      const auto MIR   = static_cast<size_t>(Cim6InternalVariables::MIR);
      const auto MII   = static_cast<size_t>(Cim6InternalVariables::MII);
      const auto IR    = static_cast<size_t>(Cim6InternalVariables::IR);
      const auto II    = static_cast<size_t>(Cim6InternalVariables::II);

      if (!this->verifyAndLog())
      {
        Log::error() << "Cim6: cannot initialize with invalid configuration\n";
        return 1;
      }

      auto* y = y_.getData();

      const ScalarT vr = Vr();
      const ScalarT vi = Vi();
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
      y[IR]    = ir_;
      y[II]    = ii_;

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
      const auto OMEGA = static_cast<size_t>(Cim6InternalVariables::OMEGA);
      const auto EPR   = static_cast<size_t>(Cim6InternalVariables::EPR);
      const auto EPI   = static_cast<size_t>(Cim6InternalVariables::EPI);
      const auto EKR   = static_cast<size_t>(Cim6InternalVariables::EKR);
      const auto EKI   = static_cast<size_t>(Cim6InternalVariables::EKI);

      std::fill(tag_.begin(), tag_.end(), false);
      tag_[OMEGA] = true;
      tag_[EPR]   = true;
      tag_[EPI]   = true;
      tag_[EKR]   = true;
      tag_[EKI]   = true;
      return 0;
    }

    /**
     * @brief Set every absolute tolerance to the solver relative tolerance
     */
    template <typename scalar_type, typename index_type>
    int Cim6<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
      return 0;
    }

    /**
     * @brief Refresh the interface values and evaluate the residuals
     */
    template <typename scalar_type, typename index_type>
    int Cim6<scalar_type, index_type>::evaluateResidual()
    {
      auto* wb = wb_.getData();
      wb[0]    = Vr();
      wb[1]    = Vi();

      const auto* y  = y_.getData();
      const auto* yp = yp_.getData();
      auto*       f  = f_.getData();

      evaluateInternalResidual(y, yp, wb, f);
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
    const Model::VariableMonitorBase* Cim6<scalar_type, index_type>::getMonitor() const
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
     * @param[out] f Internal residuals.
     */
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Cim6<scalar_type, index_type>::evaluateInternalResidual(
        const ScalarT* y,
        const ScalarT* yp,
        const ScalarT* wb,
        ScalarT*       f)
    {
      const auto OMEGA = static_cast<size_t>(Cim6InternalVariables::OMEGA);
      const auto EPR   = static_cast<size_t>(Cim6InternalVariables::EPR);
      const auto EPI   = static_cast<size_t>(Cim6InternalVariables::EPI);
      const auto EKR   = static_cast<size_t>(Cim6InternalVariables::EKR);
      const auto EKI   = static_cast<size_t>(Cim6InternalVariables::EKI);
      const auto MIR   = static_cast<size_t>(Cim6InternalVariables::MIR);
      const auto MII   = static_cast<size_t>(Cim6InternalVariables::MII);
      const auto IR    = static_cast<size_t>(Cim6InternalVariables::IR);
      const auto II    = static_cast<size_t>(Cim6InternalVariables::II);

      const ScalarT omega = y[OMEGA];
      const ScalarT epr   = y[EPR];
      const ScalarT epi   = y[EPI];
      const ScalarT ekr   = y[EKR];
      const ScalarT eki   = y[EKI];
      const ScalarT mir   = y[MIR];
      const ScalarT mii   = y[MII];
      const ScalarT ir    = y[IR];
      const ScalarT ii    = y[II];

      const ScalarT omega_dot = yp[OMEGA];
      const ScalarT epr_dot   = yp[EPR];
      const ScalarT epi_dot   = yp[EPI];
      const ScalarT ekr_dot   = yp[EKR];
      const ScalarT eki_dot   = yp[EKI];

      const ScalarT vr = wb[0];
      const ScalarT vi = wb[1];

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
      f[IR]    = -this->toComponentBase(ir) - mir + bsh_ * vi;
      f[II]    = -this->toComponentBase(ii) - mii - bsh_ * vr;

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
    __attribute__((always_inline)) inline int Cim6<scalar_type, index_type>::evaluateBusResidual(
        const ScalarT*                  y,
        [[maybe_unused]] const ScalarT* yp,
        [[maybe_unused]] const ScalarT* wb,
        ScalarT*                        h)
    {
      const auto IR = static_cast<size_t>(Cim6InternalVariables::IR);
      const auto II = static_cast<size_t>(Cim6InternalVariables::II);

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
    void Cim6<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using Params       = typename ModelDataT::Parameters;
      using InitialValue = typename ModelDataT::InitialValues;

      const Model::InitialValueReader initial_values(data, "Cim6");
      const Model::ParameterReader    reader(data, "Cim6");

      ir_    = initial_values.readReal(InitialValue::ir).value_or(ir_);
      ii_    = initial_values.readReal(InitialValue::ii).value_or(ii_);
      speed_ = initial_values.readReal(InitialValue::speed).value_or(speed_);
      bsh_   = initial_values.readReal(InitialValue::bsh).value_or(bsh_);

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
                    { return y_.getData()[static_cast<size_t>(Cim6InternalVariables::IR)]; });
      monitor_->set(Variable::ii, [this]
                    { return y_.getData()[static_cast<size_t>(Cim6InternalVariables::II)]; });
      monitor_->set(Variable::p, [this]
                    { return Vr() * y_.getData()[static_cast<size_t>(Cim6InternalVariables::IR)] + Vi() * y_.getData()[static_cast<size_t>(Cim6InternalVariables::II)]; });
      monitor_->set(Variable::q, [this]
                    { return Vi() * y_.getData()[static_cast<size_t>(Cim6InternalVariables::IR)] - Vr() * y_.getData()[static_cast<size_t>(Cim6InternalVariables::II)]; });
      monitor_->set(Variable::omega, [this]
                    { return y_.getData()[static_cast<size_t>(Cim6InternalVariables::OMEGA)]; });
    }

    /**
     * @brief Resolve the parameter-derived constants
     */
    template <typename scalar_type, typename index_type>
    void Cim6<scalar_type, index_type>::setDerivedParameters()
    {
      // E S(E) = SB qramp(E - SA) through both points; zero when disabled or rejected by verify()
      if (SE1_ == ZERO<RealT> && E2_ != E1_)
      {
        SA_ = E1_;
        SB_ = SE2_ * E2_ / ((E2_ - E1_) * (E2_ - E1_));
      }
      else if (SE2_ == ZERO<RealT> && E2_ != E1_)
      {
        SA_ = E2_;
        SB_ = SE1_ * E1_ / ((E2_ - E1_) * (E2_ - E1_));
      }
      else if (SE1_ * E1_ > ZERO<RealT> && SE2_ * E2_ > ZERO<RealT> && SE1_ * E1_ != SE2_ * E2_)
      {
        const RealT ratio = std::sqrt(SE2_ * E2_ / (SE1_ * E1_));
        SA_               = (ratio * E1_ - E2_) / (ratio - ONE<RealT>);
        SB_               = SE1_ * E1_ / ((E1_ - SA_) * (E1_ - SA_));
      }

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

    template <typename scalar_type, typename index_type>
    scalar_type& Cim6<scalar_type, index_type>::Vr()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Cim6<scalar_type, index_type>::Vi()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Cim6<scalar_type, index_type>::Ir()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Ir();
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Cim6<scalar_type, index_type>::Ii()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Ii();
    }
  } // namespace PhasorDynamics
} // namespace GridKit
