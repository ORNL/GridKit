/**
 * @file Cimtr2Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the CIMTR2 motor model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <numeric>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Load/CIMTR2/Cimtr2.hpp>
#include <GridKit/Model/PhasorDynamics/Load/CIMTR2/Cimtr2Data.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    using Log = ::GridKit::Utilities::Logger;

    /**
     * @brief Construct a CIMTR2 motor from model data
     *
     * @param[in] data Parameters and monitored-variable selections.
     */
    template <typename scalar_type, typename index_type>
    Cimtr2<scalar_type, index_type>::Cimtr2(const ModelDataT& data)
      : monitor_(std::make_unique<MonitorT>(data))
    {
      initializeParameters(data);
      initializeMonitor();
      size_ = static_cast<IdxT>(Utilities::enum_size<Cimtr2InternalVariables>());
    }

    template <typename scalar_type, typename index_type>
    Cimtr2<scalar_type, index_type>::~Cimtr2()
    {
    }

    /**
     * @brief Set the component ID
     */
    template <typename scalar_type, typename index_type>
    int Cimtr2<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
    {
      gridkit_component_id_ = component_id;
      return 0;
    }

    /**
     * @brief Allocate the model vectors
     */
    template <typename scalar_type, typename index_type>
    int Cimtr2<scalar_type, index_type>::allocate()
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
     * @brief Validate the CIMTR2 configuration
     *
     * Operating-point feasibility is checked by initialize().
     *
     * @return The configuration checks; passed() when valid.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Cimtr2<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Cimtr2");

      bus_ports_.verify(checks);

      checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
      checks.check(Tp_ > ZERO<RealT>, "Tp must be positive");
      checks.check(H_ > ZERO<RealT>, "H must be positive");
      checks.check(Xl_ < Xp_ && Xp_ < X_, "Xl must be less than Xp and Xp less than X");
      checks.check(Tpp_ == ZERO<RealT> || Xpp_ == ZERO<RealT> || (Xl_ < Xpp_ && Xpp_ <= Xp_), "Xpp must exceed Xl and must not exceed Xp with a double cage");

      const bool sb_disabled = SE1_ == ZERO<RealT> && SE2_ == ZERO<RealT>;
      const bool sb_ordered  = (E2_ > E1_ && SE2_ > SE1_) || (E2_ < E1_ && SE2_ < SE1_);
      checks.check(SE1_ >= ZERO<RealT> && SE2_ >= ZERO<RealT>, "SE1 and SE2 must be non-negative");
      checks.check(sb_disabled || (E1_ > ZERO<RealT> && E2_ > ZERO<RealT> && sb_ordered), "E1/E2 must be positive and ordered consistently with SE1/SE2");

      return checks;
    }

    /**
     * @brief Initialize the steady state from the terminal current
     *
     * @return Zero on success; nonzero when the configuration or operating point is rejected.
     */
    template <typename scalar_type, typename index_type>
    int Cimtr2<scalar_type, index_type>::initialize()
    {
      const auto OMEGA = static_cast<size_t>(Cimtr2InternalVariables::OMEGA);
      const auto EPR   = static_cast<size_t>(Cimtr2InternalVariables::EPR);
      const auto EPI   = static_cast<size_t>(Cimtr2InternalVariables::EPI);
      const auto EKR   = static_cast<size_t>(Cimtr2InternalVariables::EKR);
      const auto EKI   = static_cast<size_t>(Cimtr2InternalVariables::EKI);
      const auto MIR   = static_cast<size_t>(Cimtr2InternalVariables::MIR);
      const auto MII   = static_cast<size_t>(Cimtr2InternalVariables::MII);
      const auto IR    = static_cast<size_t>(Cimtr2InternalVariables::IR);
      const auto II    = static_cast<size_t>(Cimtr2InternalVariables::II);

      bool ret = this->verifyAndLog();
      if (!ret)
      {
        Log::error() << "Cimtr2: cannot initialize with invalid configuration\n";
        return 1;
      }

      auto* y = y_.getData();

      const RealT vr = static_cast<RealT>(Vr());
      const RealT vi = static_cast<RealT>(Vi());
      const RealT ec = std::sqrt(vr * vr + vi * vi);
      const RealT ir = ir_;
      const RealT ii = ii_;

      ret = std::isfinite(vr) && std::isfinite(vi) && std::isfinite(ir) && std::isfinite(ii);
      if (!ret)
      {
        Log::error() << "Cimtr2: initial values must be finite\n";
        return 1;
      }

      ret = ec > ZERO<RealT>;
      if (!ret)
      {
        Log::error() << "Cimtr2: initial bus voltage must be nonzero\n";
        return 1;
      }

      const RealT p = -(vr * ir + vi * ii);

      ret = p > ZERO<RealT>;
      if (!ret)
      {
        Log::error() << "Cimtr2: initial active power must be drawn from the bus\n";
        return 1;
      }

      const RealT load = this->toComponentBase(p);

      RealT epr{ZERO<RealT>};
      RealT epi{ZERO<RealT>};
      RealT ekr{ZERO<RealT>};
      RealT eki{ZERO<RealT>};
      RealT mir{ZERO<RealT>};
      RealT mii{ZERO<RealT>};

      const RealT w0 = TWO<RealT> * std::numbers::pi_v<RealT> * freq_system_base_;

      // Solve the steady-state circuit and return the sub-transient voltage magnitude
      auto circuit = [&](RealT slip, RealT sat) -> RealT
      {
        const RealT a   = w0 * Tp_ * slip;
        const RealT b   = w0 * Tk_ * slip;
        const RealT k   = ONE<RealT> / (ONE<RealT> + b * b);
        const RealT kr  = (sat * c2_ + dXs_ * g_ * b * b) * k;
        const RealT ki  = (dXs_ * g_ - sat * c2_) * b * k;
        const RealT dr  = ONE<RealT> + sat * c1_ + kr;
        const RealT di  = a + ki;
        const RealT nr  = dXp_ * ki;
        const RealT ni  = dXs_ - dXp_ * kr;
        const RealT d2  = dr * dr + di * di;
        const RealT zpr = (nr * dr + ni * di) / d2;
        const RealT zpi = (ni * dr - nr * di) / d2;
        const RealT zkr = (zpr + b * (zpi + dXp_)) * k;
        const RealT zki = (zpi + dXp_ - b * zpr) * k;
        const RealT zr  = c1_ * zpr + c2_ * zkr;
        const RealT zi  = Xs_ + c1_ * zpi + c2_ * zki;
        const RealT z2  = zr * zr + zi * zi;

        mir = (vr * zr + vi * zi) / z2;
        mii = (vi * zr - vr * zi) / z2;
        epr = zpr * mir - zpi * mii;
        epi = zpr * mii + zpi * mir;
        ekr = zkr * mir - zki * mii;
        eki = zkr * mii + zki * mir;
        return std::hypot(c1_ * epr + c2_ * ekr, c1_ * epi + c2_ * eki);
      };

      auto saturation = [&](RealT epp) -> RealT
      {
        return SB_ * Math::qramp(epp - SA_) / epp;
      };

      // Solve the saturated circuit and return the active power
      auto power = [&](RealT slip) -> RealT
      {
        const RealT upper = TWO<RealT> * saturation(circuit(slip, ZERO<RealT>));
        const RealT sat   = bisect(ZERO<RealT>, upper, [&](RealT value)
                                 { return value - saturation(circuit(slip, value)); });
        circuit(slip, sat);
        return vr * mir + vi * mii;
      };

      constexpr RealT step  = static_cast<RealT>(1.0e-3);
      RealT           upper = step;
      while (upper < ONE<RealT> && power(upper) < load)
      {
        upper += step;
      }

      ret = upper < ONE<RealT>;
      if (!ret)
      {
        Log::error() << "Cimtr2: initial active power must not exceed the pull-out power\n";
        return 1;
      }

      const RealT slip = bisect(upper - step, upper, [&](RealT value)
                                { return power(value) - load; });
      power(slip);

      Bsh_              = ((vi * mir - vr * mii) + this->toComponentBase(vi * ir - vr * ii)) / (ec * ec);
      Tload_            = ((c1_ * epr + c2_ * ekr) * mir + (c1_ * epi + c2_ * eki) * mii) / std::pow(ONE<RealT> - slip, D_);
      const RealT omega = -slip;

      y[OMEGA] = omega;
      y[EPR]   = epr;
      y[EPI]   = epi;
      y[EKR]   = ekr;
      y[EKI]   = eki;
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
    int Cimtr2<scalar_type, index_type>::tagDifferentiable()
    {
      const auto OMEGA = static_cast<size_t>(Cimtr2InternalVariables::OMEGA);
      const auto EPR   = static_cast<size_t>(Cimtr2InternalVariables::EPR);
      const auto EPI   = static_cast<size_t>(Cimtr2InternalVariables::EPI);
      const auto EKR   = static_cast<size_t>(Cimtr2InternalVariables::EKR);
      const auto EKI   = static_cast<size_t>(Cimtr2InternalVariables::EKI);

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
    int Cimtr2<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
      return 0;
    }

    /**
     * @brief Refresh the interface values and evaluate the residuals
     */
    template <typename scalar_type, typename index_type>
    int Cimtr2<scalar_type, index_type>::evaluateResidual()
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
    const Model::VariableMonitorBase* Cimtr2<scalar_type, index_type>::getMonitor() const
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
    __attribute__((always_inline)) inline int Cimtr2<scalar_type, index_type>::evaluateInternalResidual(
        const ScalarT* y,
        const ScalarT* yp,
        const ScalarT* wb,
        ScalarT*       f)
    {
      const auto OMEGA = static_cast<size_t>(Cimtr2InternalVariables::OMEGA);
      const auto EPR   = static_cast<size_t>(Cimtr2InternalVariables::EPR);
      const auto EPI   = static_cast<size_t>(Cimtr2InternalVariables::EPI);
      const auto EKR   = static_cast<size_t>(Cimtr2InternalVariables::EKR);
      const auto EKI   = static_cast<size_t>(Cimtr2InternalVariables::EKI);
      const auto MIR   = static_cast<size_t>(Cimtr2InternalVariables::MIR);
      const auto MII   = static_cast<size_t>(Cimtr2InternalVariables::MII);
      const auto IR    = static_cast<size_t>(Cimtr2InternalVariables::IR);
      const auto II    = static_cast<size_t>(Cimtr2InternalVariables::II);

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
      const ScalarT exr  = epr - ekr - dXp_ * mii;
      const ScalarT exi  = epi - eki + dXp_ * mir;
      const ScalarT te   = eppr * mir + eppi * mii;
      const ScalarT tm   = Tload_ * std::exp(HALF<RealT> * D_ * std::log(wr * wr + std::numeric_limits<RealT>::epsilon()));

      f[OMEGA] = -omega_dot + (te - tm) / (TWO<RealT> * H_);
      f[EPR]   = -epr_dot - (epr + dXs_ * (mii + g_ * exr) + sat * eppr) / Tp_ - w0 * omega * epi;
      f[EPI]   = -epi_dot - (epi - dXs_ * (mir - g_ * exi) + sat * eppi) / Tp_ + w0 * omega * epr;
      f[EKR]   = -ekr_dot + exr / Tk_ - w0 * omega * eki;
      f[EKI]   = -eki_dot + exi / Tk_ + w0 * omega * ekr;
      f[MIR]   = -vr + eppr - Xs_ * mii;
      f[MII]   = -vi + eppi + Xs_ * mir;
      f[IR]    = -this->toComponentBase(ir) - mir + Bsh_ * vi;
      f[II]    = -this->toComponentBase(ii) - mii - Bsh_ * vr;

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
    __attribute__((always_inline)) inline int Cimtr2<scalar_type, index_type>::evaluateBusResidual(
        const ScalarT*                  y,
        [[maybe_unused]] const ScalarT* yp,
        [[maybe_unused]] const ScalarT* wb,
        ScalarT*                        h)
    {
      const auto IR = static_cast<size_t>(Cimtr2InternalVariables::IR);
      const auto II = static_cast<size_t>(Cimtr2InternalVariables::II);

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
    typename Cimtr2<scalar_type, index_type>::RealT Cimtr2<scalar_type, index_type>::bisect(RealT a, RealT b, FuncT residual)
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
    void Cimtr2<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using Params       = typename ModelDataT::Parameters;
      using InitialValue = typename ModelDataT::InitialValues;

      const Model::InitialValueReader initial_values(data, "Cimtr2");
      const Model::ParameterReader    reader(data, "Cimtr2");

      ir_  = initial_values.readReal(InitialValue::ir).value_or(ir_);
      ii_  = initial_values.readReal(InitialValue::ii).value_or(ii_);
      mva_ = reader.readReal(Params::mva).value_or(mva_);
      Tp_  = reader.readReal(Params::Tp).value_or(Tp_);
      Tpp_ = reader.readNonNegative(Params::Tpp).value_or(Tpp_);
      H_   = reader.readReal(Params::H).value_or(H_);
      X_   = reader.readReal(Params::X).value_or(X_);
      Xp_  = reader.readReal(Params::Xp).value_or(Xp_);
      Xpp_ = reader.readNonNegative(Params::Xpp).value_or(Xpp_);
      Xl_  = reader.readNonNegative(Params::Xl).value_or(Xl_);
      E1_  = reader.readReal(Params::E1).value_or(E1_);
      SE1_ = reader.readNonNegative(Params::SE1).value_or(SE1_);
      E2_  = reader.readReal(Params::E2).value_or(E2_);
      SE2_ = reader.readNonNegative(Params::SE2).value_or(SE2_);
      D_   = reader.readNonNegative(Params::D).value_or(D_);

      setDerivedParameters();
    }

    /**
     * @brief Bind the monitorable variables
     */
    template <typename scalar_type, typename index_type>
    void Cimtr2<scalar_type, index_type>::initializeMonitor()
    {
      using Variable = typename ModelDataT::MonitorableVariables;

      monitor_->set(Variable::ir, [this]
                    { return y_.getData()[static_cast<size_t>(Cimtr2InternalVariables::IR)]; });
      monitor_->set(Variable::ii, [this]
                    { return y_.getData()[static_cast<size_t>(Cimtr2InternalVariables::II)]; });
      monitor_->set(Variable::p, [this]
                    { return Vr() * y_.getData()[static_cast<size_t>(Cimtr2InternalVariables::IR)] + Vi() * y_.getData()[static_cast<size_t>(Cimtr2InternalVariables::II)]; });
      monitor_->set(Variable::q, [this]
                    { return Vi() * y_.getData()[static_cast<size_t>(Cimtr2InternalVariables::IR)] - Vr() * y_.getData()[static_cast<size_t>(Cimtr2InternalVariables::II)]; });
      monitor_->set(Variable::omega, [this]
                    { return y_.getData()[static_cast<size_t>(Cimtr2InternalVariables::OMEGA)]; });
    }

    /**
     * @brief Resolve the parameter-derived constants
     */
    template <typename scalar_type, typename index_type>
    void Cimtr2<scalar_type, index_type>::setDerivedParameters()
    {
      this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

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

      dXp_ = Xp_ - Xl_;
      dXs_ = X_ - Xp_;
      Xs_  = Xp_;
      Tk_  = static_cast<RealT>(1.0e-3);
      if (Tpp_ > ZERO<RealT> && Xpp_ > ZERO<RealT>)
      {
        Xs_ = Xpp_;
        Tk_ = Tpp_;
      }
      c1_ = (Xs_ - Xl_) / dXp_;
      c2_ = ONE<RealT> - c1_;
      g_  = c2_ / dXp_;
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Cimtr2<scalar_type, index_type>::Vr()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Cimtr2<scalar_type, index_type>::Vi()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Cimtr2<scalar_type, index_type>::Ir()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Ir();
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Cimtr2<scalar_type, index_type>::Ii()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Ii();
    }
  } // namespace PhasorDynamics
} // namespace GridKit
