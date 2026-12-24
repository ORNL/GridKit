/**
 * @file Motor1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the MOTOR1 motor model.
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
#include <GridKit/Model/PhasorDynamics/Load/MOTOR1/Motor1.hpp>
#include <GridKit/Model/PhasorDynamics/Load/MOTOR1/Motor1Data.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    using Log = ::GridKit::Utilities::Logger;

    /**
     * @brief Construct a MOTOR1 motor from model data
     *
     * @param[in] data Parameters and monitored-variable selections.
     */
    template <typename scalar_type, typename index_type>
    Motor1<scalar_type, index_type>::Motor1(const ModelDataT& data)
      : monitor_(std::make_unique<MonitorT>(data))
    {
      initializeParameters(data);
      initializeMonitor();
      size_ = static_cast<IdxT>(Utilities::enum_size<Motor1InternalVariables>());
    }

    template <typename scalar_type, typename index_type>
    Motor1<scalar_type, index_type>::~Motor1()
    {
    }

    /**
     * @brief Set the component ID
     */
    template <typename scalar_type, typename index_type>
    int Motor1<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
    {
      gridkit_component_id_ = component_id;
      return 0;
    }

    /**
     * @brief Allocate the model vectors
     */
    template <typename scalar_type, typename index_type>
    int Motor1<scalar_type, index_type>::allocate()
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
     * @brief Validate the MOTOR1 configuration
     *
     * Operating-point feasibility is checked by initialize().
     *
     * @return The configuration checks; passed() when valid.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Motor1<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Motor1");

      bus_ports_.verify(checks);

      checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
      checks.check(Ll_ > ZERO<RealT> && Ll_ < Lp_ && Lp_ < Ls_, "Ll, Lp, and Ls must be positive and in increasing order");
      checks.check(Tppo_ == ZERO<RealT> || (Ll_ < Lpp_ && Lpp_ <= Lp_), "Lpp must exceed Ll and must not exceed Lp with a double cage");
      checks.check(Tpo_ > ZERO<RealT>, "Tpo must be positive");
      checks.check(H_ > ZERO<RealT>, "H must be positive");
      checks.check((SE1_ == ZERO<RealT> && SE2_ == ZERO<RealT>) || SE1_ < SE2_, "SE1 must be less than SE2 when saturation is enabled");

      return checks;
    }

    /**
     * @brief Initialize the steady state from the terminal current
     *
     * @return Zero on success; nonzero when the configuration or operating point is rejected.
     */
    template <typename scalar_type, typename index_type>
    int Motor1<scalar_type, index_type>::initialize()
    {
      const auto E1R   = static_cast<size_t>(Motor1InternalVariables::E1R);
      const auto E1I   = static_cast<size_t>(Motor1InternalVariables::E1I);
      const auto E2R   = static_cast<size_t>(Motor1InternalVariables::E2R);
      const auto E2I   = static_cast<size_t>(Motor1InternalVariables::E2I);
      const auto OMEGA = static_cast<size_t>(Motor1InternalVariables::OMEGA);
      const auto EMR   = static_cast<size_t>(Motor1InternalVariables::EMR);
      const auto EMI   = static_cast<size_t>(Motor1InternalVariables::EMI);
      const auto IR    = static_cast<size_t>(Motor1InternalVariables::IR);
      const auto II    = static_cast<size_t>(Motor1InternalVariables::II);

      bool ret = this->verifyAndLog();
      if (!ret)
      {
        Log::error() << "Motor1: cannot initialize with invalid configuration\n";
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
        Log::error() << "Motor1: initial values must be finite\n";
        return 1;
      }

      ret = ec > ZERO<RealT>;
      if (!ret)
      {
        Log::error() << "Motor1: initial bus voltage must be nonzero\n";
        return 1;
      }

      const RealT p = -(vr * ir + vi * ii);

      ret = p > ZERO<RealT>;
      if (!ret)
      {
        Log::error() << "Motor1: initial active power must be drawn from the bus\n";
        return 1;
      }

      const RealT load = this->toComponentBase(p);

      const RealT w0 = TWO<RealT> * std::numbers::pi_v<RealT> * freq_system_base_;

      RealT emr{vr};
      RealT emi{vi};
      RealT mir{ZERO<RealT>};
      RealT mii{ZERO<RealT>};

      // Solve the steady-state circuit and return the air-gap voltage magnitude
      auto circuit = [&](RealT slip, RealT value) -> RealT
      {
        const RealT w  = w0 * slip;
        const RealT k1 = b1_ * w / (a1_ * a1_ + w * w);
        const RealT k2 = b2_ * w / (a2_ * a2_ + w * w);
        const RealT gr = k1 * a1_ + k2 * a2_;
        const RealT gi = -value / Lm_ - (k1 + k2) * w;
        const RealT zr = ONE<RealT> + Ra_ * gr - Ll_ * gi;
        const RealT zi = Ra_ * gi + Ll_ * gr;
        const RealT z2 = zr * zr + zi * zi;

        emr = (vr * zr + vi * zi) / z2;
        emi = (vi * zr - vr * zi) / z2;
        mir = emr * gr - emi * gi;
        mii = emr * gi + emi * gr;
        return std::hypot(emr, emi);
      };

      auto saturation = [&](RealT em) -> RealT
      {
        return ONE<RealT> + SB_ * Math::qramp(em - SA_) / em;
      };

      // Solve the saturated circuit and return the active power
      auto power = [&](RealT slip) -> RealT
      {
        const RealT bound = TWO<RealT> * saturation(circuit(slip, ONE<RealT>)) - ONE<RealT>;
        const RealT value = bisect(ONE<RealT>, bound, [&](RealT x)
                                   { return x - saturation(circuit(slip, x)); });
        circuit(slip, value);
        return vr * mir + vi * mii;
      };

      ret = power(ZERO<RealT>) < load;
      if (!ret)
      {
        Log::error() << "Motor1: initial active power must exceed the no-load loss\n";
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
        Log::error() << "Motor1: initial active power must not exceed the pull-out power\n";
        return 1;
      }

      const RealT slip = bisect(upper - step, upper, [&](RealT value)
                                { return power(value) - load; });
      power(slip);

      // Rotor voltages behind the air gap
      const RealT w  = w0 * slip;
      const RealT m1 = a1_ / (a1_ * a1_ + w * w);
      const RealT m2 = a2_ / (a2_ * a2_ + w * w);

      Bsh_              = ((vi * mir - vr * mii) + this->toComponentBase(vi * ir - vr * ii)) / (ec * ec);
      Tload_            = (emr * mir + emi * mii) / std::pow(ONE<RealT> - slip, D_);
      const RealT omega = -slip;
      const RealT e1r   = m1 * (a1_ * emr + w * emi);
      const RealT e1i   = m1 * (a1_ * emi - w * emr);
      const RealT e2r   = m2 * (a2_ * emr + w * emi);
      const RealT e2i   = m2 * (a2_ * emi - w * emr);

      y[E1R]   = e1r;
      y[E1I]   = e1i;
      y[E2R]   = e2r;
      y[E2I]   = e2i;
      y[OMEGA] = omega;
      y[EMR]   = emr;
      y[EMI]   = emi;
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
    int Motor1<scalar_type, index_type>::tagDifferentiable()
    {
      const auto E1R   = static_cast<size_t>(Motor1InternalVariables::E1R);
      const auto E1I   = static_cast<size_t>(Motor1InternalVariables::E1I);
      const auto E2R   = static_cast<size_t>(Motor1InternalVariables::E2R);
      const auto E2I   = static_cast<size_t>(Motor1InternalVariables::E2I);
      const auto OMEGA = static_cast<size_t>(Motor1InternalVariables::OMEGA);

      std::fill(tag_.begin(), tag_.end(), false);
      tag_[E1R]   = true;
      tag_[E1I]   = true;
      tag_[E2R]   = true;
      tag_[E2I]   = true;
      tag_[OMEGA] = true;
      return 0;
    }

    /**
     * @brief Set every absolute tolerance to the solver relative tolerance
     */
    template <typename scalar_type, typename index_type>
    int Motor1<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
      return 0;
    }

    /**
     * @brief Refresh the interface values and evaluate the residuals
     */
    template <typename scalar_type, typename index_type>
    int Motor1<scalar_type, index_type>::evaluateResidual()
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
    const Model::VariableMonitorBase* Motor1<scalar_type, index_type>::getMonitor() const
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
    __attribute__((always_inline)) inline int Motor1<scalar_type, index_type>::evaluateInternalResidual(
        const ScalarT* y,
        const ScalarT* yp,
        const ScalarT* wb,
        ScalarT*       f)
    {
      const auto E1R   = static_cast<size_t>(Motor1InternalVariables::E1R);
      const auto E1I   = static_cast<size_t>(Motor1InternalVariables::E1I);
      const auto E2R   = static_cast<size_t>(Motor1InternalVariables::E2R);
      const auto E2I   = static_cast<size_t>(Motor1InternalVariables::E2I);
      const auto OMEGA = static_cast<size_t>(Motor1InternalVariables::OMEGA);
      const auto EMR   = static_cast<size_t>(Motor1InternalVariables::EMR);
      const auto EMI   = static_cast<size_t>(Motor1InternalVariables::EMI);
      const auto IR    = static_cast<size_t>(Motor1InternalVariables::IR);
      const auto II    = static_cast<size_t>(Motor1InternalVariables::II);

      const ScalarT e1r   = y[E1R];
      const ScalarT e1i   = y[E1I];
      const ScalarT e2r   = y[E2R];
      const ScalarT e2i   = y[E2I];
      const ScalarT omega = y[OMEGA];
      const ScalarT emr   = y[EMR];
      const ScalarT emi   = y[EMI];
      const ScalarT ir    = y[IR];
      const ScalarT ii    = y[II];

      const ScalarT e1r_dot   = yp[E1R];
      const ScalarT e1i_dot   = yp[E1I];
      const ScalarT e2r_dot   = yp[E2R];
      const ScalarT e2i_dot   = yp[E2I];
      const ScalarT omega_dot = yp[OMEGA];

      const ScalarT vr = wb[0];
      const ScalarT vi = wb[1];

      const ScalarT w0   = static_cast<ScalarT>(TWO<RealT> * std::numbers::pi_v<RealT> * freq_system_base_);
      const ScalarT wr   = ONE<RealT> + omega;
      const ScalarT mir  = G_ * (vr - emr) - B_ * (vi - emi);
      const ScalarT mii  = B_ * (vr - emr) + G_ * (vi - emi);
      const ScalarT em   = std::sqrt(emr * emr + emi * emi + std::numeric_limits<RealT>::epsilon());
      const ScalarT ksat = ONE<RealT> + SB_ * Math::qramp(em - SA_) / em;
      const ScalarT lsat = ONE<RealT> / (ksat / Lm_ + b1_ + b2_);
      const ScalarT te   = emr * mir + emi * mii;
      const ScalarT tm   = Tload_ * std::exp(HALF<RealT> * D_ * std::log(wr * wr + std::numeric_limits<RealT>::epsilon()));

      f[E1R]   = -e1r_dot + a1_ * (emr - e1r) - w0 * omega * e1i;
      f[E1I]   = -e1i_dot + a1_ * (emi - e1i) + w0 * omega * e1r;
      f[E2R]   = -e2r_dot + a2_ * (emr - e2r) - w0 * omega * e2i;
      f[E2I]   = -e2i_dot + a2_ * (emi - e2i) + w0 * omega * e2r;
      f[OMEGA] = -omega_dot + (te - tm) / (TWO<RealT> * H_);
      f[EMR]   = -emr + lsat * (b1_ * e1r + b2_ * e2r - mii);
      f[EMI]   = -emi + lsat * (b1_ * e1i + b2_ * e2i + mir);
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
    __attribute__((always_inline)) inline int Motor1<scalar_type, index_type>::evaluateBusResidual(
        const ScalarT*                  y,
        [[maybe_unused]] const ScalarT* yp,
        [[maybe_unused]] const ScalarT* wb,
        ScalarT*                        h)
    {
      const auto IR = static_cast<size_t>(Motor1InternalVariables::IR);
      const auto II = static_cast<size_t>(Motor1InternalVariables::II);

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
    typename Motor1<scalar_type, index_type>::RealT Motor1<scalar_type, index_type>::bisect(RealT a, RealT b, FuncT residual)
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
    void Motor1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using Params       = typename ModelDataT::Parameters;
      using InitialValue = typename ModelDataT::InitialValues;

      const Model::InitialValueReader initial_values(data, "Motor1");
      const Model::ParameterReader    reader(data, "Motor1");

      ir_   = initial_values.readReal(InitialValue::ir).value_or(ir_);
      ii_   = initial_values.readReal(InitialValue::ii).value_or(ii_);
      mva_  = reader.readReal(Params::mva).value_or(mva_);
      Ls_   = reader.readReal(Params::Ls).value_or(Ls_);
      Lp_   = reader.readReal(Params::Lp).value_or(Lp_);
      Ra_   = reader.readNonNegative(Params::Ra).value_or(Ra_);
      Tpo_  = reader.readReal(Params::Tpo).value_or(Tpo_);
      H_    = reader.readReal(Params::H).value_or(H_);
      D_    = reader.readNonNegative(Params::D).value_or(D_);
      SE1_  = reader.readNonNegative(Params::SE1).value_or(SE1_);
      SE2_  = reader.readNonNegative(Params::SE2).value_or(SE2_);
      Lpp_  = reader.readReal(Params::Lpp).value_or(Lpp_);
      Ll_   = reader.readReal(Params::Ll).value_or(Ll_);
      Tppo_ = reader.readNonNegative(Params::Tppo).value_or(Tppo_);

      setDerivedParameters();
    }

    /**
     * @brief Bind the monitorable variables
     */
    template <typename scalar_type, typename index_type>
    void Motor1<scalar_type, index_type>::initializeMonitor()
    {
      using Variable = typename ModelDataT::MonitorableVariables;

      monitor_->set(Variable::ir, [this]
                    { return y_.getData()[static_cast<size_t>(Motor1InternalVariables::IR)]; });
      monitor_->set(Variable::ii, [this]
                    { return y_.getData()[static_cast<size_t>(Motor1InternalVariables::II)]; });
      monitor_->set(Variable::p, [this]
                    { return Vr() * y_.getData()[static_cast<size_t>(Motor1InternalVariables::IR)] + Vi() * y_.getData()[static_cast<size_t>(Motor1InternalVariables::II)]; });
      monitor_->set(Variable::q, [this]
                    { return Vi() * y_.getData()[static_cast<size_t>(Motor1InternalVariables::IR)] - Vr() * y_.getData()[static_cast<size_t>(Motor1InternalVariables::II)]; });
      monitor_->set(Variable::omega, [this]
                    { return y_.getData()[static_cast<size_t>(Motor1InternalVariables::OMEGA)]; });
    }

    /**
     * @brief Resolve the parameter-derived constants
     */
    template <typename scalar_type, typename index_type>
    void Motor1<scalar_type, index_type>::setDerivedParameters()
    {
      this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

      // E S(E) = S_B qramp(E - S_A) through both points; zero when disabled or rejected by verify()
      const RealT E2 = static_cast<RealT>(1.2);
      if (SE1_ == ZERO<RealT>)
      {
        SA_ = ONE<RealT>;
        SB_ = SE2_ * E2 / ((E2 - ONE<RealT>) *(E2 - ONE<RealT>) );
      }
      else if (SE2_ > SE1_)
      {
        const RealT ratio = std::sqrt(SE2_ * E2 / SE1_);
        SA_               = (ratio - E2) / (ratio - ONE<RealT>);
        SB_               = SE1_ / ((ONE<RealT> - SA_) * (ONE<RealT> - SA_));
      }
      Lm_ = Ls_ - Ll_;
      b1_ = ONE<RealT> / (Lp_ - Ll_) - ONE<RealT> / Lm_;
      if (Tppo_ > ZERO<RealT>)
      {
        b2_ = ONE<RealT> / (Lpp_ - Ll_) - ONE<RealT> / (Lp_ - Ll_);
      }
      a1_ = (ONE<RealT> + Lm_ * b1_) / Tpo_;
      a2_ = (ONE<RealT> + (Lp_ - Ll_) * b2_) / std::max(Tppo_, static_cast<RealT>(1.0e-3));
      G_  = Ra_ / (Ra_ * Ra_ + Ll_ * Ll_);
      B_  = -Ll_ / (Ra_ * Ra_ + Ll_ * Ll_);
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Motor1<scalar_type, index_type>::Vr()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Motor1<scalar_type, index_type>::Vi()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Motor1<scalar_type, index_type>::Ir()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Ir();
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Motor1<scalar_type, index_type>::Ii()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Ii();
    }
  } // namespace PhasorDynamics
} // namespace GridKit
