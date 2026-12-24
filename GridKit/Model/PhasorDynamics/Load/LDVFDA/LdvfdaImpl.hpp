/**
 * @file LdvfdaImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the LDVFDA load model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Load/LDVFDA/Ldvfda.hpp>
#include <GridKit/Model/PhasorDynamics/Load/LDVFDA/LdvfdaData.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    using Log = ::GridKit::Utilities::Logger;

    /**
     * @brief Construct a LDVFDA load from model data
     *
     * @param[in] data Parameters and monitored-variable selections.
     */
    template <typename scalar_type, typename index_type>
    Ldvfda<scalar_type, index_type>::Ldvfda(const ModelDataT& data)
      : monitor_(std::make_unique<MonitorT>(data))
    {
      initializeParameters(data);
      initializeMonitor();
      size_ = static_cast<IdxT>(Utilities::enum_size<LdvfdaInternalVariables>());
    }

    template <typename scalar_type, typename index_type>
    Ldvfda<scalar_type, index_type>::~Ldvfda()
    {
    }

    /**
     * @brief Set the component ID
     */
    template <typename scalar_type, typename index_type>
    int Ldvfda<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
    {
      gridkit_component_id_ = component_id;
      return 0;
    }

    /**
     * @brief Allocate the model vectors
     */
    template <typename scalar_type, typename index_type>
    int Ldvfda<scalar_type, index_type>::allocate()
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
     * @brief Validate the LDVFDA configuration
     *
     * Operating-point feasibility is checked by initialize().
     *
     * @return The configuration checks; passed() when valid.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Ldvfda<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Ldvfda");

      bus_ports_.verify(checks);

      checks.check(Pmax_ > ONE<RealT> && Qmax_ > ONE<RealT>, "Pmax and Qmax must exceed 1");
      checks.check(ZERO<RealT> < V0_ && V0_ < V1_, "V0 must be positive and less than V1");
      checks.check(Vrfrac_ == ONE<RealT>, "Vrfrac must be 1; partial recovery is not modeled");
      checks.check(Pfinit_ <= ONE<RealT>, "Pfinit must not exceed 1");

      return checks;
    }

    /**
     * @brief Initialize the steady state from the terminal current
     *
     * @return Zero on success; nonzero when the configuration or operating point is rejected.
     */
    template <typename scalar_type, typename index_type>
    int Ldvfda<scalar_type, index_type>::initialize()
    {
      const auto XP   = static_cast<size_t>(LdvfdaInternalVariables::XP);
      const auto XQ   = static_cast<size_t>(LdvfdaInternalVariables::XQ);
      const auto MULT = static_cast<size_t>(LdvfdaInternalVariables::MULT);
      const auto G    = static_cast<size_t>(LdvfdaInternalVariables::G);
      const auto B    = static_cast<size_t>(LdvfdaInternalVariables::B);
      const auto IR   = static_cast<size_t>(LdvfdaInternalVariables::IR);
      const auto II   = static_cast<size_t>(LdvfdaInternalVariables::II);

      bool ret = this->verifyAndLog();
      if (!ret)
      {
        Log::error() << "Ldvfda: cannot initialize with invalid configuration\n";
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
        Log::error() << "Ldvfda: initial values must be finite\n";
        return 1;
      }

      ret = ec > ZERO<RealT>;
      if (!ret)
      {
        Log::error() << "Ldvfda: initial bus voltage must be nonzero\n";
        return 1;
      }

      const RealT p = -(vr * ir + vi * ii);
      const RealT q = -(vi * ir - vr * ii);

      ret = p > ZERO<RealT>;
      if (!ret)
      {
        Log::error() << "Ldvfda: initial active power must be drawn from the bus\n";
        return 1;
      }

      ret = ec > V1_;
      if (!ret)
      {
        Log::error() << "Ldvfda: initial voltage must be above V1\n";
        return 1;
      }

      RealT qinit = q;
      if (Pfinit_ > ZERO<RealT>)
      {
        qinit = p * std::sqrt(ONE<RealT> - Pfinit_ * Pfinit_) / Pfinit_;
      }

      ret = qinit >= ZERO<RealT>;
      if (!ret)
      {
        Log::error() << "Ldvfda: initial reactive power must not be supplied to the bus unless Pfinit is set\n";
        return 1;
      }

      this->setComponentBase(std::hypot(p, qinit) * va_system_base_);
      const RealT p0   = this->toComponentBase(p);
      const RealT q0   = this->toComponentBase(qinit);
      Phi_             = Pmax_ * p0;
      Qhi_             = Qmax_ * q0;
      Bsh_             = this->toComponentBase(q - qinit) / (ec * ec);
      const RealT xp   = ec;
      const RealT xq   = ec;
      const RealT mult = Math::linseg(ec, V0_, V1_, ONE<RealT>);

      ret = p0 / mult < Phi_;
      if (!ret)
      {
        Log::error() << "Ldvfda: initial voltage is too close to V1\n";
        return 1;
      }

      const RealT vg = Math::max(ec, V0_);
      Pref_          = inverseClamp(p0 / mult, ZERO<RealT>, Phi_);
      Qref_          = ZERO<RealT>;
      if (q0 > ZERO<RealT>)
      {
        Qref_ = inverseClamp(q0 / mult, ZERO<RealT>, Qhi_);
      }
      const RealT g = p0 / (vg * vg);
      const RealT b = q0 / (vg * vg);

      y[XP]   = xp;
      y[XQ]   = xq;
      y[MULT] = mult;
      y[G]    = g;
      y[B]    = b;
      y[IR]   = ir;
      y[II]   = ii;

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
    int Ldvfda<scalar_type, index_type>::tagDifferentiable()
    {
      const auto XP   = static_cast<size_t>(LdvfdaInternalVariables::XP);
      const auto XQ   = static_cast<size_t>(LdvfdaInternalVariables::XQ);
      const auto MULT = static_cast<size_t>(LdvfdaInternalVariables::MULT);
      const auto G    = static_cast<size_t>(LdvfdaInternalVariables::G);
      const auto B    = static_cast<size_t>(LdvfdaInternalVariables::B);

      std::fill(tag_.begin(), tag_.end(), false);
      tag_[XP]   = true;
      tag_[XQ]   = true;
      tag_[MULT] = true;
      tag_[G]    = true;
      tag_[B]    = true;
      return 0;
    }

    /**
     * @brief Set every absolute tolerance to the solver relative tolerance
     */
    template <typename scalar_type, typename index_type>
    int Ldvfda<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
      return 0;
    }

    /**
     * @brief Refresh the interface values and evaluate the residuals
     */
    template <typename scalar_type, typename index_type>
    int Ldvfda<scalar_type, index_type>::evaluateResidual()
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
    const Model::VariableMonitorBase* Ldvfda<scalar_type, index_type>::getMonitor() const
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
    __attribute__((always_inline)) inline int Ldvfda<scalar_type, index_type>::evaluateInternalResidual(
        const ScalarT* y,
        const ScalarT* yp,
        const ScalarT* wb,
        ScalarT*       f)
    {
      const auto XP   = static_cast<size_t>(LdvfdaInternalVariables::XP);
      const auto XQ   = static_cast<size_t>(LdvfdaInternalVariables::XQ);
      const auto MULT = static_cast<size_t>(LdvfdaInternalVariables::MULT);
      const auto G    = static_cast<size_t>(LdvfdaInternalVariables::G);
      const auto B    = static_cast<size_t>(LdvfdaInternalVariables::B);
      const auto IR   = static_cast<size_t>(LdvfdaInternalVariables::IR);
      const auto II   = static_cast<size_t>(LdvfdaInternalVariables::II);

      const ScalarT xp   = y[XP];
      const ScalarT xq   = y[XQ];
      const ScalarT mult = y[MULT];
      const ScalarT g    = y[G];
      const ScalarT b    = y[B];
      const ScalarT ir   = y[IR];
      const ScalarT ii   = y[II];

      const ScalarT xp_dot   = yp[XP];
      const ScalarT xq_dot   = yp[XQ];
      const ScalarT mult_dot = yp[MULT];
      const ScalarT g_dot    = yp[G];
      const ScalarT b_dot    = yp[B];

      const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);
      const ScalarT vr = wb[0];
      const ScalarT vi = wb[1];

      const ScalarT p  = mult * Math::clamp(K1_ / T1_ * (ec - xp) + Pref_, ZERO<RealT>, Phi_);
      const ScalarT q  = mult * Math::clamp(K2_ / T2_ * (ec - xq) + Qref_, ZERO<RealT>, Qhi_);
      const ScalarT vg = Math::max(ec, V0_);
      const ScalarT bt = b + Bsh_;

      f[XP]   = -xp_dot + (ec - xp) / T1_;
      f[XQ]   = -xq_dot + (ec - xq) / T2_;
      f[MULT] = -mult_dot + (Math::linseg(ec, V0_, V1_, ONE<RealT>) - mult) / Tv_;
      f[G]    = -g_dot + (p / (vg * vg) - g) / Tg_;
      f[B]    = -b_dot + (q / (vg * vg) - b) / Tg_;
      f[IR]   = -this->toComponentBase(ir) - g * vr - bt * vi;
      f[II]   = -this->toComponentBase(ii) - g * vi + bt * vr;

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
    __attribute__((always_inline)) inline int Ldvfda<scalar_type, index_type>::evaluateBusResidual(
        const ScalarT*                  y,
        [[maybe_unused]] const ScalarT* yp,
        [[maybe_unused]] const ScalarT* wb,
        ScalarT*                        h)
    {
      const auto IR = static_cast<size_t>(LdvfdaInternalVariables::IR);
      const auto II = static_cast<size_t>(LdvfdaInternalVariables::II);

      h[0] = y[IR];
      h[1] = y[II];

      return 0;
    }

    //
    //  Private methods
    //

    /**
     * @brief Invert the smooth clamp strictly inside its limits
     *
     * Used only by initialize().
     *
     * @param[in] value Smooth-clamp output strictly between the limits.
     * @param[in] lower Lower limit.
     * @param[in] upper Upper limit.
     * @return Input whose smooth-clamp output equals @p value.
     */
    template <typename scalar_type, typename index_type>
    typename Ldvfda<scalar_type, index_type>::RealT Ldvfda<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
    {
      const RealT mu = Math::MU<RealT>;
      return value + (std::log(-std::expm1(-mu * (value - lower))) - std::log(-std::expm1(-mu * (upper - value)))) / mu;
    }

    /**
     * @brief Read the parameters out of the model data
     *
     * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
     *
     * @param[in] data Parameters and monitored-variable selections.
     */
    template <typename scalar_type, typename index_type>
    void Ldvfda<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using Params       = typename ModelDataT::Parameters;
      using InitialValue = typename ModelDataT::InitialValues;

      const Model::InitialValueReader initial_values(data, "Ldvfda");
      const Model::ParameterReader    reader(data, "Ldvfda");

      ir_     = initial_values.readReal(InitialValue::ir).value_or(ir_);
      ii_     = initial_values.readReal(InitialValue::ii).value_or(ii_);
      K1_     = reader.readReal(Params::K1).value_or(K1_);
      T1_     = reader.readNonNegative(Params::T1).value_or(T1_);
      K2_     = reader.readReal(Params::K2).value_or(K2_);
      T2_     = reader.readNonNegative(Params::T2).value_or(T2_);
      Pmax_   = reader.readReal(Params::Pmax).value_or(Pmax_);
      Qmax_   = reader.readReal(Params::Qmax).value_or(Qmax_);
      V0_     = reader.readReal(Params::V0).value_or(V0_);
      V1_     = reader.readReal(Params::V1).value_or(V1_);
      Vrfrac_ = reader.readReal(Params::Vrfrac).value_or(Vrfrac_);
      Tv_     = reader.readNonNegative(Params::Tv).value_or(Tv_);
      Pfinit_ = reader.readNonNegative(Params::Pfinit).value_or(Pfinit_);

      setDerivedParameters();
    }

    /**
     * @brief Bind the monitorable variables
     */
    template <typename scalar_type, typename index_type>
    void Ldvfda<scalar_type, index_type>::initializeMonitor()
    {
      using Variable = typename ModelDataT::MonitorableVariables;

      monitor_->set(Variable::ir, [this]
                    { return y_.getData()[static_cast<size_t>(LdvfdaInternalVariables::IR)]; });
      monitor_->set(Variable::ii, [this]
                    { return y_.getData()[static_cast<size_t>(LdvfdaInternalVariables::II)]; });
      monitor_->set(Variable::p, [this]
                    { return Vr() * y_.getData()[static_cast<size_t>(LdvfdaInternalVariables::IR)] + Vi() * y_.getData()[static_cast<size_t>(LdvfdaInternalVariables::II)]; });
      monitor_->set(Variable::q, [this]
                    { return Vi() * y_.getData()[static_cast<size_t>(LdvfdaInternalVariables::IR)] - Vr() * y_.getData()[static_cast<size_t>(LdvfdaInternalVariables::II)]; });
      monitor_->set(Variable::mult, [this]
                    { return y_.getData()[static_cast<size_t>(LdvfdaInternalVariables::MULT)]; });
    }

    /**
     * @brief Log the time constant warning
     *
     * @note Printed at most once per model type.
     */
    template <typename scalar_type, typename index_type>
    void Ldvfda<scalar_type, index_type>::logTimeConstantWarning()
    {
      Log::warning() << "Ldvfda: T1, T2, and Tv below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
    }

    /**
     * @brief Resolve the parameter-derived constants
     */
    template <typename scalar_type, typename index_type>
    void Ldvfda<scalar_type, index_type>::setDerivedParameters()
    {
      if (T1_ < TIME_CONSTANT_MINIMUM || T2_ < TIME_CONSTANT_MINIMUM || Tv_ < TIME_CONSTANT_MINIMUM)
      {
        static std::atomic<bool> time_constant_warning_flag_{false};
        if (!time_constant_warning_flag_.exchange(true))
        {
          logTimeConstantWarning();
        }
      }

      T1_ = std::max(T1_, TIME_CONSTANT_MINIMUM);
      T2_ = std::max(T2_, TIME_CONSTANT_MINIMUM);
      Tv_ = std::max(Tv_, TIME_CONSTANT_MINIMUM);

      Tg_ = static_cast<RealT>(1.0e-3);
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Ldvfda<scalar_type, index_type>::Vr()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Ldvfda<scalar_type, index_type>::Vi()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Ldvfda<scalar_type, index_type>::Ir()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Ir();
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Ldvfda<scalar_type, index_type>::Ii()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Ii();
    }
  } // namespace PhasorDynamics
} // namespace GridKit
