/**
 * @file Wt3p1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the WT3P1 pitch-control model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WT3P1/Wt3p1.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WT3P1/Wt3p1Data.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Construct a WT3P1 pitch-control from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Wt3p1<scalar_type, index_type>::Wt3p1(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Wt3p1InternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Wt3p1<scalar_type, index_type>::~Wt3p1()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Wt3p1<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Wt3p1<scalar_type, index_type>::allocate()
      {
        const auto THETA = static_cast<size_t>(Wt3p1InternalVariables::THETA);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<Wt3p1ExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Wt3p1SignalOutputs::theta>())
        {
          port.link(&y[THETA], &(this->getVariableIndex(static_cast<IdxT>(THETA))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the WT3P1 configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Wt3p1<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Wt3p1");

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(ThetaMin_ < ThetaMax_, "ThetaMin must be less than ThetaMax");
        checks.check(RThetaMax_ > ZERO<RealT>, "RThetaMax must be positive");
        checks.check(ports_.out.template get<Wt3p1SignalOutputs::theta>().connected(), "theta output signal must be assigned");

        auto check_attached_signal = [&]<Wt3p1SignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Wt3p1SignalInputs::speedt>("speedt");
        check_attached_signal.template operator()<Wt3p1SignalInputs::wref>("wref");
        check_attached_signal.template operator()<Wt3p1SignalInputs::pord>("pord");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Wt3p1<scalar_type, index_type>::initialize()
      {
        const auto THETA    = static_cast<size_t>(Wt3p1InternalVariables::THETA);
        const auto XW       = static_cast<size_t>(Wt3p1InternalVariables::XW);
        const auto XC       = static_cast<size_t>(Wt3p1InternalVariables::XC);
        const auto EW       = static_cast<size_t>(Wt3p1InternalVariables::EW);
        const auto EP       = static_cast<size_t>(Wt3p1InternalVariables::EP);
        const auto THETAREF = static_cast<size_t>(Wt3p1InternalVariables::THETAREF);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Wt3p1: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT theta = static_cast<RealT>(y[THETA]);

        if (auto port = ports_.in.template get<Wt3p1SignalInputs::speedt>())
        {
          omegat_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Wt3p1SignalInputs::wref>())
        {
          wref_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Wt3p1SignalInputs::pord>())
        {
          pord_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT omegat = static_cast<RealT>(omegat_set_);
        const RealT wref   = static_cast<RealT>(wref_set_);
        const RealT pord   = this->toComponentBase(static_cast<RealT>(pord_set_));

        ret = std::isfinite(theta) && std::isfinite(omegat) && std::isfinite(wref) && std::isfinite(pord);
        if (!ret)
        {
          Log::error() << "Wt3p1: initial values must be finite\n";
          return 1;
        }

        ret = theta >= ThetaMin_ && theta <= ThetaMax_;
        if (!ret)
        {
          Log::error() << "Wt3p1: initial pitch is outside the limits\n";
          return 1;
        }

        const RealT ew        = omegat - wref;
        const RealT ep        = pord - Pset_;
        const RealT tolerance = static_cast<RealT>(1.0e-5);

        ret = Kip_ == ZERO<RealT> || std::abs(ew) <= tolerance;
        if (!ret)
        {
          Log::error() << "Wt3p1: initial turbine speed must equal the speed reference\n";
          return 1;
        }

        ret = ep <= tolerance;
        if (!ret)
        {
          Log::error() << "Wt3p1: initial power order exceeds Pset\n";
          return 1;
        }

        // Distance beyond a limit at which the smooth limiter is closed to rounding
        const RealT closed   = static_cast<RealT>(36.0) / Math::MU<RealT>;
        const RealT xc       = -closed;
        const RealT thetaref = theta;
        const RealT xw       = limiterInput(thetaref - Math::ramp(xc + Kpc_ * ep), ThetaMin_, ThetaMax_) - Kpp_ * ew;

        y[XW]       = xw;
        y[XC]       = xc;
        y[EW]       = ew;
        y[EP]       = ep;
        y[THETAREF] = thetaref;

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
      int Wt3p1<scalar_type, index_type>::tagDifferentiable()
      {
        const auto THETA = static_cast<size_t>(Wt3p1InternalVariables::THETA);
        const auto XW    = static_cast<size_t>(Wt3p1InternalVariables::XW);
        const auto XC    = static_cast<size_t>(Wt3p1InternalVariables::XC);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[THETA] = true;
        tag_[XW]    = true;
        tag_[XC]    = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Wt3p1<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Wt3p1<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGAT = static_cast<size_t>(Wt3p1ExternalVariables::OMEGAT);
        const auto WREF   = static_cast<size_t>(Wt3p1ExternalVariables::WREF);
        const auto PORD   = static_cast<size_t>(Wt3p1ExternalVariables::PORD);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Wt3p1SignalInputs::speedt>())
        {
          ws_indices_[OMEGAT] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Wt3p1SignalInputs::wref>())
        {
          ws_indices_[WREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Wt3p1SignalInputs::pord>())
        {
          ws_indices_[PORD] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Wt3p1<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGAT = static_cast<size_t>(Wt3p1ExternalVariables::OMEGAT);
        const auto WREF   = static_cast<size_t>(Wt3p1ExternalVariables::WREF);
        const auto PORD   = static_cast<size_t>(Wt3p1ExternalVariables::PORD);

        auto* ws = ws_.getData();

        ws[OMEGAT] = omegat_set_;
        ws[WREF]   = wref_set_;
        ws[PORD]   = pord_set_;

        if (auto port = ports_.in.template get<Wt3p1SignalInputs::speedt>())
        {
          ws[OMEGAT] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Wt3p1SignalInputs::wref>())
        {
          ws[WREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Wt3p1SignalInputs::pord>())
        {
          ws[PORD] = port.readSignal();
        }

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();

        evaluateInternalResidual(y, yp, nullptr, ws, f);
        f_.setDataUpdated();

        return 0;
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Wt3p1<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Wt3p1<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto THETA    = static_cast<size_t>(Wt3p1InternalVariables::THETA);
        const auto XW       = static_cast<size_t>(Wt3p1InternalVariables::XW);
        const auto XC       = static_cast<size_t>(Wt3p1InternalVariables::XC);
        const auto EW       = static_cast<size_t>(Wt3p1InternalVariables::EW);
        const auto EP       = static_cast<size_t>(Wt3p1InternalVariables::EP);
        const auto THETAREF = static_cast<size_t>(Wt3p1InternalVariables::THETAREF);

        const auto OMEGAT = static_cast<size_t>(Wt3p1ExternalVariables::OMEGAT);
        const auto WREF   = static_cast<size_t>(Wt3p1ExternalVariables::WREF);
        const auto PORD   = static_cast<size_t>(Wt3p1ExternalVariables::PORD);

        const ScalarT theta    = y[THETA];
        const ScalarT xw       = y[XW];
        const ScalarT xc       = y[XC];
        const ScalarT ew       = y[EW];
        const ScalarT ep       = y[EP];
        const ScalarT thetaref = y[THETAREF];

        const ScalarT theta_dot = yp[THETA];
        const ScalarT xw_dot    = yp[XW];
        const ScalarT xc_dot    = yp[XC];

        const ScalarT omegat = ws[OMEGAT];
        const ScalarT wref   = ws[WREF];
        const ScalarT pord   = this->toComponentBase(ws[PORD]);

        f[THETA]    = -theta_dot + Math::antiwindup(theta, Math::slew((thetaref - theta) / Tp_, RThetaMax_), ThetaMin_, ThetaMax_);
        f[XW]       = -xw_dot + Math::antiwindup(xw, Kip_ * ew, ThetaMin_, ThetaMax_);
        f[XC]       = -xc_dot + awmin(xc, Kic_ * ep, ZERO<RealT>);
        f[EW]       = -ew + omegat - wref;
        f[EP]       = -ep + pord - Pset_;
        f[THETAREF] = -thetaref + Math::clamp(xw + Kpp_ * ew, ThetaMin_, ThetaMax_) + Math::ramp(xc + Kpc_ * ep);

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Smooth anti-windup derivative above a fixed lower bound
       *
       * @param[in] x State limited from below.
       * @param[in] f Unconstrained derivative of @p x.
       * @param[in] xmin Fixed lower bound on @p x.
       * @return Anti-windup-limited derivative.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Wt3p1<scalar_type, index_type>::awmin(ScalarT x, ScalarT f, RealT xmin)
      {
        const ScalarT above = Math::above(x, xmin);
        return (above + (ONE<RealT> - above) * Math::sigmoid(f)) * f;
      }

      /**
       * @brief Invert the smooth clamp on its closed range
       *
       * Used only by initialize(). A value at a limit is inverted a margin inside it.
       *
       * @param[in] value Smooth-clamp output on or between the limits.
       * @param[in] lower Lower limit.
       * @param[in] upper Upper limit.
       * @return Input whose smooth-clamp output equals @p value within the margin.
       */
      template <typename scalar_type, typename index_type>
      typename Wt3p1<scalar_type, index_type>::RealT Wt3p1<scalar_type, index_type>::limiterInput(RealT value, RealT lower, RealT upper) const
      {
        const RealT mu     = Math::MU<RealT>;
        const RealT margin = static_cast<RealT>(1.0e-12);
        const RealT above  = std::max(value - lower, margin);
        const RealT below  = std::max(upper - value, margin);
        return value + (std::log(-std::expm1(-mu * above)) - std::log(-std::expm1(-mu * below))) / mu;
      }

      /**
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Wt3p1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Wt3p1");

        mva_       = reader.readReal(Params::mva).value_or(mva_);
        Tp_        = reader.readNonNegative(Params::Tp).value_or(Tp_);
        Kpp_       = reader.readNonNegative(Params::Kpp).value_or(Kpp_);
        Kip_       = reader.readNonNegative(Params::Kip).value_or(Kip_);
        Kpc_       = reader.readNonNegative(Params::Kpc).value_or(Kpc_);
        Kic_       = reader.readNonNegative(Params::Kic).value_or(Kic_);
        ThetaMin_  = reader.readReal(Params::ThetaMin).value_or(ThetaMin_);
        ThetaMax_  = reader.readReal(Params::ThetaMax).value_or(ThetaMax_);
        RThetaMax_ = reader.readReal(Params::RThetaMax).value_or(RThetaMax_);
        Pset_      = reader.readReal(Params::Pset).value_or(Pset_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Wt3p1<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::theta, [this]
                      { return y_.getData()[static_cast<size_t>(Wt3p1InternalVariables::THETA)]; });
        monitor_->set(Variable::pitchcontrol, [this]
                      { return y_.getData()[static_cast<size_t>(Wt3p1InternalVariables::XW)]; });
        monitor_->set(Variable::pitchcomp, [this]
                      { return y_.getData()[static_cast<size_t>(Wt3p1InternalVariables::XC)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Wt3p1<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Wt3p1: Tp below " << TIME_CONSTANT_MINIMUM << " s is raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Wt3p1<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tp_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tp_ = std::max(Tp_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));
      }
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
