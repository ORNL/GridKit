/**
 * @file Exwtg1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the EXWTG1 rotor-resistance control model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/EXWTG1/Exwtg1.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/EXWTG1/Exwtg1Data.hpp>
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
       * @brief Construct a EXWTG1 rotor-resistance control from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Exwtg1<scalar_type, index_type>::Exwtg1(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Exwtg1InternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Exwtg1<scalar_type, index_type>::~Exwtg1()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Exwtg1<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Exwtg1<scalar_type, index_type>::allocate()
      {
        const auto REXT = static_cast<size_t>(Exwtg1InternalVariables::REXT);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<Exwtg1ExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Exwtg1SignalOutputs::rext>())
        {
          port.link(&y[REXT], &(this->getVariableIndex(static_cast<IdxT>(REXT))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the EXWTG1 configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Exwtg1<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Exwtg1");

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Rmin_ < Rmax_, "Rmin must be less than Rmax");
        checks.check(ports_.out.template get<Exwtg1SignalOutputs::rext>().connected(), "rext output signal must be assigned");
        checks.check(ports_.in.template get<Exwtg1SignalInputs::speed>().connected(), "speed input signal must be assigned");
        checks.check(ports_.in.template get<Exwtg1SignalInputs::pelec>().connected(), "pelec input signal must be assigned");

        auto check_attached_signal = [&]<Exwtg1SignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Exwtg1SignalInputs::speed>("speed");
        check_attached_signal.template operator()<Exwtg1SignalInputs::pelec>("pelec");
        check_attached_signal.template operator()<Exwtg1SignalInputs::wref>("wref");
        check_attached_signal.template operator()<Exwtg1SignalInputs::rref>("rref");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Exwtg1<scalar_type, index_type>::initialize()
      {
        const auto XR   = static_cast<size_t>(Exwtg1InternalVariables::XR);
        const auto XW   = static_cast<size_t>(Exwtg1InternalVariables::XW);
        const auto XD   = static_cast<size_t>(Exwtg1InternalVariables::XD);
        const auto REXT = static_cast<size_t>(Exwtg1InternalVariables::REXT);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Exwtg1: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT rext = static_cast<RealT>(y[REXT]);

        if (auto port = ports_.in.template get<Exwtg1SignalInputs::speed>())
        {
          omega_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Exwtg1SignalInputs::pelec>())
        {
          pelec_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT omega = static_cast<RealT>(omega_set_);
        const RealT pelec = this->toComponentBase(static_cast<RealT>(pelec_set_));

        ret = std::isfinite(rext) && std::isfinite(omega) && std::isfinite(pelec);
        if (!ret)
        {
          Log::error() << "Exwtg1: initial values must be finite\n";
          return 1;
        }

        ret = rext >= Rmin_ && rext <= Rmax_;
        if (!ret)
        {
          Log::error() << "Exwtg1: initial external rotor resistance is outside the limits\n";
          return 1;
        }

        const RealT xr = limiterInput((rext - Rmin_) / dR_, ZERO<RealT>, ONE<RealT>);
        const RealT xw = ZERO<RealT>;
        const RealT xd = pelec;

        y[XR] = xr;
        y[XW] = xw;
        y[XD] = xd;

        wref_set_ = omega;
        if (auto port = ports_.in.template get<Exwtg1SignalInputs::wref>())
        {
          port.writeValue(wref_set_);
        }
        rref_set_ = Rmin_ + dR_ * xr;
        if (auto port = ports_.in.template get<Exwtg1SignalInputs::rref>())
        {
          port.writeValue(rref_set_);
        }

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
      int Exwtg1<scalar_type, index_type>::tagDifferentiable()
      {
        const auto XR = static_cast<size_t>(Exwtg1InternalVariables::XR);
        const auto XW = static_cast<size_t>(Exwtg1InternalVariables::XW);
        const auto XD = static_cast<size_t>(Exwtg1InternalVariables::XD);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XR] = true;
        tag_[XW] = true;
        tag_[XD] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Exwtg1<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Exwtg1<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA = static_cast<size_t>(Exwtg1ExternalVariables::OMEGA);
        const auto PELEC = static_cast<size_t>(Exwtg1ExternalVariables::PELEC);
        const auto WREF  = static_cast<size_t>(Exwtg1ExternalVariables::WREF);
        const auto RREF  = static_cast<size_t>(Exwtg1ExternalVariables::RREF);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Exwtg1SignalInputs::speed>())
        {
          ws_indices_[OMEGA] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Exwtg1SignalInputs::pelec>())
        {
          ws_indices_[PELEC] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Exwtg1SignalInputs::wref>())
        {
          ws_indices_[WREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Exwtg1SignalInputs::rref>())
        {
          ws_indices_[RREF] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Exwtg1<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA = static_cast<size_t>(Exwtg1ExternalVariables::OMEGA);
        const auto PELEC = static_cast<size_t>(Exwtg1ExternalVariables::PELEC);
        const auto WREF  = static_cast<size_t>(Exwtg1ExternalVariables::WREF);
        const auto RREF  = static_cast<size_t>(Exwtg1ExternalVariables::RREF);

        auto* ws = ws_.getData();

        ws[OMEGA] = omega_set_;
        ws[PELEC] = pelec_set_;
        ws[WREF]  = wref_set_;
        ws[RREF]  = rref_set_;

        if (auto port = ports_.in.template get<Exwtg1SignalInputs::speed>())
        {
          ws[OMEGA] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Exwtg1SignalInputs::pelec>())
        {
          ws[PELEC] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Exwtg1SignalInputs::wref>())
        {
          ws[WREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Exwtg1SignalInputs::rref>())
        {
          ws[RREF] = port.readSignal();
        }

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();

        evaluateInternalResidual(y, yp, nullptr, ws, f);
        f_.setDataUpdated();

        return 0;
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Exwtg1<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Exwtg1<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto XR   = static_cast<size_t>(Exwtg1InternalVariables::XR);
        const auto XW   = static_cast<size_t>(Exwtg1InternalVariables::XW);
        const auto XD   = static_cast<size_t>(Exwtg1InternalVariables::XD);
        const auto REXT = static_cast<size_t>(Exwtg1InternalVariables::REXT);

        const auto OMEGA = static_cast<size_t>(Exwtg1ExternalVariables::OMEGA);
        const auto PELEC = static_cast<size_t>(Exwtg1ExternalVariables::PELEC);
        const auto WREF  = static_cast<size_t>(Exwtg1ExternalVariables::WREF);
        const auto RREF  = static_cast<size_t>(Exwtg1ExternalVariables::RREF);

        const ScalarT xr   = y[XR];
        const ScalarT xw   = y[XW];
        const ScalarT xd   = y[XD];
        const ScalarT rext = y[REXT];

        const ScalarT xr_dot = yp[XR];
        const ScalarT xw_dot = yp[XW];
        const ScalarT xd_dot = yp[XD];

        const ScalarT omega = ws[OMEGA];
        const ScalarT pelec = this->toComponentBase(ws[PELEC]);
        const ScalarT wref  = ws[WREF];
        const ScalarT rref  = ws[RREF];

        const ScalarT ew = wref - omega;
        const ScalarT u  = rref + Kw_ * Math::leadlag(ew, xw, Tw1_, Tw2_) + Kdp_ / Tdp_ * (pelec - xd);

        f[XR]   = -xr_dot + Math::antiwindup(xr, ((u - Rmin_) / dR_ - xr) / Ta_, ZERO<RealT>, ONE<RealT>);
        f[XW]   = -xw_dot + (ew - xw) / Tw2_;
        f[XD]   = -xd_dot + (pelec - xd) / Tdp_;
        f[REXT] = -rext + Rmin_ + dR_ * Math::clamp(xr, ZERO<RealT>, ONE<RealT>);

        return 0;
      }

      //
      //  Private methods
      //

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
      typename Exwtg1<scalar_type, index_type>::RealT Exwtg1<scalar_type, index_type>::limiterInput(RealT value, RealT lower, RealT upper) const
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
      void Exwtg1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Exwtg1");

        mva_  = reader.readReal(Params::mva).value_or(mva_);
        Ta_   = reader.readNonNegative(Params::Ta).value_or(Ta_);
        Kdp_  = reader.readNonNegative(Params::Kdp).value_or(Kdp_);
        Tdp_  = reader.readNonNegative(Params::Tdp).value_or(Tdp_);
        Kw_   = reader.readReal(Params::Kw).value_or(Kw_);
        Tw1_  = reader.readNonNegative(Params::Tw1).value_or(Tw1_);
        Tw2_  = reader.readNonNegative(Params::Tw2).value_or(Tw2_);
        Rmax_ = reader.readReal(Params::Rmax).value_or(Rmax_);
        Rmin_ = reader.readNonNegative(Params::Rmin).value_or(Rmin_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Exwtg1<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::rext, [this]
                      { return y_.getData()[static_cast<size_t>(Exwtg1InternalVariables::REXT)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Exwtg1<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Exwtg1: Ta, Tdp, and Tw2 below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Exwtg1<scalar_type, index_type>::setDerivedParameters()
      {
        if (Ta_ < TIME_CONSTANT_MINIMUM || Tdp_ < TIME_CONSTANT_MINIMUM || Tw2_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Ta_  = std::max(Ta_, TIME_CONSTANT_MINIMUM);
        Tdp_ = std::max(Tdp_, TIME_CONSTANT_MINIMUM);
        Tw2_ = std::max(Tw2_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        dR_ = Rmax_ - Rmin_;
      }
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
