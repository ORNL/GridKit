/**
 * @file Hygov2Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the HYGOV2 governor model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/HYGOV2/Hygov2.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/HYGOV2/Hygov2Data.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Construct a HYGOV2 governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Hygov2<scalar_type, index_type>::Hygov2(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Hygov2InternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Hygov2<scalar_type, index_type>::~Hygov2()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Hygov2<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Hygov2<scalar_type, index_type>::allocate()
      {
        const auto PMECH = static_cast<size_t>(Hygov2InternalVariables::PMECH);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<Hygov2ExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Hygov2SignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &(this->getVariableIndex(static_cast<IdxT>(PMECH))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the HYGOV2 configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Hygov2<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Hygov2");

        checks.check(va_component_base_ > ZERO<RealT>, "Trate must be positive");
        checks.check(Ka_ > ZERO<RealT>, "Ka must be positive");
        checks.check(Vgmax_ > ZERO<RealT>, "Vgmax must be positive");
        checks.check(Gmin_ < Gmax_, "Gmin must be less than Gmax");
        checks.check(Pmax_ > ZERO<RealT>, "Pmax must be positive");
        checks.check(dbL_ <= ZERO<RealT> && ZERO<RealT> <= dbH_, "dbL must be nonpositive and dbH nonnegative");
        checks.check(ports_.out.template get<Hygov2SignalOutputs::pmech>().connected(), "pmech output signal must be assigned");

        auto check_attached_signal = [&]<Hygov2SignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Hygov2SignalInputs::speed>("speed");
        check_attached_signal.template operator()<Hygov2SignalInputs::pref>("pref");
        check_attached_signal.template operator()<Hygov2SignalInputs::paux>("paux");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Hygov2<scalar_type, index_type>::initialize()
      {
        const auto XI    = static_cast<size_t>(Hygov2InternalVariables::XI);
        const auto XA    = static_cast<size_t>(Hygov2InternalVariables::XA);
        const auto XV    = static_cast<size_t>(Hygov2InternalVariables::XV);
        const auto XR    = static_cast<size_t>(Hygov2InternalVariables::XR);
        const auto XG    = static_cast<size_t>(Hygov2InternalVariables::XG);
        const auto XT    = static_cast<size_t>(Hygov2InternalVariables::XT);
        const auto G     = static_cast<size_t>(Hygov2InternalVariables::G);
        const auto PMECH = static_cast<size_t>(Hygov2InternalVariables::PMECH);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Hygov2: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT pmech = static_cast<RealT>(y[PMECH]);

        if (auto port = ports_.in.template get<Hygov2SignalInputs::speed>())
        {
          omega_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Hygov2SignalInputs::paux>())
        {
          paux_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT omega = static_cast<RealT>(omega_set_);
        const RealT paux  = this->toComponentBase(static_cast<RealT>(paux_set_));

        ret = std::isfinite(pmech) && std::isfinite(omega) && std::isfinite(paux);
        if (!ret)
        {
          Log::error() << "Hygov2: initial values must be finite\n";
          return 1;
        }

        ret = omega == ZERO<RealT> || Ki_ == ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Hygov2: initial speed deviation must be zero\n";
          return 1;
        }

        const RealT g = this->toComponentBase(pmech) / Pmax_;

        ret = g > Gmin_ && g < Gmax_;
        if (!ret)
        {
          Log::error() << "Hygov2: initial gate position is outside the limits\n";
          return 1;
        }

        const RealT xg  = inverseClamp(g, Gmin_, Gmax_);
        const RealT xt  = g;
        const RealT xr  = g;
        const RealT xi  = ZERO<RealT>;
        const RealT xa  = ZERO<RealT>;
        const RealT xv  = ZERO<RealT>;
        const RealT wdb = Math::deadband2(freq_system_base_ * omega, freq_system_base_ * dbL_, freq_system_base_ * dbH_) / freq_system_base_;

        y[XI] = xi;
        y[XA] = xa;
        y[XV] = xv;
        y[XR] = xr;
        y[XG] = xg;
        y[XT] = xt;
        y[G]  = g;

        pref_set_ = this->toSystemBase(Kp_ * wdb + R_ * g - paux);
        if (auto port = ports_.in.template get<Hygov2SignalInputs::pref>())
        {
          port.writeValue(pref_set_);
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
      int Hygov2<scalar_type, index_type>::tagDifferentiable()
      {
        const auto XI = static_cast<size_t>(Hygov2InternalVariables::XI);
        const auto XA = static_cast<size_t>(Hygov2InternalVariables::XA);
        const auto XV = static_cast<size_t>(Hygov2InternalVariables::XV);
        const auto XR = static_cast<size_t>(Hygov2InternalVariables::XR);
        const auto XG = static_cast<size_t>(Hygov2InternalVariables::XG);
        const auto XT = static_cast<size_t>(Hygov2InternalVariables::XT);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XI] = true;
        tag_[XA] = true;
        tag_[XV] = true;
        tag_[XR] = true;
        tag_[XG] = true;
        tag_[XT] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Hygov2<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Hygov2<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA = static_cast<size_t>(Hygov2ExternalVariables::OMEGA);
        const auto PREF  = static_cast<size_t>(Hygov2ExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(Hygov2ExternalVariables::PAUX);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Hygov2SignalInputs::speed>())
        {
          ws_indices_[OMEGA] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Hygov2SignalInputs::pref>())
        {
          ws_indices_[PREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Hygov2SignalInputs::paux>())
        {
          ws_indices_[PAUX] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Hygov2<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA = static_cast<size_t>(Hygov2ExternalVariables::OMEGA);
        const auto PREF  = static_cast<size_t>(Hygov2ExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(Hygov2ExternalVariables::PAUX);

        auto* ws = ws_.getData();

        ws[OMEGA] = omega_set_;
        ws[PREF]  = pref_set_;
        ws[PAUX]  = paux_set_;

        if (auto port = ports_.in.template get<Hygov2SignalInputs::speed>())
        {
          ws[OMEGA] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Hygov2SignalInputs::pref>())
        {
          ws[PREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Hygov2SignalInputs::paux>())
        {
          ws[PAUX] = port.readSignal();
        }

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();

        evaluateInternalResidual(y, yp, nullptr, ws, f);
        f_.setDataUpdated();

        return 0;
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Hygov2<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Hygov2<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto XI    = static_cast<size_t>(Hygov2InternalVariables::XI);
        const auto XA    = static_cast<size_t>(Hygov2InternalVariables::XA);
        const auto XV    = static_cast<size_t>(Hygov2InternalVariables::XV);
        const auto XR    = static_cast<size_t>(Hygov2InternalVariables::XR);
        const auto XG    = static_cast<size_t>(Hygov2InternalVariables::XG);
        const auto XT    = static_cast<size_t>(Hygov2InternalVariables::XT);
        const auto G     = static_cast<size_t>(Hygov2InternalVariables::G);
        const auto PMECH = static_cast<size_t>(Hygov2InternalVariables::PMECH);

        const auto OMEGA = static_cast<size_t>(Hygov2ExternalVariables::OMEGA);
        const auto PREF  = static_cast<size_t>(Hygov2ExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(Hygov2ExternalVariables::PAUX);

        const ScalarT xi    = y[XI];
        const ScalarT xa    = y[XA];
        const ScalarT xv    = y[XV];
        const ScalarT xr    = y[XR];
        const ScalarT xg    = y[XG];
        const ScalarT xt    = y[XT];
        const ScalarT g     = y[G];
        const ScalarT pmech = y[PMECH];

        const ScalarT xi_dot = yp[XI];
        const ScalarT xa_dot = yp[XA];
        const ScalarT xv_dot = yp[XV];
        const ScalarT xr_dot = yp[XR];
        const ScalarT xg_dot = yp[XG];
        const ScalarT xt_dot = yp[XT];

        const ScalarT omega = ws[OMEGA];
        const ScalarT pref  = this->toComponentBase(ws[PREF]);
        const ScalarT paux  = this->toComponentBase(ws[PAUX]);

        const ScalarT wdb = Math::deadband2(freq_system_base_ * omega, freq_system_base_ * dbL_, freq_system_base_ * dbH_) / freq_system_base_;
        const ScalarT err = pref + paux - Kp_ * wdb - xi - R_ * g - Rtemp_ * (g - xr);
        const ScalarT ua  = xa + Ka_ * T1_ / T3_ * err;

        f[XI]    = -xi_dot + Ki_ * wdb;
        f[XA]    = -xa_dot + Ka_ / T3_ * err;
        f[XV]    = -xv_dot + (ua - xv) / T4_;
        f[XR]    = -xr_dot + (g - xr) / Tr_;
        f[XG]    = -xg_dot + Math::clamp(Math::leadlag(ua, xv, T2_, T4_), -Vgmax_, Vgmax_);
        f[XT]    = -xt_dot + (g - xt) / T6_;
        f[G]     = -g + Math::clamp(xg, Gmin_, Gmax_);
        f[PMECH] = -this->toComponentBase(pmech) + Pmax_ * Math::leadlag(g, xt, -T5_, T6_);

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
      typename Hygov2<scalar_type, index_type>::RealT Hygov2<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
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
      void Hygov2<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Hygov2");

        // A missing rating leaves the zero component base that verify() rejects
        if (const auto rating = reader.readReal(Params::Trate))
        {
          this->setComponentBase(*rating * static_cast<RealT>(1.0e6));
        }
        Kp_    = reader.readReal(Params::Kp).value_or(Kp_);
        Ki_    = reader.readReal(Params::Ki).value_or(Ki_);
        Ka_    = reader.readReal(Params::Ka).value_or(Ka_);
        T1_    = reader.readNonNegative(Params::T1).value_or(T1_);
        T2_    = reader.readNonNegative(Params::T2).value_or(T2_);
        T3_    = reader.readNonNegative(Params::T3).value_or(T3_);
        T4_    = reader.readNonNegative(Params::T4).value_or(T4_);
        T5_    = reader.readNonNegative(Params::T5).value_or(T5_);
        T6_    = reader.readNonNegative(Params::T6).value_or(T6_);
        Tr_    = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Rtemp_ = reader.readReal(Params::Rtemp).value_or(Rtemp_);
        R_     = reader.readReal(Params::R).value_or(R_);
        Vgmax_ = reader.readReal(Params::Vgmax).value_or(Vgmax_);
        Gmax_  = reader.readReal(Params::Gmax).value_or(Gmax_);
        Gmin_  = reader.readReal(Params::Gmin).value_or(Gmin_);
        Pmax_  = reader.readReal(Params::Pmax).value_or(Pmax_);
        dbH_   = reader.readReal(Params::dbH).value_or(dbH_);
        dbL_   = reader.readReal(Params::dbL).value_or(dbL_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Hygov2<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[static_cast<size_t>(Hygov2InternalVariables::PMECH)]; });
        monitor_->set(Variable::gate, [this]
                      { return y_.getData()[static_cast<size_t>(Hygov2InternalVariables::G)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Hygov2<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Hygov2: T3, T4, T6, and Tr below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Hygov2<scalar_type, index_type>::setDerivedParameters()
      {
        if (T3_ < TIME_CONSTANT_MINIMUM || T4_ < TIME_CONSTANT_MINIMUM || T6_ < TIME_CONSTANT_MINIMUM || Tr_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        T3_ = std::max(T3_, TIME_CONSTANT_MINIMUM);
        T4_ = std::max(T4_, TIME_CONSTANT_MINIMUM);
        T6_ = std::max(T6_, TIME_CONSTANT_MINIMUM);
        Tr_ = std::max(Tr_, TIME_CONSTANT_MINIMUM);
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
