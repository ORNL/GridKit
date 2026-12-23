/**
 * @file Ieeeg3Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the IEEEG3 governor model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/IEEEG3/Ieeeg3.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/IEEEG3/Ieeeg3Data.hpp>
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
       * @brief Construct a IEEEG3 governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Ieeeg3<scalar_type, index_type>::Ieeeg3(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Ieeeg3InternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Ieeeg3<scalar_type, index_type>::~Ieeeg3()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Ieeeg3<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Ieeeg3<scalar_type, index_type>::allocate()
      {
        const auto PMECH = static_cast<size_t>(Ieeeg3InternalVariables::PMECH);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<Ieeeg3ExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Ieeeg3SignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &(this->getVariableIndex(static_cast<IdxT>(PMECH))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the IEEEG3 configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Ieeeg3<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Ieeeg3");

        checks.check(va_component_base_ > ZERO<RealT>, "Trate must be positive");
        checks.check(Uc_ < ZERO<RealT> && Uo_ > ZERO<RealT>, "Uc must be negative and Uo positive");
        checks.check(Pmin_ < Pmax_, "Pmin must be less than Pmax");
        checks.check(A11_ > ZERO<RealT> && A23_ > ZERO<RealT>, "A11 and A23 must be positive");
        checks.check(ports_.out.template get<Ieeeg3SignalOutputs::pmech>().connected(), "pmech output signal must be assigned");

        auto check_attached_signal = [&]<Ieeeg3SignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Ieeeg3SignalInputs::speed>("speed");
        check_attached_signal.template operator()<Ieeeg3SignalInputs::pref>("pref");
        check_attached_signal.template operator()<Ieeeg3SignalInputs::paux>("paux");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Ieeeg3<scalar_type, index_type>::initialize()
      {
        const auto XT    = static_cast<size_t>(Ieeeg3InternalVariables::XT);
        const auto V     = static_cast<size_t>(Ieeeg3InternalVariables::V);
        const auto G     = static_cast<size_t>(Ieeeg3InternalVariables::G);
        const auto XR    = static_cast<size_t>(Ieeeg3InternalVariables::XR);
        const auto PMECH = static_cast<size_t>(Ieeeg3InternalVariables::PMECH);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Ieeeg3: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT pmech = static_cast<RealT>(y[PMECH]);

        if (auto port = ports_.in.template get<Ieeeg3SignalInputs::speed>())
        {
          omega_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Ieeeg3SignalInputs::paux>())
        {
          paux_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT omega = static_cast<RealT>(omega_set_);
        const RealT paux  = this->toComponentBase(static_cast<RealT>(paux_set_));

        ret = std::isfinite(pmech) && std::isfinite(omega) && std::isfinite(paux);
        if (!ret)
        {
          Log::error() << "Ieeeg3: initial values must be finite\n";
          return 1;
        }

        const RealT g = this->toComponentBase(pmech) / A23_;

        ret = g >= Pmin_ && g <= Pmax_;
        if (!ret)
        {
          Log::error() << "Ieeeg3: initial gate position is outside the limits\n";
          return 1;
        }

        const RealT xt = g;
        const RealT xr = g;
        const RealT v  = inverseClamp(ZERO<RealT>, Uc_, Uo_);

        y[XT] = xt;
        y[V]  = v;
        y[G]  = g;
        y[XR] = xr;

        pref_set_ = this->toSystemBase(omega + Rperm_ * g + Tg_ * v - paux);
        if (auto port = ports_.in.template get<Ieeeg3SignalInputs::pref>())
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
      int Ieeeg3<scalar_type, index_type>::tagDifferentiable()
      {
        const auto XT = static_cast<size_t>(Ieeeg3InternalVariables::XT);
        const auto V  = static_cast<size_t>(Ieeeg3InternalVariables::V);
        const auto G  = static_cast<size_t>(Ieeeg3InternalVariables::G);
        const auto XR = static_cast<size_t>(Ieeeg3InternalVariables::XR);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XT] = true;
        tag_[V]  = true;
        tag_[G]  = true;
        tag_[XR] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Ieeeg3<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Ieeeg3<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA = static_cast<size_t>(Ieeeg3ExternalVariables::OMEGA);
        const auto PREF  = static_cast<size_t>(Ieeeg3ExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(Ieeeg3ExternalVariables::PAUX);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Ieeeg3SignalInputs::speed>())
        {
          ws_indices_[OMEGA] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ieeeg3SignalInputs::pref>())
        {
          ws_indices_[PREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ieeeg3SignalInputs::paux>())
        {
          ws_indices_[PAUX] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Ieeeg3<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA = static_cast<size_t>(Ieeeg3ExternalVariables::OMEGA);
        const auto PREF  = static_cast<size_t>(Ieeeg3ExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(Ieeeg3ExternalVariables::PAUX);

        auto* ws = ws_.getData();

        ws[OMEGA] = omega_set_;
        ws[PREF]  = pref_set_;
        ws[PAUX]  = paux_set_;

        if (auto port = ports_.in.template get<Ieeeg3SignalInputs::speed>())
        {
          ws[OMEGA] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ieeeg3SignalInputs::pref>())
        {
          ws[PREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ieeeg3SignalInputs::paux>())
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
      const Model::VariableMonitorBase* Ieeeg3<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Ieeeg3<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto XT    = static_cast<size_t>(Ieeeg3InternalVariables::XT);
        const auto V     = static_cast<size_t>(Ieeeg3InternalVariables::V);
        const auto G     = static_cast<size_t>(Ieeeg3InternalVariables::G);
        const auto XR    = static_cast<size_t>(Ieeeg3InternalVariables::XR);
        const auto PMECH = static_cast<size_t>(Ieeeg3InternalVariables::PMECH);

        const auto OMEGA = static_cast<size_t>(Ieeeg3ExternalVariables::OMEGA);
        const auto PREF  = static_cast<size_t>(Ieeeg3ExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(Ieeeg3ExternalVariables::PAUX);

        const ScalarT xt    = y[XT];
        const ScalarT v     = y[V];
        const ScalarT g     = y[G];
        const ScalarT xr    = y[XR];
        const ScalarT pmech = y[PMECH];

        const ScalarT xt_dot = yp[XT];
        const ScalarT v_dot  = yp[V];
        const ScalarT g_dot  = yp[G];
        const ScalarT xr_dot = yp[XR];

        const ScalarT omega = ws[OMEGA];
        const ScalarT pref  = this->toComponentBase(ws[PREF]);
        const ScalarT paux  = this->toComponentBase(ws[PAUX]);

        const ScalarT err = pref + paux - omega - Rperm_ * g - Rtemp_ * (g - xr);

        f[XT]    = -xt_dot + (g - xt) / Tlag_;
        f[V]     = -v_dot + Math::antiwindup(v, (err / Tg_ - v) / Tp_, Uc_, Uo_);
        f[G]     = -g_dot + Math::antiwindup(g, Math::clamp(v, Uc_, Uo_), Pmin_, Pmax_);
        f[XR]    = -xr_dot + (g - xr) / Tr_;
        f[PMECH] = -this->toComponentBase(pmech) + A23_ * Math::leadlag(g, xt, Tlead_, Tlag_);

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
      typename Ieeeg3<scalar_type, index_type>::RealT Ieeeg3<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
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
      void Ieeeg3<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Ieeeg3");

        // A missing rating leaves the zero component base that verify() rejects
        if (const auto rating = reader.readReal(Params::Trate))
        {
          this->setComponentBase(*rating * static_cast<RealT>(1.0e6));
        }
        Tg_    = reader.readNonNegative(Params::Tg).value_or(Tg_);
        Tp_    = reader.readNonNegative(Params::Tp).value_or(Tp_);
        Uo_    = reader.readReal(Params::Uo).value_or(Uo_);
        Uc_    = reader.readReal(Params::Uc).value_or(Uc_);
        Pmax_  = reader.readReal(Params::Pmax).value_or(Pmax_);
        Pmin_  = reader.readReal(Params::Pmin).value_or(Pmin_);
        Rperm_ = reader.readReal(Params::Rperm).value_or(Rperm_);
        Rtemp_ = reader.readReal(Params::Rtemp).value_or(Rtemp_);
        Tr_    = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Tw_    = reader.readNonNegative(Params::Tw).value_or(Tw_);
        A11_   = reader.readReal(Params::A11).value_or(A11_);
        A13_   = reader.readReal(Params::A13).value_or(A13_);
        A21_   = reader.readReal(Params::A21).value_or(A21_);
        A23_   = reader.readReal(Params::A23).value_or(A23_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Ieeeg3<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[static_cast<size_t>(Ieeeg3InternalVariables::PMECH)]; });
        monitor_->set(Variable::gate, [this]
                      { return y_.getData()[static_cast<size_t>(Ieeeg3InternalVariables::G)]; });
        monitor_->set(Variable::velocity, [this]
                      { return y_.getData()[static_cast<size_t>(Ieeeg3InternalVariables::V)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Ieeeg3<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Ieeeg3: Tg, Tp, Tr, and Tw below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Ieeeg3<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tg_ < TIME_CONSTANT_MINIMUM || Tp_ < TIME_CONSTANT_MINIMUM || Tr_ < TIME_CONSTANT_MINIMUM || Tw_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tg_ = std::max(Tg_, TIME_CONSTANT_MINIMUM);
        Tp_ = std::max(Tp_, TIME_CONSTANT_MINIMUM);
        Tr_ = std::max(Tr_, TIME_CONSTANT_MINIMUM);
        Tw_ = std::max(Tw_, TIME_CONSTANT_MINIMUM);

        Tlead_ = (A11_ - A13_ * A21_ / A23_) * Tw_;
        Tlag_  = A11_ * Tw_;
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
