/**
 * @file Tgov2Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the TGOV2 governor model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/TGOV2/Tgov2.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/TGOV2/Tgov2Data.hpp>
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
       * @brief Construct a TGOV2 governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Tgov2<scalar_type, index_type>::Tgov2(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Tgov2InternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Tgov2<scalar_type, index_type>::~Tgov2()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Tgov2<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Tgov2<scalar_type, index_type>::allocate()
      {
        const auto PMECH = static_cast<size_t>(Tgov2InternalVariables::PMECH);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<Tgov2ExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Tgov2SignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &(this->getVariableIndex(static_cast<IdxT>(PMECH))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the TGOV2 configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Tgov2<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Tgov2");

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(R_ > ZERO<RealT>, "R must be positive");
        checks.check(Vmin_ <= Vmax_, "Vmin must not exceed Vmax");
        checks.check(ports_.out.template get<Tgov2SignalOutputs::pmech>().connected(), "pmech output signal must be assigned");

        auto check_attached_signal = [&]<Tgov2SignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Tgov2SignalInputs::speed>("speed");
        check_attached_signal.template operator()<Tgov2SignalInputs::ivalve>("ivalve");
        check_attached_signal.template operator()<Tgov2SignalInputs::pref>("pref");
        check_attached_signal.template operator()<Tgov2SignalInputs::paux>("paux");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Tgov2<scalar_type, index_type>::initialize()
      {
        const auto VT    = static_cast<size_t>(Tgov2InternalVariables::VT);
        const auto PRH   = static_cast<size_t>(Tgov2InternalVariables::PRH);
        const auto PIV   = static_cast<size_t>(Tgov2InternalVariables::PIV);
        const auto PMECH = static_cast<size_t>(Tgov2InternalVariables::PMECH);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Tgov2: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT pmech = static_cast<RealT>(y[PMECH]);

        if (auto port = ports_.in.template get<Tgov2SignalInputs::speed>())
        {
          omega_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Tgov2SignalInputs::ivalve>())
        {
          ivalve_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Tgov2SignalInputs::paux>())
        {
          paux_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT omega  = static_cast<RealT>(omega_set_);
        const RealT ivalve = static_cast<RealT>(ivalve_set_);
        const RealT paux   = this->toComponentBase(static_cast<RealT>(paux_set_));

        ret = std::isfinite(pmech) && std::isfinite(omega) && std::isfinite(ivalve) && std::isfinite(paux);
        if (!ret)
        {
          Log::error() << "Tgov2: initial values must be finite\n";
          return 1;
        }

        const RealT share = K_ + ivalve * (ONE<RealT> - K_);

        ret = share > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Tgov2: initial intercept valve position leaves no turbine power\n";
          return 1;
        }

        const RealT vt = (this->toComponentBase(pmech) + Dt_ * omega) / share;

        ret = vt >= Vmin_ && vt <= Vmax_;
        if (!ret)
        {
          Log::error() << "Tgov2: initial throttle position is outside the limits\n";
          return 1;
        }

        const RealT prh = (ONE<RealT> - K_) * vt;
        const RealT piv = ivalve * prh;

        y[VT]  = vt;
        y[PRH] = prh;
        y[PIV] = piv;

        pref_set_ = this->toSystemBase(R_ * vt + omega - paux);
        if (auto port = ports_.in.template get<Tgov2SignalInputs::pref>())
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
      int Tgov2<scalar_type, index_type>::tagDifferentiable()
      {
        const auto VT  = static_cast<size_t>(Tgov2InternalVariables::VT);
        const auto PRH = static_cast<size_t>(Tgov2InternalVariables::PRH);
        const auto PIV = static_cast<size_t>(Tgov2InternalVariables::PIV);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VT]  = true;
        tag_[PRH] = true;
        tag_[PIV] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Tgov2<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Tgov2<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA  = static_cast<size_t>(Tgov2ExternalVariables::OMEGA);
        const auto IVALVE = static_cast<size_t>(Tgov2ExternalVariables::IVALVE);
        const auto PREF   = static_cast<size_t>(Tgov2ExternalVariables::PREF);
        const auto PAUX   = static_cast<size_t>(Tgov2ExternalVariables::PAUX);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Tgov2SignalInputs::speed>())
        {
          ws_indices_[OMEGA] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Tgov2SignalInputs::ivalve>())
        {
          ws_indices_[IVALVE] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Tgov2SignalInputs::pref>())
        {
          ws_indices_[PREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Tgov2SignalInputs::paux>())
        {
          ws_indices_[PAUX] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Tgov2<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA  = static_cast<size_t>(Tgov2ExternalVariables::OMEGA);
        const auto IVALVE = static_cast<size_t>(Tgov2ExternalVariables::IVALVE);
        const auto PREF   = static_cast<size_t>(Tgov2ExternalVariables::PREF);
        const auto PAUX   = static_cast<size_t>(Tgov2ExternalVariables::PAUX);

        auto* ws = ws_.getData();

        ws[OMEGA]  = omega_set_;
        ws[IVALVE] = ivalve_set_;
        ws[PREF]   = pref_set_;
        ws[PAUX]   = paux_set_;

        if (auto port = ports_.in.template get<Tgov2SignalInputs::speed>())
        {
          ws[OMEGA] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Tgov2SignalInputs::ivalve>())
        {
          ws[IVALVE] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Tgov2SignalInputs::pref>())
        {
          ws[PREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Tgov2SignalInputs::paux>())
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
      const Model::VariableMonitorBase* Tgov2<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Tgov2<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto VT    = static_cast<size_t>(Tgov2InternalVariables::VT);
        const auto PRH   = static_cast<size_t>(Tgov2InternalVariables::PRH);
        const auto PIV   = static_cast<size_t>(Tgov2InternalVariables::PIV);
        const auto PMECH = static_cast<size_t>(Tgov2InternalVariables::PMECH);

        const auto OMEGA  = static_cast<size_t>(Tgov2ExternalVariables::OMEGA);
        const auto IVALVE = static_cast<size_t>(Tgov2ExternalVariables::IVALVE);
        const auto PREF   = static_cast<size_t>(Tgov2ExternalVariables::PREF);
        const auto PAUX   = static_cast<size_t>(Tgov2ExternalVariables::PAUX);

        const ScalarT vt    = y[VT];
        const ScalarT prh   = y[PRH];
        const ScalarT piv   = y[PIV];
        const ScalarT pmech = y[PMECH];

        const ScalarT vt_dot  = yp[VT];
        const ScalarT prh_dot = yp[PRH];
        const ScalarT piv_dot = yp[PIV];

        const ScalarT omega  = ws[OMEGA];
        const ScalarT ivalve = ws[IVALVE];
        const ScalarT pref   = this->toComponentBase(ws[PREF]);
        const ScalarT paux   = this->toComponentBase(ws[PAUX]);

        f[VT]    = -vt_dot + Math::antiwindup(vt, ((pref + paux - omega) / R_ - vt) / T1_, Vmin_, Vmax_);
        f[PRH]   = -prh_dot + ((ONE<RealT> - K_) * vt - prh) / T3_;
        f[PIV]   = -piv_dot + (ivalve * prh - piv) / Tt_;
        f[PMECH] = -this->toComponentBase(pmech) + K_ * vt + piv - Dt_ * omega;

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Tgov2<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Tgov2");

        mva_  = reader.readReal(Params::mva).value_or(mva_);
        R_    = reader.readReal(Params::R).value_or(R_);
        T1_   = reader.readNonNegative(Params::T1).value_or(T1_);
        Vmax_ = reader.readReal(Params::Vmax).value_or(Vmax_);
        Vmin_ = reader.readReal(Params::Vmin).value_or(Vmin_);
        K_    = reader.readReal(Params::K).value_or(K_);
        T3_   = reader.readNonNegative(Params::T3).value_or(T3_);
        Dt_   = reader.readReal(Params::Dt).value_or(Dt_);
        Tt_   = reader.readNonNegative(Params::Tt).value_or(Tt_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Tgov2<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[static_cast<size_t>(Tgov2InternalVariables::PMECH)]; });
        monitor_->set(Variable::valve, [this]
                      { return y_.getData()[static_cast<size_t>(Tgov2InternalVariables::VT)]; });
        monitor_->set(Variable::reheat, [this]
                      { return y_.getData()[static_cast<size_t>(Tgov2InternalVariables::PRH)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Tgov2<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Tgov2: T1, T3, and Tt below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Tgov2<scalar_type, index_type>::setDerivedParameters()
      {
        if (T1_ < TIME_CONSTANT_MINIMUM || T3_ < TIME_CONSTANT_MINIMUM || Tt_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        T1_ = std::max(T1_, TIME_CONSTANT_MINIMUM);
        T3_ = std::max(T3_, TIME_CONSTANT_MINIMUM);
        Tt_ = std::max(Tt_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
