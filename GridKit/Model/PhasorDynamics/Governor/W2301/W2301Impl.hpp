/**
 * @file W2301Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the W2301 governor model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/W2301/W2301.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/W2301/W2301Data.hpp>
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
       * @brief Construct a W2301 governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      W2301<scalar_type, index_type>::W2301(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<W2301InternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      W2301<scalar_type, index_type>::~W2301()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int W2301<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int W2301<scalar_type, index_type>::allocate()
      {
        const auto PMECH = static_cast<size_t>(W2301InternalVariables::PMECH);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<W2301ExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<W2301SignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &(this->getVariableIndex(static_cast<IdxT>(PMECH))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the W2301 configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks W2301<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("W2301");

        checks.check(va_component_base_ > ZERO<RealT>, "Trate must be positive");
        checks.check(Alpha_ < static_cast<RealT>(1.05), "Alpha must be less than 1.05");
        checks.check(Beta_ > ZERO<RealT>, "Beta must be positive");
        checks.check(Gamma_ > ZERO<RealT>, "Gamma must be positive");
        checks.check(Gain_ > ZERO<RealT>, "Gain must be positive");
        checks.check(Velamx_ > ZERO<RealT>, "Velamx must be positive");
        checks.check(Gmin_ < Gmax_, "Gmin must be less than Gmax");
        checks.check(ports_.out.template get<W2301SignalOutputs::pmech>().connected(), "pmech output signal must be assigned");
        checks.check(ports_.in.template get<W2301SignalInputs::pelec>().connected(), "pelec input signal must be assigned");

        auto check_attached_signal = [&]<W2301SignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<W2301SignalInputs::speed>("speed");
        check_attached_signal.template operator()<W2301SignalInputs::pelec>("pelec");
        check_attached_signal.template operator()<W2301SignalInputs::pref>("pref");
        check_attached_signal.template operator()<W2301SignalInputs::paux>("paux");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int W2301<scalar_type, index_type>::initialize()
      {
        const auto PMEAS = static_cast<size_t>(W2301InternalVariables::PMEAS);
        const auto XI    = static_cast<size_t>(W2301InternalVariables::XI);
        const auto GATE  = static_cast<size_t>(W2301InternalVariables::GATE);
        const auto XT    = static_cast<size_t>(W2301InternalVariables::XT);
        const auto XW    = static_cast<size_t>(W2301InternalVariables::XW);
        const auto PMECH = static_cast<size_t>(W2301InternalVariables::PMECH);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "W2301: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT pmech = static_cast<RealT>(y[PMECH]);

        if (auto port = ports_.in.template get<W2301SignalInputs::speed>())
        {
          omega_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<W2301SignalInputs::pelec>())
        {
          pelec_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<W2301SignalInputs::paux>())
        {
          paux_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT omega = static_cast<RealT>(omega_set_);
        const RealT pelec = this->toComponentBase(static_cast<RealT>(pelec_set_));
        const RealT paux  = this->toComponentBase(static_cast<RealT>(paux_set_));

        ret = std::isfinite(pmech) && std::isfinite(omega) && std::isfinite(pelec) && std::isfinite(paux);
        if (!ret)
        {
          Log::error() << "W2301: initial values must be finite\n";
          return 1;
        }

        const RealT xt   = this->toComponentBase(pmech) + D_ * omega;
        const RealT gate = xt / Gain_ + Gnl_;

        ret = gate >= Gmin_ && gate <= Gmax_;
        if (!ret)
        {
          Log::error() << "W2301: initial valve opening is outside the limits\n";
          return 1;
        }

        const RealT xi    = gate;
        const RealT xw    = omega;
        const RealT pmeas = pelec;

        y[PMEAS] = pmeas;
        y[XI]    = xi;
        y[GATE]  = gate;
        y[XT]    = xt;
        y[XW]    = xw;

        pref_set_ = this->toSystemBase(pmeas + omega / Gamma_ - paux);
        if (auto port = ports_.in.template get<W2301SignalInputs::pref>())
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
      int W2301<scalar_type, index_type>::tagDifferentiable()
      {
        const auto PMEAS = static_cast<size_t>(W2301InternalVariables::PMEAS);
        const auto XI    = static_cast<size_t>(W2301InternalVariables::XI);
        const auto GATE  = static_cast<size_t>(W2301InternalVariables::GATE);
        const auto XT    = static_cast<size_t>(W2301InternalVariables::XT);
        const auto XW    = static_cast<size_t>(W2301InternalVariables::XW);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[PMEAS] = true;
        tag_[XI]    = true;
        tag_[GATE]  = true;
        tag_[XT]    = true;
        tag_[XW]    = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int W2301<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int W2301<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA = static_cast<size_t>(W2301ExternalVariables::OMEGA);
        const auto PELEC = static_cast<size_t>(W2301ExternalVariables::PELEC);
        const auto PREF  = static_cast<size_t>(W2301ExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(W2301ExternalVariables::PAUX);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<W2301SignalInputs::speed>())
        {
          ws_indices_[OMEGA] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<W2301SignalInputs::pelec>())
        {
          ws_indices_[PELEC] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<W2301SignalInputs::pref>())
        {
          ws_indices_[PREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<W2301SignalInputs::paux>())
        {
          ws_indices_[PAUX] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int W2301<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA = static_cast<size_t>(W2301ExternalVariables::OMEGA);
        const auto PELEC = static_cast<size_t>(W2301ExternalVariables::PELEC);
        const auto PREF  = static_cast<size_t>(W2301ExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(W2301ExternalVariables::PAUX);

        auto* ws = ws_.getData();

        ws[OMEGA] = omega_set_;
        ws[PELEC] = pelec_set_;
        ws[PREF]  = pref_set_;
        ws[PAUX]  = paux_set_;

        if (auto port = ports_.in.template get<W2301SignalInputs::speed>())
        {
          ws[OMEGA] = port.readSignal();
        }
        if (auto port = ports_.in.template get<W2301SignalInputs::pelec>())
        {
          ws[PELEC] = port.readSignal();
        }
        if (auto port = ports_.in.template get<W2301SignalInputs::pref>())
        {
          ws[PREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<W2301SignalInputs::paux>())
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
      const Model::VariableMonitorBase* W2301<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int W2301<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto PMEAS = static_cast<size_t>(W2301InternalVariables::PMEAS);
        const auto XI    = static_cast<size_t>(W2301InternalVariables::XI);
        const auto GATE  = static_cast<size_t>(W2301InternalVariables::GATE);
        const auto XT    = static_cast<size_t>(W2301InternalVariables::XT);
        const auto XW    = static_cast<size_t>(W2301InternalVariables::XW);
        const auto PMECH = static_cast<size_t>(W2301InternalVariables::PMECH);

        const auto OMEGA = static_cast<size_t>(W2301ExternalVariables::OMEGA);
        const auto PELEC = static_cast<size_t>(W2301ExternalVariables::PELEC);
        const auto PREF  = static_cast<size_t>(W2301ExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(W2301ExternalVariables::PAUX);

        const ScalarT pmeas = y[PMEAS];
        const ScalarT xi    = y[XI];
        const ScalarT gate  = y[GATE];
        const ScalarT xt    = y[XT];
        const ScalarT xw    = y[XW];
        const ScalarT pmech = y[PMECH];

        const ScalarT pmeas_dot = yp[PMEAS];
        const ScalarT xi_dot    = yp[XI];
        const ScalarT gate_dot  = yp[GATE];
        const ScalarT xt_dot    = yp[XT];
        const ScalarT xw_dot    = yp[XW];

        const ScalarT omega = ws[OMEGA];
        const ScalarT pelec = this->toComponentBase(ws[PELEC]);
        const ScalarT pref  = this->toComponentBase(ws[PREF]);
        const ScalarT paux  = this->toComponentBase(ws[PAUX]);

        const ScalarT ew    = Gamma_ * (pref + paux - pmeas) - Math::leadlag(omega, xw, TWO<RealT> * Beta_, TIME_CONSTANT_MINIMUM);
        const ScalarT gcmd  = xi + HALF<RealT> * Rho_ * ki_ * ew;
        const ScalarT pturb = Gain_ * (gate - Gnl_);

        f[PMEAS] = -pmeas_dot + (pelec - pmeas) / Tp_;
        f[XI]    = -xi_dot + ki_ * ew;
        f[GATE]  = -gate_dot + Math::antiwindup(gate, Math::slew((gcmd - gate) / TV_, Velamx_), Gmin_, Gmax_);
        f[XT]    = -xt_dot + (pturb - xt) / Tturb_;
        f[XW]    = -xw_dot + (omega - xw) / TIME_CONSTANT_MINIMUM;
        f[PMECH] = -this->toComponentBase(pmech) + Math::leadlag(pturb, xt, Kt_ * Tturb_, Tturb_) - D_ * omega;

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
      void W2301<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "W2301");

        // A missing rating leaves the zero component base that verify() rejects
        if (const auto rating = reader.readReal(Params::Trate))
        {
          this->setComponentBase(*rating * static_cast<RealT>(1.0e6));
        }
        Tp_     = reader.readNonNegative(Params::Tp).value_or(Tp_);
        Alpha_  = reader.readReal(Params::Alpha).value_or(Alpha_);
        Beta_   = reader.readReal(Params::Beta).value_or(Beta_);
        Rho_    = reader.readNonNegative(Params::Rho).value_or(Rho_);
        Gamma_  = reader.readReal(Params::Gamma).value_or(Gamma_);
        Gain_   = reader.readReal(Params::Gain).value_or(Gain_);
        TV_     = reader.readNonNegative(Params::TV).value_or(TV_);
        Velamx_ = reader.readReal(Params::Velamx).value_or(Velamx_);
        Gmax_   = reader.readReal(Params::Gmax).value_or(Gmax_);
        Gmin_   = reader.readReal(Params::Gmin).value_or(Gmin_);
        Gnl_    = reader.readReal(Params::Gnl).value_or(Gnl_);
        Tturb_  = reader.readNonNegative(Params::Tturb).value_or(Tturb_);
        D_      = reader.readReal(Params::D).value_or(D_);
        Kt_     = reader.readReal(Params::Kt).value_or(Kt_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void W2301<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[static_cast<size_t>(W2301InternalVariables::PMECH)]; });
        monitor_->set(Variable::gate, [this]
                      { return y_.getData()[static_cast<size_t>(W2301InternalVariables::GATE)]; });
        monitor_->set(Variable::pmeas, [this]
                      { return y_.getData()[static_cast<size_t>(W2301InternalVariables::PMEAS)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void W2301<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "W2301: Tp, TV, and Tturb below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void W2301<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tp_ < TIME_CONSTANT_MINIMUM || TV_ < TIME_CONSTANT_MINIMUM || Tturb_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tp_    = std::max(Tp_, TIME_CONSTANT_MINIMUM);
        TV_    = std::max(TV_, TIME_CONSTANT_MINIMUM);
        Tturb_ = std::max(Tturb_, TIME_CONSTANT_MINIMUM);

        ki_ = ONE<RealT> / (Beta_ * (static_cast<RealT>(1.05) - Alpha_));
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
