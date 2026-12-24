/**
 * @file Bbgov1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the BBGOV1 governor model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/BBGOV1/Bbgov1.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/BBGOV1/Bbgov1Data.hpp>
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
       * @brief Construct a BBGOV1 governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Bbgov1<scalar_type, index_type>::Bbgov1(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Bbgov1InternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Bbgov1<scalar_type, index_type>::~Bbgov1()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Bbgov1<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Bbgov1<scalar_type, index_type>::allocate()
      {
        const auto PMECH = static_cast<size_t>(Bbgov1InternalVariables::PMECH);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<Bbgov1ExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Bbgov1SignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &(this->getVariableIndex(static_cast<IdxT>(PMECH))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the BBGOV1 configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Bbgov1<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Bbgov1");

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Kls_ > ZERO<RealT>, "Kls must be positive");
        checks.check(Kp_ > ZERO<RealT> && Kd_ > ZERO<RealT>, "Kp and Kd must be positive");
        checks.check(Pmin_ < Pmax_, "Pmin must be less than Pmax");
        checks.check(Switch_ != static_cast<IdxT>(0) || ports_.in.template get<Bbgov1SignalInputs::pelec>().connected(), "pelec signal is required when Switch is 0");
        checks.check(ports_.out.template get<Bbgov1SignalOutputs::pmech>().connected(), "pmech output signal must be assigned");

        auto check_attached_signal = [&]<Bbgov1SignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Bbgov1SignalInputs::speed>("speed");
        check_attached_signal.template operator()<Bbgov1SignalInputs::pelec>("pelec");
        check_attached_signal.template operator()<Bbgov1SignalInputs::pref>("pref");
        check_attached_signal.template operator()<Bbgov1SignalInputs::paux>("paux");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Bbgov1<scalar_type, index_type>::initialize()
      {
        const auto XG    = static_cast<size_t>(Bbgov1InternalVariables::XG);
        const auto PMEAS = static_cast<size_t>(Bbgov1InternalVariables::PMEAS);
        const auto XI    = static_cast<size_t>(Bbgov1InternalVariables::XI);
        const auto XD    = static_cast<size_t>(Bbgov1InternalVariables::XD);
        const auto P4    = static_cast<size_t>(Bbgov1InternalVariables::P4);
        const auto P5    = static_cast<size_t>(Bbgov1InternalVariables::P5);
        const auto P6    = static_cast<size_t>(Bbgov1InternalVariables::P6);
        const auto PMECH = static_cast<size_t>(Bbgov1InternalVariables::PMECH);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Bbgov1: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT pmech = static_cast<RealT>(y[PMECH]);

        if (auto port = ports_.in.template get<Bbgov1SignalInputs::speed>())
        {
          omega_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Bbgov1SignalInputs::pelec>())
        {
          pelec_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Bbgov1SignalInputs::paux>())
        {
          paux_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT omega = static_cast<RealT>(omega_set_);
        const RealT pelec = this->toComponentBase(static_cast<RealT>(pelec_set_));
        const RealT paux  = this->toComponentBase(static_cast<RealT>(paux_set_));

        ret = std::isfinite(pmech) && std::isfinite(omega) && std::isfinite(pelec) && std::isfinite(paux);
        if (!ret)
        {
          Log::error() << "Bbgov1: initial values must be finite\n";
          return 1;
        }

        const RealT p4 = this->toComponentBase(pmech);

        ret = p4 > Pmin_ && p4 < Pmax_;
        if (!ret)
        {
          Log::error() << "Bbgov1: initial turbine power is outside the limits\n";
          return 1;
        }

        const RealT p5    = K2_ * p4;
        const RealT p6    = K3_ * p5;
        const RealT xd    = inverseClamp(p4, Pmin_, Pmax_);
        const RealT xi    = xd / Kd_;
        const RealT pmeas = (ONE<RealT> - inlet_on_) * pelec + inlet_on_ * p4;
        const RealT xg    = pmeas;
        const RealT wdb   = Math::deadband2(Ks_ * omega, -Ks_ * fcut_, Ks_ * fcut_);

        y[XG]    = xg;
        y[PMEAS] = pmeas;
        y[XI]    = xi;
        y[XD]    = xd;
        y[P4]    = p4;
        y[P5]    = p5;
        y[P6]    = p6;

        pref_set_ = this->toSystemBase(xg + wdb - paux);
        if (auto port = ports_.in.template get<Bbgov1SignalInputs::pref>())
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
      int Bbgov1<scalar_type, index_type>::tagDifferentiable()
      {
        const auto XG    = static_cast<size_t>(Bbgov1InternalVariables::XG);
        const auto PMEAS = static_cast<size_t>(Bbgov1InternalVariables::PMEAS);
        const auto XI    = static_cast<size_t>(Bbgov1InternalVariables::XI);
        const auto XD    = static_cast<size_t>(Bbgov1InternalVariables::XD);
        const auto P4    = static_cast<size_t>(Bbgov1InternalVariables::P4);
        const auto P5    = static_cast<size_t>(Bbgov1InternalVariables::P5);
        const auto P6    = static_cast<size_t>(Bbgov1InternalVariables::P6);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XG]    = true;
        tag_[PMEAS] = true;
        tag_[XI]    = true;
        tag_[XD]    = true;
        tag_[P4]    = true;
        tag_[P5]    = true;
        tag_[P6]    = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Bbgov1<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Bbgov1<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA = static_cast<size_t>(Bbgov1ExternalVariables::OMEGA);
        const auto PELEC = static_cast<size_t>(Bbgov1ExternalVariables::PELEC);
        const auto PREF  = static_cast<size_t>(Bbgov1ExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(Bbgov1ExternalVariables::PAUX);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Bbgov1SignalInputs::speed>())
        {
          ws_indices_[OMEGA] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Bbgov1SignalInputs::pelec>())
        {
          ws_indices_[PELEC] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Bbgov1SignalInputs::pref>())
        {
          ws_indices_[PREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Bbgov1SignalInputs::paux>())
        {
          ws_indices_[PAUX] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Bbgov1<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA = static_cast<size_t>(Bbgov1ExternalVariables::OMEGA);
        const auto PELEC = static_cast<size_t>(Bbgov1ExternalVariables::PELEC);
        const auto PREF  = static_cast<size_t>(Bbgov1ExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(Bbgov1ExternalVariables::PAUX);

        auto* ws = ws_.getData();

        ws[OMEGA] = omega_set_;
        ws[PELEC] = pelec_set_;
        ws[PREF]  = pref_set_;
        ws[PAUX]  = paux_set_;

        if (auto port = ports_.in.template get<Bbgov1SignalInputs::speed>())
        {
          ws[OMEGA] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Bbgov1SignalInputs::pelec>())
        {
          ws[PELEC] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Bbgov1SignalInputs::pref>())
        {
          ws[PREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Bbgov1SignalInputs::paux>())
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
      const Model::VariableMonitorBase* Bbgov1<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Bbgov1<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto XG    = static_cast<size_t>(Bbgov1InternalVariables::XG);
        const auto PMEAS = static_cast<size_t>(Bbgov1InternalVariables::PMEAS);
        const auto XI    = static_cast<size_t>(Bbgov1InternalVariables::XI);
        const auto XD    = static_cast<size_t>(Bbgov1InternalVariables::XD);
        const auto P4    = static_cast<size_t>(Bbgov1InternalVariables::P4);
        const auto P5    = static_cast<size_t>(Bbgov1InternalVariables::P5);
        const auto P6    = static_cast<size_t>(Bbgov1InternalVariables::P6);
        const auto PMECH = static_cast<size_t>(Bbgov1InternalVariables::PMECH);

        const auto OMEGA = static_cast<size_t>(Bbgov1ExternalVariables::OMEGA);
        const auto PELEC = static_cast<size_t>(Bbgov1ExternalVariables::PELEC);
        const auto PREF  = static_cast<size_t>(Bbgov1ExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(Bbgov1ExternalVariables::PAUX);

        const ScalarT xg    = y[XG];
        const ScalarT pmeas = y[PMEAS];
        const ScalarT xi    = y[XI];
        const ScalarT xd    = y[XD];
        const ScalarT p4    = y[P4];
        const ScalarT p5    = y[P5];
        const ScalarT p6    = y[P6];
        const ScalarT pmech = y[PMECH];

        const ScalarT xg_dot    = yp[XG];
        const ScalarT pmeas_dot = yp[PMEAS];
        const ScalarT xi_dot    = yp[XI];
        const ScalarT xd_dot    = yp[XD];
        const ScalarT p4_dot    = yp[P4];
        const ScalarT p5_dot    = yp[P5];
        const ScalarT p6_dot    = yp[P6];

        const ScalarT omega = ws[OMEGA];
        const ScalarT pelec = this->toComponentBase(ws[PELEC]);
        const ScalarT pref  = this->toComponentBase(ws[PREF]);
        const ScalarT paux  = this->toComponentBase(ws[PAUX]);

        const ScalarT ys = Math::clamp(pref + paux - xg - Math::deadband2(Ks_ * omega, -Ks_ * fcut_, Ks_ * fcut_), -Kls_, Kls_);
        const ScalarT ep = ys + xg - pmeas;

        f[XG]    = -xg_dot + Kg_ / Kls_ * ys;
        f[PMEAS] = -pmeas_dot + ((ONE<RealT> - inlet_on_) * pelec + inlet_on_ * p4 - pmeas) / T1_;
        f[XI]    = -xi_dot + Kp_ / Tn_ * ep;
        f[XD]    = -xd_dot + (Kd_ * (Kp_ * ep + xi) - xd) / Td_;
        f[P4]    = -p4_dot + (Math::clamp(xd, Pmin_, Pmax_) - p4) / T4_;
        f[P5]    = -p5_dot + (K2_ * p4 - p5) / T5_;
        f[P6]    = -p6_dot + (K3_ * p5 - p6) / T6_;
        f[PMECH] = -this->toComponentBase(pmech) + (ONE<RealT> - K2_) * p4 + (ONE<RealT> - K3_) * p5 + p6;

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
      typename Bbgov1<scalar_type, index_type>::RealT Bbgov1<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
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
      void Bbgov1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Bbgov1");

        mva_    = reader.readReal(Params::mva).value_or(mva_);
        fcut_   = reader.readNonNegative(Params::fcut).value_or(fcut_);
        Ks_     = reader.readNonNegative(Params::Ks).value_or(Ks_);
        Kls_    = reader.readReal(Params::Kls).value_or(Kls_);
        Kg_     = reader.readNonNegative(Params::Kg).value_or(Kg_);
        Kp_     = reader.readReal(Params::Kp).value_or(Kp_);
        Tn_     = reader.readNonNegative(Params::Tn).value_or(Tn_);
        Kd_     = reader.readReal(Params::Kd).value_or(Kd_);
        Td_     = reader.readNonNegative(Params::Td).value_or(Td_);
        T4_     = reader.readNonNegative(Params::T4).value_or(T4_);
        K2_     = reader.readReal(Params::K2).value_or(K2_);
        T5_     = reader.readNonNegative(Params::T5).value_or(T5_);
        K3_     = reader.readReal(Params::K3).value_or(K3_);
        T6_     = reader.readNonNegative(Params::T6).value_or(T6_);
        T1_     = reader.readNonNegative(Params::T1).value_or(T1_);
        Switch_ = reader.readInteger(Params::Switch).value_or(Switch_);
        Pmax_   = reader.readReal(Params::Pmax).value_or(Pmax_);
        Pmin_   = reader.readReal(Params::Pmin).value_or(Pmin_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Bbgov1<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[static_cast<size_t>(Bbgov1InternalVariables::PMECH)]; });
        monitor_->set(Variable::setpoint, [this]
                      { return y_.getData()[static_cast<size_t>(Bbgov1InternalVariables::XG)]; });
        monitor_->set(Variable::valve, [this]
                      { return y_.getData()[static_cast<size_t>(Bbgov1InternalVariables::XD)]; });
        monitor_->set(Variable::pmeas, [this]
                      { return y_.getData()[static_cast<size_t>(Bbgov1InternalVariables::PMEAS)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Bbgov1<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Bbgov1: Tn, Td, T4, T5, T6, and T1 below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Bbgov1<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tn_ < TIME_CONSTANT_MINIMUM || Td_ < TIME_CONSTANT_MINIMUM || T4_ < TIME_CONSTANT_MINIMUM || T5_ < TIME_CONSTANT_MINIMUM || T6_ < TIME_CONSTANT_MINIMUM || T1_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tn_ = std::max(Tn_, TIME_CONSTANT_MINIMUM);
        Td_ = std::max(Td_, TIME_CONSTANT_MINIMUM);
        T4_ = std::max(T4_, TIME_CONSTANT_MINIMUM);
        T5_ = std::max(T5_, TIME_CONSTANT_MINIMUM);
        T6_ = std::max(T6_, TIME_CONSTANT_MINIMUM);
        T1_ = std::max(T1_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        if (Switch_ != static_cast<IdxT>(0))
        {
          inlet_on_ = ONE<RealT>;
        }
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
