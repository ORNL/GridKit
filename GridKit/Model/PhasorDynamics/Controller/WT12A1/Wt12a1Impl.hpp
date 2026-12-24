/**
 * @file Wt12a1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the WT12A1 aerodynamic model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WT12A1/Wt12a1.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WT12A1/Wt12a1Data.hpp>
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
       * @brief Construct a WT12A1 aerodynamic from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Wt12a1<scalar_type, index_type>::Wt12a1(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Wt12a1InternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Wt12a1<scalar_type, index_type>::~Wt12a1()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Wt12a1<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Wt12a1<scalar_type, index_type>::allocate()
      {
        const auto PMECH = static_cast<size_t>(Wt12a1InternalVariables::PMECH);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<Wt12a1ExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Wt12a1SignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &(this->getVariableIndex(static_cast<IdxT>(PMECH))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the WT12A1 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Wt12a1<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Wt12a1");

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Pimin_ < Pimax_, "Pimin must be less than Pimax");
        checks.check(ports_.out.template get<Wt12a1SignalOutputs::pmech>().connected(), "pmech output signal must be assigned");
        checks.check(ports_.in.template get<Wt12a1SignalInputs::speed>().connected(), "speed input signal must be assigned");
        checks.check(ports_.in.template get<Wt12a1SignalInputs::pelec>().connected(), "pelec input signal must be assigned");

        auto check_attached_signal = [&]<Wt12a1SignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Wt12a1SignalInputs::speed>("speed");
        check_attached_signal.template operator()<Wt12a1SignalInputs::pelec>("pelec");
        check_attached_signal.template operator()<Wt12a1SignalInputs::wref>("wref");
        check_attached_signal.template operator()<Wt12a1SignalInputs::pref>("pref");

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Wt12a1<scalar_type, index_type>::initialize()
      {
        const auto PF    = static_cast<size_t>(Wt12a1InternalVariables::PF);
        const auto XI    = static_cast<size_t>(Wt12a1InternalVariables::XI);
        const auto P1    = static_cast<size_t>(Wt12a1InternalVariables::P1);
        const auto PMECH = static_cast<size_t>(Wt12a1InternalVariables::PMECH);
        const auto ERR   = static_cast<size_t>(Wt12a1InternalVariables::ERR);
        const auto PC    = static_cast<size_t>(Wt12a1InternalVariables::PC);

        if (!this->verifyAndLog())
        {
          Log::error() << "Wt12a1: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const ScalarT pmech{pmech_};
        const ScalarT omega{speed_};
        const ScalarT pelec{this->toComponentBase(pelec_)};
        const ScalarT wref{wref_};
        const ScalarT pref{this->toComponentBase(pref_)};

        const ScalarT p1 = this->toComponentBase(pmech);

        y[PF]    = pelec;
        y[XI]    = p1;
        y[P1]    = p1;
        y[PMECH] = pmech_;
        y[ERR]   = Kw_ * (wref - omega) + Kdroop_ * (pref - pelec);
        y[PC]    = p1;

        ports_.in.template get<Wt12a1SignalInputs::speed>().writeValue(ScalarT{speed_});
        ports_.in.template get<Wt12a1SignalInputs::pelec>().writeValue(ScalarT{pelec_});
        ports_.in.template get<Wt12a1SignalInputs::wref>().writeValue(ScalarT{wref_});
        ports_.in.template get<Wt12a1SignalInputs::pref>().writeValue(ScalarT{pref_});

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
      int Wt12a1<scalar_type, index_type>::tagDifferentiable()
      {
        const auto PF    = static_cast<size_t>(Wt12a1InternalVariables::PF);
        const auto XI    = static_cast<size_t>(Wt12a1InternalVariables::XI);
        const auto P1    = static_cast<size_t>(Wt12a1InternalVariables::P1);
        const auto PMECH = static_cast<size_t>(Wt12a1InternalVariables::PMECH);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[PF]    = true;
        tag_[XI]    = true;
        tag_[P1]    = true;
        tag_[PMECH] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Wt12a1<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Wt12a1<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA = static_cast<size_t>(Wt12a1ExternalVariables::OMEGA);
        const auto PELEC = static_cast<size_t>(Wt12a1ExternalVariables::PELEC);
        const auto WREF  = static_cast<size_t>(Wt12a1ExternalVariables::WREF);
        const auto PREF  = static_cast<size_t>(Wt12a1ExternalVariables::PREF);

        ws_indices_[OMEGA] = ports_.in.template get<Wt12a1SignalInputs::speed>().signalVariableIndex();
        ws_indices_[PELEC] = ports_.in.template get<Wt12a1SignalInputs::pelec>().signalVariableIndex();
        ws_indices_[WREF]  = ports_.in.template get<Wt12a1SignalInputs::wref>().signalVariableIndex();
        ws_indices_[PREF]  = ports_.in.template get<Wt12a1SignalInputs::pref>().signalVariableIndex();

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Wt12a1<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA = static_cast<size_t>(Wt12a1ExternalVariables::OMEGA);
        const auto PELEC = static_cast<size_t>(Wt12a1ExternalVariables::PELEC);
        const auto WREF  = static_cast<size_t>(Wt12a1ExternalVariables::WREF);
        const auto PREF  = static_cast<size_t>(Wt12a1ExternalVariables::PREF);

        auto* ws = ws_.getData();

        ws[OMEGA] = ports_.in.template get<Wt12a1SignalInputs::speed>().readSignal();
        ws[PELEC] = ports_.in.template get<Wt12a1SignalInputs::pelec>().readSignal();
        ws[WREF]  = ports_.in.template get<Wt12a1SignalInputs::wref>().readSignal();
        ws[PREF]  = ports_.in.template get<Wt12a1SignalInputs::pref>().readSignal();

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();

        evaluateInternalResidual(y, yp, nullptr, ws, f);
        f_.setDataUpdated();

        return 0;
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Wt12a1<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Wt12a1<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto PF    = static_cast<size_t>(Wt12a1InternalVariables::PF);
        const auto XI    = static_cast<size_t>(Wt12a1InternalVariables::XI);
        const auto P1    = static_cast<size_t>(Wt12a1InternalVariables::P1);
        const auto PMECH = static_cast<size_t>(Wt12a1InternalVariables::PMECH);
        const auto ERR   = static_cast<size_t>(Wt12a1InternalVariables::ERR);
        const auto PC    = static_cast<size_t>(Wt12a1InternalVariables::PC);

        const auto OMEGA = static_cast<size_t>(Wt12a1ExternalVariables::OMEGA);
        const auto PELEC = static_cast<size_t>(Wt12a1ExternalVariables::PELEC);
        const auto WREF  = static_cast<size_t>(Wt12a1ExternalVariables::WREF);
        const auto PREF  = static_cast<size_t>(Wt12a1ExternalVariables::PREF);

        const ScalarT pf    = y[PF];
        const ScalarT xi    = y[XI];
        const ScalarT p1    = y[P1];
        const ScalarT pmech = y[PMECH];
        const ScalarT err   = y[ERR];
        const ScalarT pc    = y[PC];

        const ScalarT pf_dot    = yp[PF];
        const ScalarT xi_dot    = yp[XI];
        const ScalarT p1_dot    = yp[P1];
        const ScalarT pmech_dot = yp[PMECH];

        const ScalarT omega = ws[OMEGA];
        const ScalarT pelec = this->toComponentBase(ws[PELEC]);
        const ScalarT wref  = ws[WREF];
        const ScalarT pref  = this->toComponentBase(ws[PREF]);

        f[PF]    = -pf_dot + (pelec - pf) / Tpe_;
        f[XI]    = -xi_dot + KI_ * err;
        f[P1]    = -p1_dot + (pc - p1) / T1_;
        f[PMECH] = -pmech_dot + (this->toSystemBase(p1) - pmech) / T2_;
        f[ERR]   = -err + Kw_ * (wref - omega) + Kdroop_ * (pref - pf);
        f[PC]    = -pc + Math::clamp(Kp_ * err + xi, Pimin_, Pimax_);

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Wt12a1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Wt12a1");
        const Model::ParameterReader    reader(data, "Wt12a1");

        pmech_ = initial_values.readReal(InitialValue::pmech).value_or(pmech_);
        speed_ = initial_values.readReal(InitialValue::speed).value_or(speed_);
        pelec_ = initial_values.readReal(InitialValue::pelec).value_or(pelec_);
        wref_  = initial_values.readReal(InitialValue::wref).value_or(wref_);
        pref_  = initial_values.readReal(InitialValue::pref).value_or(pref_);

        mva_    = reader.readReal(Params::mva).value_or(mva_);
        Kdroop_ = reader.readNonNegative(Params::Kdroop).value_or(Kdroop_);
        Kp_     = reader.readNonNegative(Params::Kp).value_or(Kp_);
        Ti_     = reader.readNonNegative(Params::Ti).value_or(Ti_);
        T1_     = reader.readNonNegative(Params::T1).value_or(T1_);
        T2_     = reader.readNonNegative(Params::T2).value_or(T2_);
        Tpe_    = reader.readNonNegative(Params::Tpe).value_or(Tpe_);
        Pimax_  = reader.readReal(Params::Pimax).value_or(Pimax_);
        Pimin_  = reader.readReal(Params::Pimin).value_or(Pimin_);
        Ki_     = reader.readNonNegative(Params::Ki).value_or(Ki_);
        Kw_     = reader.readReal(Params::Kw).value_or(Kw_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Wt12a1<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[static_cast<size_t>(Wt12a1InternalVariables::PMECH)]; });
        monitor_->set(Variable::pc, [this]
                      { return y_.getData()[static_cast<size_t>(Wt12a1InternalVariables::PC)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Wt12a1<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Wt12a1: T1, T2, and Tpe below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Wt12a1<scalar_type, index_type>::setDerivedParameters()
      {
        if (T1_ < TIME_CONSTANT_MINIMUM || T2_ < TIME_CONSTANT_MINIMUM || Tpe_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        T1_  = std::max(T1_, TIME_CONSTANT_MINIMUM);
        T2_  = std::max(T2_, TIME_CONSTANT_MINIMUM);
        Tpe_ = std::max(Tpe_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        if (Ki_ > ZERO<RealT>)
        {
          KI_ = Ki_;
        }
        else if (Ti_ > ZERO<RealT>)
        {
          KI_ = ONE<RealT> / Ti_;
        }
      }
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
