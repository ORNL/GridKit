/**
 * @file WesgovImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the WESGOV governor model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WESGOV/Wesgov.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WESGOV/WesgovData.hpp>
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
       * @brief Construct a WESGOV governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Wesgov<scalar_type, index_type>::Wesgov(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<WesgovInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Wesgov<scalar_type, index_type>::~Wesgov()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Wesgov<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Wesgov<scalar_type, index_type>::allocate()
      {
        const auto PMECH = static_cast<size_t>(WesgovInternalVariables::PMECH);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<WesgovExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<WesgovSignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &(this->getVariableIndex(static_cast<IdxT>(PMECH))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the WESGOV configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Wesgov<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Wesgov");

        checks.check(va_component_base_ > ZERO<RealT>, "Trate must be positive");
        checks.check(DeltaTC_ == ZERO<RealT> && DeltaTP_ == ZERO<RealT>, "sampling periods DeltaTC and DeltaTP are not supported");
        checks.check(Alim_ == ZERO<RealT>, "change limit Alim is not supported");
        checks.check(Kp_ > ZERO<RealT>, "Kp must be positive");
        checks.check(dbL_ <= ZERO<RealT> && ZERO<RealT> <= dbH_, "dbL must not be positive and dbH must not be negative");
        checks.check(ports_.out.template get<WesgovSignalOutputs::pmech>().connected(), "pmech output signal must be assigned");
        checks.check(ports_.in.template get<WesgovSignalInputs::pelec>().connected(), "pelec input signal must be assigned");

        auto check_attached_signal = [&]<WesgovSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<WesgovSignalInputs::speed>("speed");
        check_attached_signal.template operator()<WesgovSignalInputs::pelec>("pelec");
        check_attached_signal.template operator()<WesgovSignalInputs::pref>("pref");
        check_attached_signal.template operator()<WesgovSignalInputs::paux>("paux");

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Wesgov<scalar_type, index_type>::initialize()
      {
        const auto PMEAS = static_cast<size_t>(WesgovInternalVariables::PMEAS);
        const auto XI    = static_cast<size_t>(WesgovInternalVariables::XI);
        const auto VALVE = static_cast<size_t>(WesgovInternalVariables::VALVE);
        const auto PT    = static_cast<size_t>(WesgovInternalVariables::PT);
        const auto PMECH = static_cast<size_t>(WesgovInternalVariables::PMECH);

        if (!this->verifyAndLog())
        {
          Log::error() << "Wesgov: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const ScalarT pmech{pmech_};
        const ScalarT omega{speed_};
        const ScalarT pelec{this->toComponentBase(pelec_)};
        const ScalarT pref{this->toComponentBase(pref_)};
        const ScalarT paux{this->toComponentBase(paux_)};

        const ScalarT pt = this->toComponentBase(pmech);
        const ScalarT ku = Kp_ * (pref + paux - Droop_ * pelec) - Math::deadband2(Kp_ * omega, Kp_ * dbL_, Kp_ * dbH_);

        y[PMEAS] = pelec;
        y[XI]    = pt;
        y[VALVE] = ku + pt;
        y[PT]    = pt;
        y[PMECH] = pmech_;

        ports_.in.template get<WesgovSignalInputs::speed>().writeValue(ScalarT{speed_});
        ports_.in.template get<WesgovSignalInputs::pelec>().writeValue(ScalarT{pelec_});
        ports_.in.template get<WesgovSignalInputs::pref>().writeValue(ScalarT{pref_});
        ports_.in.template get<WesgovSignalInputs::paux>().writeValue(ScalarT{paux_});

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
      int Wesgov<scalar_type, index_type>::tagDifferentiable()
      {
        const auto PMEAS = static_cast<size_t>(WesgovInternalVariables::PMEAS);
        const auto XI    = static_cast<size_t>(WesgovInternalVariables::XI);
        const auto VALVE = static_cast<size_t>(WesgovInternalVariables::VALVE);
        const auto PT    = static_cast<size_t>(WesgovInternalVariables::PT);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[PMEAS] = true;
        tag_[XI]    = true;
        tag_[VALVE] = true;
        tag_[PT]    = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Wesgov<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Wesgov<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA = static_cast<size_t>(WesgovExternalVariables::OMEGA);
        const auto PELEC = static_cast<size_t>(WesgovExternalVariables::PELEC);
        const auto PREF  = static_cast<size_t>(WesgovExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(WesgovExternalVariables::PAUX);

        ws_indices_[OMEGA] = ports_.in.template get<WesgovSignalInputs::speed>().signalVariableIndex();
        ws_indices_[PELEC] = ports_.in.template get<WesgovSignalInputs::pelec>().signalVariableIndex();
        ws_indices_[PREF]  = ports_.in.template get<WesgovSignalInputs::pref>().signalVariableIndex();
        ws_indices_[PAUX]  = ports_.in.template get<WesgovSignalInputs::paux>().signalVariableIndex();

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Wesgov<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA = static_cast<size_t>(WesgovExternalVariables::OMEGA);
        const auto PELEC = static_cast<size_t>(WesgovExternalVariables::PELEC);
        const auto PREF  = static_cast<size_t>(WesgovExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(WesgovExternalVariables::PAUX);

        auto* ws = ws_.getData();

        ws[OMEGA] = ports_.in.template get<WesgovSignalInputs::speed>().readSignal();
        ws[PELEC] = ports_.in.template get<WesgovSignalInputs::pelec>().readSignal();
        ws[PREF]  = ports_.in.template get<WesgovSignalInputs::pref>().readSignal();
        ws[PAUX]  = ports_.in.template get<WesgovSignalInputs::paux>().readSignal();

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();

        evaluateInternalResidual(y, yp, nullptr, ws, f);
        f_.setDataUpdated();

        return 0;
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Wesgov<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Wesgov<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto PMEAS = static_cast<size_t>(WesgovInternalVariables::PMEAS);
        const auto XI    = static_cast<size_t>(WesgovInternalVariables::XI);
        const auto VALVE = static_cast<size_t>(WesgovInternalVariables::VALVE);
        const auto PT    = static_cast<size_t>(WesgovInternalVariables::PT);
        const auto PMECH = static_cast<size_t>(WesgovInternalVariables::PMECH);

        const auto OMEGA = static_cast<size_t>(WesgovExternalVariables::OMEGA);
        const auto PELEC = static_cast<size_t>(WesgovExternalVariables::PELEC);
        const auto PREF  = static_cast<size_t>(WesgovExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(WesgovExternalVariables::PAUX);

        const ScalarT pmeas = y[PMEAS];
        const ScalarT xi    = y[XI];
        const ScalarT valve = y[VALVE];
        const ScalarT pt    = y[PT];
        const ScalarT pmech = y[PMECH];

        const ScalarT pmeas_dot = yp[PMEAS];
        const ScalarT xi_dot    = yp[XI];
        const ScalarT valve_dot = yp[VALVE];
        const ScalarT pt_dot    = yp[PT];

        const ScalarT omega = ws[OMEGA];
        const ScalarT pelec = this->toComponentBase(ws[PELEC]);
        const ScalarT pref  = this->toComponentBase(ws[PREF]);
        const ScalarT paux  = this->toComponentBase(ws[PAUX]);

        const ScalarT ku = Kp_ * (pref + paux - Droop_ * pmeas) - Math::deadband2(Kp_ * omega, Kp_ * dbL_, Kp_ * dbH_);

        f[PMEAS] = -pmeas_dot + (pelec - pmeas) / Tpe_;
        f[XI]    = -xi_dot + ku / (Kp_ * Ti_);
        f[VALVE] = -valve_dot + (ku + xi - valve) / T1_;
        f[PT]    = -pt_dot + (valve - pt) / T2_;
        f[PMECH] = -this->toComponentBase(pmech) + pt;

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
      void Wesgov<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Wesgov");
        const Model::ParameterReader    reader(data, "Wesgov");

        pmech_ = initial_values.readReal(InitialValue::pmech).value_or(pmech_);
        speed_ = initial_values.readReal(InitialValue::speed).value_or(speed_);
        pelec_ = initial_values.readReal(InitialValue::pelec).value_or(pelec_);
        pref_  = initial_values.readReal(InitialValue::pref).value_or(pref_);
        paux_  = initial_values.readReal(InitialValue::paux).value_or(paux_);

        DeltaTC_ = reader.readReal(Params::DeltaTC).value_or(DeltaTC_);
        DeltaTP_ = reader.readReal(Params::DeltaTP).value_or(DeltaTP_);
        Droop_   = reader.readNonNegative(Params::Droop).value_or(Droop_);
        Kp_      = reader.readReal(Params::Kp).value_or(Kp_);
        Ti_      = reader.readNonNegative(Params::Ti).value_or(Ti_);
        T1_      = reader.readNonNegative(Params::T1).value_or(T1_);
        T2_      = reader.readNonNegative(Params::T2).value_or(T2_);
        Alim_    = reader.readReal(Params::Alim).value_or(Alim_);
        Tpe_     = reader.readNonNegative(Params::Tpe).value_or(Tpe_);
        dbH_     = reader.readReal(Params::dbH).value_or(dbH_);
        dbL_     = reader.readReal(Params::dbL).value_or(dbL_);
        // A missing rating leaves the zero component base that verify() rejects
        if (const auto rating = reader.readReal(Params::Trate))
        {
          this->setComponentBase(*rating * static_cast<RealT>(1.0e6));
        }

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Wesgov<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[static_cast<size_t>(WesgovInternalVariables::PMECH)]; });
        monitor_->set(Variable::integral, [this]
                      { return y_.getData()[static_cast<size_t>(WesgovInternalVariables::XI)]; });
        monitor_->set(Variable::pmeas, [this]
                      { return y_.getData()[static_cast<size_t>(WesgovInternalVariables::PMEAS)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Wesgov<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Wesgov: Ti, T1, T2, and Tpe below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Wesgov<scalar_type, index_type>::setDerivedParameters()
      {
        if (Ti_ < TIME_CONSTANT_MINIMUM || T1_ < TIME_CONSTANT_MINIMUM || T2_ < TIME_CONSTANT_MINIMUM || Tpe_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Ti_  = std::max(Ti_, TIME_CONSTANT_MINIMUM);
        T1_  = std::max(T1_, TIME_CONSTANT_MINIMUM);
        T2_  = std::max(T2_, TIME_CONSTANT_MINIMUM);
        Tpe_ = std::max(Tpe_, TIME_CONSTANT_MINIMUM);
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
