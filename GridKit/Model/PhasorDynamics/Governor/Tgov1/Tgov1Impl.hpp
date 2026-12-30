#pragma once

/**
 * @file Tgov1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @author Adam Birchfield (abirchfield@tamu.edu)
 * @author Wiktoria Zielinska (zielinskawa@ORNL.gov)
 * @brief Definition of the TGOV1 turbine-governor model.
 */

#include <algorithm>
#include <atomic>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/Tgov1/Tgov1.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/Tgov1/Tgov1Data.hpp>
#include <GridKit/Model/Signals/SignalConnector/SignalConnector.hpp>
#include <GridKit/Model/Signals/SignalConnector/SignalConnectorSet.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Constructs a Tgov1 governor model from its parameters
       *
       * @param data Data to initialize the model from.
       */
      template <typename scalar_type, typename index_type>
      Tgov1<scalar_type, index_type>::Tgov1(const ModelDataT& data)
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Tgov1InternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Tgov1ExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Tgov1CouplingTerms>());

        initializeParameters(data);
        setDerivedParams();
      }

      /**
       * @brief Helper function to extract and assign model parameters.
       *
       * Parses values from the ModelDataT and assigns them to internal
       * parameters.
       *
       * @param data Structure containing model parameters.
       */
      template <typename scalar_type, typename index_type>
      void Tgov1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Parameter = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Tgov1");

        Trate_ = reader.readReal(Parameter::Trate).value_or(Trate_);
        R_     = reader.readReal(Parameter::R).value_or(R_);
        Pvmin_ = reader.readReal(Parameter::Pvmin).value_or(Pvmin_);
        Pvmax_ = reader.readReal(Parameter::Pvmax).value_or(Pvmax_);
        T1_    = reader.readNonNegative(Parameter::T1).value_or(T1_);
        T2_    = reader.readReal(Parameter::T2).value_or(T2_);
        T3_    = reader.readNonNegative(Parameter::T3).value_or(T3_);
        Dt_    = reader.readReal(Parameter::Dt).value_or(Dt_);
      }

      /**
       * @brief Static method to log time constant warnings
       *
       * @note Guarded by a static std::atomic<bool> flag so the warning is
       *       printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Tgov1<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Tgov1: T1 and T3 below " << TIME_CONSTANT_MINIMUM
                       << " s are raised to that floor\n";
      }

      template <typename scalar_type, typename index_type>
      void Tgov1<scalar_type, index_type>::setDerivedParams()
      {
        if (T1_ < TIME_CONSTANT_MINIMUM || T3_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        T1_ = std::max(T1_, TIME_CONSTANT_MINIMUM);
        T3_ = std::max(T3_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(Trate_ * static_cast<RealT>(1.0e6));
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Tgov1<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /*!
       * @brief Allocate memory for model
       */
      template <typename scalar_type, typename index_type>
      int Tgov1<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        w_.setToZero();

        auto* h         = h_.getData();
        auto* h_indices = h_indices_.getData();

        if (auto port = ports_.out.template get<Tgov1SignalOutputs::pmech>())
        {
          port.link(&h[PMECH], &h_indices[PMECH]);
        }

        return 0;
      }

      /**
       * @brief verify method checks that attached signals are also linked
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Tgov1<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Tgov1");

        checks.check(Trate_ > ZERO<RealT>, "Trate must be positive");
        checks.check(va_system_base_ > ZERO<RealT>, "system power base must be positive");
        checks.check(R_ != ZERO<RealT>, "R must be nonzero");
        checks.check(Pvmin_ <= Pvmax_, "Pvmin must be less than or equal to Pvmax");
        checks.check(ports_.out.template get<Tgov1SignalOutputs::pmech>().connected(),
                     "pmech output signal must be assigned");

        auto speed_port = ports_.in.template get<Tgov1SignalInputs::speed>();
        if (speed_port.connected() && !speed_port.linked())
        {
          checks.fail("speed signal attached with no linked generator");
        }

        auto pref_port = ports_.in.template get<Tgov1SignalInputs::pref>();
        if (pref_port.connected() && !pref_port.linked())
        {
          checks.fail("pref signal attached with no linked source");
        }

        return checks;
      }

      /**
       * @brief Initialization of the Governor
       *
       */
      template <typename scalar_type, typename index_type>
      int Tgov1<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Tgov1: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto*       y = y_.getData();
        const auto* h = h_.getData();

        ScalarT omega0{ZERO<RealT>};
        if (auto speed_port = ports_.in.template get<Tgov1SignalInputs::speed>())
        {
          omega0 = speed_port.readSignal();
        }

        const ScalarT pmech0 = h[PMECH];
        const ScalarT pm0    = this->toComponentBase(pmech0);
        const ScalarT pv0    = pm0 + Dt_ * omega0;
        const ScalarT pref   = this->toSystemBase(omega0 + R_ * pv0);

        const RealT pv0_value       = static_cast<RealT>(pv0);
        const RealT limit_tolerance = static_cast<RealT>(4.0) * std::numeric_limits<RealT>::epsilon();
        if (pv0_value < Pvmin_ - limit_tolerance || pv0_value > Pvmax_ + limit_tolerance)
        {
          Log::error() << "Tgov1: initial valve position is outside [Pvmin, Pvmax]. "
                          "Check initial dispatch and valve limits\n";
          return 1;
        }

        y[XTURB] = pv0;
        y[PV]    = pv0;

        pref_set_ = static_cast<RealT>(pref);
        if (auto pref_port = ports_.in.template get<Tgov1SignalInputs::pref>())
        {
          pref_port.writeValue(pref_set_);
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
       * @brief Identify differential variables.
       */
      template <typename scalar_type, typename index_type>
      int Tgov1<scalar_type, index_type>::tagDifferentiable()
      {
        tag_[XTURB] = true;
        tag_[PV]    = true;

        return 0;
      }

      /**
       * @brief Compute the absolute tolerance for each variable in the model
       *
       * @param rel_tol The relative tolerance which can be used to pick the
       *        absolute tolerance.
       * @tparam scalar_type Scalar data type
       * @tparam index_type Index data type
       * @return int 0 if successful, non-zero otherwise.
       *
       * This represents a "noise" level close to zero for which pure relative
       * error cannot be used.
       */
      template <typename scalar_type, typename index_type>
      int Tgov1<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Internal residuals
       *
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Tgov1<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT xturb = y[XTURB];
        const ScalarT pv    = y[PV];

        const ScalarT xturb_dot = yp[XTURB];
        const ScalarT pv_dot    = yp[PV];

        const ScalarT omega = w[DELTAOMEGA];
        const ScalarT pref  = this->toComponentBase(w[PREF]);

        f[XTURB] = -xturb_dot + (pv - xturb) / T3_;
        f[PV]    = -pv_dot + Math::antiwindup(pv, -pv + (pref - omega) / R_, Pvmin_, Pvmax_) / T1_;

        return 0;
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Tgov1<scalar_type, index_type>::evaluateCouplingResidual(
          const ScalarT* y,
          const ScalarT*,
          const ScalarT* w,
          ScalarT*       h)
      {
        h[PMECH] = this->toSystemBase(Math::leadlag(y[PV], y[XTURB], T2_, T3_) - Dt_ * w[DELTAOMEGA]);

        return 0;
      }

      /**
       * @brief Map external variables and coupling terms to system indices
       *
       */
      template <typename scalar_type, typename index_type>
      int Tgov1<scalar_type, index_type>::setIndices()
      {
        w_indices_.setToConst(INVALID_INDEX<IdxT>);

        auto* w_indices = w_indices_.getData();

        if (auto speed_port = ports_.in.template get<Tgov1SignalInputs::speed>())
        {
          w_indices[DELTAOMEGA] = speed_port.signalVariableIndex();
        }

        if (auto pref_port = ports_.in.template get<Tgov1SignalInputs::pref>())
        {
          w_indices[PREF] = pref_port.signalVariableIndex();
        }

        w_indices_.setDataUpdated();

        return 0;
      }

      template <typename scalar_type, typename index_type>
      void Tgov1<scalar_type, index_type>::gather()
      {
        auto* w = w_.getData();

        w[DELTAOMEGA] = ScalarT{ZERO<RealT>};
        w[PREF]       = pref_set_;

        if (auto speed_port = ports_.in.template get<Tgov1SignalInputs::speed>())
        {
          w[DELTAOMEGA] = speed_port.readSignal();
        }

        if (auto pref_port = ports_.in.template get<Tgov1SignalInputs::pref>())
        {
          w[PREF] = pref_port.readSignal();
        }

        w_.setDataUpdated();
      }

      /**
       * @brief Residuals of system equations
       *
       */
      template <typename scalar_type, typename index_type>
      int Tgov1<scalar_type, index_type>::evaluateResidual()
      {
        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        const auto* w  = w_.getData();
        auto*       f  = f_.getData();
        auto*       h  = h_.getData();

        if (const int status = evaluateInternalResidual(y, yp, w, f); status != 0)
        {
          return status;
        }

        if (const int status = evaluateCouplingResidual(y, yp, w, h); status != 0)
        {
          return status;
        }

        f_.setDataUpdated();
        h_.setDataUpdated();

        return 0;
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
