/**
 * @file Tgov1dImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the TGOV1D governor model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>
#include <limits>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/TGOV1D/Tgov1d.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/TGOV1D/Tgov1dData.hpp>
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
       * @brief Construct a TGOV1D governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Tgov1d<scalar_type, index_type>::Tgov1d(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Tgov1dInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Tgov1d<scalar_type, index_type>::~Tgov1d()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Tgov1d<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Tgov1d<scalar_type, index_type>::allocate()
      {
        const auto PMECH = static_cast<size_t>(Tgov1dInternalVariables::PMECH);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<Tgov1dExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Tgov1dSignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &(this->getVariableIndex(static_cast<IdxT>(PMECH))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the TGOV1D configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Tgov1d<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Tgov1d");

        checks.check(va_component_base_ > ZERO<RealT>, "Trate must be positive");
        checks.check(R_ != ZERO<RealT>, "R must be nonzero");
        checks.check(Pvmin_ <= Pvmax_, "Pvmin must be less than or equal to Pvmax");
        checks.check(dbL_ <= ZERO<RealT> && ZERO<RealT> <= dbH_, "dbL must be nonpositive and dbH nonnegative");
        checks.check(ports_.out.template get<Tgov1dSignalOutputs::pmech>().connected(), "pmech output signal must be assigned");

        auto check_attached_signal = [&]<Tgov1dSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Tgov1dSignalInputs::speed>("speed");
        check_attached_signal.template operator()<Tgov1dSignalInputs::pref>("pref");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Tgov1d<scalar_type, index_type>::initialize()
      {
        const auto XTURB = static_cast<size_t>(Tgov1dInternalVariables::XTURB);
        const auto PV    = static_cast<size_t>(Tgov1dInternalVariables::PV);
        const auto PMECH = static_cast<size_t>(Tgov1dInternalVariables::PMECH);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Tgov1d: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT pmech = static_cast<RealT>(y[PMECH]);

        if (auto port = ports_.in.template get<Tgov1dSignalInputs::speed>())
        {
          omega_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT omega = static_cast<RealT>(omega_set_);

        ret = std::isfinite(pmech) && std::isfinite(omega);
        if (!ret)
        {
          Log::error() << "Tgov1d: initial values must be finite\n";
          return 1;
        }

        const RealT wdb      = Math::deadband2(freq_system_base_ * omega, freq_system_base_ * dbL_, freq_system_base_ * dbH_) / freq_system_base_;
        const RealT pv       = this->toComponentBase(pmech) + Dt_ * wdb;
        // Rounding of the base conversion at a limit
        const RealT rounding = static_cast<RealT>(4.0) * std::numeric_limits<RealT>::epsilon();

        ret = pv >= Pvmin_ - rounding && pv <= Pvmax_ + rounding;
        if (!ret)
        {
          Log::error() << "Tgov1d: initial valve position is outside the limits\n";
          return 1;
        }

        const RealT xturb = pv;

        y[XTURB] = xturb;
        y[PV]    = pv;

        pref_set_ = this->toSystemBase(wdb + R_ * pv);
        if (auto port = ports_.in.template get<Tgov1dSignalInputs::pref>())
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
      int Tgov1d<scalar_type, index_type>::tagDifferentiable()
      {
        const auto XTURB = static_cast<size_t>(Tgov1dInternalVariables::XTURB);
        const auto PV    = static_cast<size_t>(Tgov1dInternalVariables::PV);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XTURB] = true;
        tag_[PV]    = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Tgov1d<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Tgov1d<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA = static_cast<size_t>(Tgov1dExternalVariables::OMEGA);
        const auto PREF  = static_cast<size_t>(Tgov1dExternalVariables::PREF);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Tgov1dSignalInputs::speed>())
        {
          ws_indices_[OMEGA] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Tgov1dSignalInputs::pref>())
        {
          ws_indices_[PREF] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Tgov1d<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA = static_cast<size_t>(Tgov1dExternalVariables::OMEGA);
        const auto PREF  = static_cast<size_t>(Tgov1dExternalVariables::PREF);

        auto* ws = ws_.getData();

        ws[OMEGA] = omega_set_;
        ws[PREF]  = pref_set_;

        if (auto port = ports_.in.template get<Tgov1dSignalInputs::speed>())
        {
          ws[OMEGA] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Tgov1dSignalInputs::pref>())
        {
          ws[PREF] = port.readSignal();
        }

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();

        evaluateInternalResidual(y, yp, nullptr, ws, f);
        f_.setDataUpdated();

        return 0;
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Tgov1d<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Tgov1d<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto XTURB = static_cast<size_t>(Tgov1dInternalVariables::XTURB);
        const auto PV    = static_cast<size_t>(Tgov1dInternalVariables::PV);
        const auto PMECH = static_cast<size_t>(Tgov1dInternalVariables::PMECH);

        const auto OMEGA = static_cast<size_t>(Tgov1dExternalVariables::OMEGA);
        const auto PREF  = static_cast<size_t>(Tgov1dExternalVariables::PREF);

        const ScalarT xturb = y[XTURB];
        const ScalarT pv    = y[PV];
        const ScalarT pmech = y[PMECH];

        const ScalarT xturb_dot = yp[XTURB];
        const ScalarT pv_dot    = yp[PV];

        const ScalarT omega = ws[OMEGA];
        const ScalarT pref  = this->toComponentBase(ws[PREF]);

        const ScalarT wdb = Math::deadband2(freq_system_base_ * omega, freq_system_base_ * dbL_, freq_system_base_ * dbH_) / freq_system_base_;

        f[XTURB] = -xturb_dot + (pv - xturb) / T3_;
        f[PV]    = -pv_dot + Math::antiwindup(pv, -pv + (pref - wdb) / R_, Pvmin_, Pvmax_) / T1_;
        f[PMECH] = -this->toComponentBase(pmech) + Math::leadlag(pv, xturb, T2_, T3_) - Dt_ * wdb;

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
      void Tgov1d<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Tgov1d");

        Trate_ = reader.readReal(Params::Trate).value_or(Trate_);
        R_     = reader.readReal(Params::R).value_or(R_);
        T1_    = reader.readNonNegative(Params::T1).value_or(T1_);
        T2_    = reader.readReal(Params::T2).value_or(T2_);
        T3_    = reader.readNonNegative(Params::T3).value_or(T3_);
        Pvmax_ = reader.readReal(Params::Pvmax).value_or(Pvmax_);
        Pvmin_ = reader.readReal(Params::Pvmin).value_or(Pvmin_);
        Dt_    = reader.readReal(Params::Dt).value_or(Dt_);
        dbH_   = reader.readReal(Params::dbH).value_or(dbH_);
        dbL_   = reader.readReal(Params::dbL).value_or(dbL_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Tgov1d<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[static_cast<size_t>(Tgov1dInternalVariables::PMECH)]; });
        monitor_->set(Variable::valve, [this]
                      { return y_.getData()[static_cast<size_t>(Tgov1dInternalVariables::PV)]; });
        monitor_->set(Variable::turbine, [this]
                      { return y_.getData()[static_cast<size_t>(Tgov1dInternalVariables::XTURB)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Tgov1d<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Tgov1d: T1 and T3 below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Tgov1d<scalar_type, index_type>::setDerivedParameters()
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
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
