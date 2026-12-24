/**
 * @file IeesgodImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the IEESGOD governor model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/IEESGOD/Ieesgod.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/IEESGOD/IeesgodData.hpp>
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
       * @brief Construct a IEESGOD governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Ieesgod<scalar_type, index_type>::Ieesgod(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<IeesgodInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Ieesgod<scalar_type, index_type>::~Ieesgod()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Ieesgod<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Ieesgod<scalar_type, index_type>::allocate()
      {
        const auto PMECH = static_cast<size_t>(IeesgodInternalVariables::PMECH);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<IeesgodExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<IeesgodSignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &(this->getVariableIndex(static_cast<IdxT>(PMECH))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the IEESGOD configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Ieesgod<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Ieesgod");

        checks.check(va_component_base_ > ZERO<RealT>, "Trate must be positive");
        checks.check(Pmin_ < Pmax_, "Pmin must be less than Pmax");
        checks.check(dbL_ <= ZERO<RealT> && ZERO<RealT> <= dbH_, "dbL must be nonpositive and dbH nonnegative");
        checks.check(ports_.out.template get<IeesgodSignalOutputs::pmech>().connected(), "pmech output signal must be assigned");

        auto check_attached_signal = [&]<IeesgodSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<IeesgodSignalInputs::speed>("speed");
        check_attached_signal.template operator()<IeesgodSignalInputs::pref>("pref");
        check_attached_signal.template operator()<IeesgodSignalInputs::paux>("paux");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Ieesgod<scalar_type, index_type>::initialize()
      {
        const auto X1    = static_cast<size_t>(IeesgodInternalVariables::X1);
        const auto X2    = static_cast<size_t>(IeesgodInternalVariables::X2);
        const auto P4    = static_cast<size_t>(IeesgodInternalVariables::P4);
        const auto P5    = static_cast<size_t>(IeesgodInternalVariables::P5);
        const auto P6    = static_cast<size_t>(IeesgodInternalVariables::P6);
        const auto PV    = static_cast<size_t>(IeesgodInternalVariables::PV);
        const auto PMECH = static_cast<size_t>(IeesgodInternalVariables::PMECH);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Ieesgod: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT pmech = static_cast<RealT>(y[PMECH]);

        if (auto port = ports_.in.template get<IeesgodSignalInputs::speed>())
        {
          omega_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<IeesgodSignalInputs::paux>())
        {
          paux_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT omega = static_cast<RealT>(omega_set_);
        const RealT paux  = this->toComponentBase(static_cast<RealT>(paux_set_));

        ret = std::isfinite(pmech) && std::isfinite(omega) && std::isfinite(paux);
        if (!ret)
        {
          Log::error() << "Ieesgod: initial values must be finite\n";
          return 1;
        }

        const RealT wdb = Math::deadband2(freq_system_base_ * omega, freq_system_base_ * dbL_, freq_system_base_ * dbH_) / freq_system_base_;
        const RealT p4  = this->toComponentBase(pmech);

        ret = p4 > Pmin_ && p4 < Pmax_;
        if (!ret)
        {
          Log::error() << "Ieesgod: initial mechanical power is outside the limits\n";
          return 1;
        }

        const RealT p5 = K2_ * p4;
        const RealT p6 = K3_ * p5;
        const RealT pv = p4;
        const RealT x1 = K1_ * wdb;
        const RealT x2 = x1;

        y[X1] = x1;
        y[X2] = x2;
        y[P4] = p4;
        y[P5] = p5;
        y[P6] = p6;
        y[PV] = pv;

        pref_set_ = this->toSystemBase(inverseClamp(pv, Pmin_, Pmax_) + x2 - paux);
        if (auto port = ports_.in.template get<IeesgodSignalInputs::pref>())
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
      int Ieesgod<scalar_type, index_type>::tagDifferentiable()
      {
        const auto X1 = static_cast<size_t>(IeesgodInternalVariables::X1);
        const auto X2 = static_cast<size_t>(IeesgodInternalVariables::X2);
        const auto P4 = static_cast<size_t>(IeesgodInternalVariables::P4);
        const auto P5 = static_cast<size_t>(IeesgodInternalVariables::P5);
        const auto P6 = static_cast<size_t>(IeesgodInternalVariables::P6);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[X1] = true;
        tag_[X2] = true;
        tag_[P4] = true;
        tag_[P5] = true;
        tag_[P6] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Ieesgod<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Ieesgod<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA = static_cast<size_t>(IeesgodExternalVariables::OMEGA);
        const auto PREF  = static_cast<size_t>(IeesgodExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(IeesgodExternalVariables::PAUX);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<IeesgodSignalInputs::speed>())
        {
          ws_indices_[OMEGA] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<IeesgodSignalInputs::pref>())
        {
          ws_indices_[PREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<IeesgodSignalInputs::paux>())
        {
          ws_indices_[PAUX] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Ieesgod<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA = static_cast<size_t>(IeesgodExternalVariables::OMEGA);
        const auto PREF  = static_cast<size_t>(IeesgodExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(IeesgodExternalVariables::PAUX);

        auto* ws = ws_.getData();

        ws[OMEGA] = omega_set_;
        ws[PREF]  = pref_set_;
        ws[PAUX]  = paux_set_;

        if (auto port = ports_.in.template get<IeesgodSignalInputs::speed>())
        {
          ws[OMEGA] = port.readSignal();
        }
        if (auto port = ports_.in.template get<IeesgodSignalInputs::pref>())
        {
          ws[PREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<IeesgodSignalInputs::paux>())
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
      const Model::VariableMonitorBase* Ieesgod<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Ieesgod<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto X1    = static_cast<size_t>(IeesgodInternalVariables::X1);
        const auto X2    = static_cast<size_t>(IeesgodInternalVariables::X2);
        const auto P4    = static_cast<size_t>(IeesgodInternalVariables::P4);
        const auto P5    = static_cast<size_t>(IeesgodInternalVariables::P5);
        const auto P6    = static_cast<size_t>(IeesgodInternalVariables::P6);
        const auto PV    = static_cast<size_t>(IeesgodInternalVariables::PV);
        const auto PMECH = static_cast<size_t>(IeesgodInternalVariables::PMECH);

        const auto OMEGA = static_cast<size_t>(IeesgodExternalVariables::OMEGA);
        const auto PREF  = static_cast<size_t>(IeesgodExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(IeesgodExternalVariables::PAUX);

        const ScalarT x1    = y[X1];
        const ScalarT x2    = y[X2];
        const ScalarT p4    = y[P4];
        const ScalarT p5    = y[P5];
        const ScalarT p6    = y[P6];
        const ScalarT pv    = y[PV];
        const ScalarT pmech = y[PMECH];

        const ScalarT x1_dot = yp[X1];
        const ScalarT x2_dot = yp[X2];
        const ScalarT p4_dot = yp[P4];
        const ScalarT p5_dot = yp[P5];
        const ScalarT p6_dot = yp[P6];

        const ScalarT omega = ws[OMEGA];
        const ScalarT pref  = this->toComponentBase(ws[PREF]);
        const ScalarT paux  = this->toComponentBase(ws[PAUX]);

        const ScalarT wdb = Math::deadband2(freq_system_base_ * omega, freq_system_base_ * dbL_, freq_system_base_ * dbH_) / freq_system_base_;

        f[X1]    = -x1_dot + (K1_ * wdb - x1) / T1_;
        f[X2]    = -x2_dot + (Math::leadlag(K1_ * wdb, x1, T2_, T1_) - x2) / T3_;
        f[P4]    = -p4_dot + (pv - p4) / T4_;
        f[P5]    = -p5_dot + (K2_ * p4 - p5) / T5_;
        f[P6]    = -p6_dot + (K3_ * p5 - p6) / T6_;
        f[PV]    = -pv + Math::clamp(pref + paux - x2, Pmin_, Pmax_);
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
      typename Ieesgod<scalar_type, index_type>::RealT Ieesgod<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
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
      void Ieesgod<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Ieesgod");

        // A missing rating leaves the zero component base that verify() rejects
        if (const auto rating = reader.readReal(Params::Trate))
        {
          this->setComponentBase(*rating * static_cast<RealT>(1.0e6));
        }
        T1_   = reader.readNonNegative(Params::T1).value_or(T1_);
        T2_   = reader.readNonNegative(Params::T2).value_or(T2_);
        T3_   = reader.readNonNegative(Params::T3).value_or(T3_);
        T4_   = reader.readNonNegative(Params::T4).value_or(T4_);
        T5_   = reader.readNonNegative(Params::T5).value_or(T5_);
        T6_   = reader.readNonNegative(Params::T6).value_or(T6_);
        K1_   = reader.readReal(Params::K1).value_or(K1_);
        K2_   = reader.readReal(Params::K2).value_or(K2_);
        K3_   = reader.readReal(Params::K3).value_or(K3_);
        Pmax_ = reader.readReal(Params::Pmax).value_or(Pmax_);
        Pmin_ = reader.readReal(Params::Pmin).value_or(Pmin_);
        dbH_  = reader.readReal(Params::dbH).value_or(dbH_);
        dbL_  = reader.readReal(Params::dbL).value_or(dbL_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Ieesgod<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[static_cast<size_t>(IeesgodInternalVariables::PMECH)]; });
        monitor_->set(Variable::valve, [this]
                      { return y_.getData()[static_cast<size_t>(IeesgodInternalVariables::PV)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Ieesgod<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Ieesgod: T1, T3, T4, T5, and T6 below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Ieesgod<scalar_type, index_type>::setDerivedParameters()
      {
        if (T1_ < TIME_CONSTANT_MINIMUM || T3_ < TIME_CONSTANT_MINIMUM || T4_ < TIME_CONSTANT_MINIMUM || T5_ < TIME_CONSTANT_MINIMUM || T6_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        T1_ = std::max(T1_, TIME_CONSTANT_MINIMUM);
        T3_ = std::max(T3_, TIME_CONSTANT_MINIMUM);
        T4_ = std::max(T4_, TIME_CONSTANT_MINIMUM);
        T5_ = std::max(T5_, TIME_CONSTANT_MINIMUM);
        T6_ = std::max(T6_, TIME_CONSTANT_MINIMUM);
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
