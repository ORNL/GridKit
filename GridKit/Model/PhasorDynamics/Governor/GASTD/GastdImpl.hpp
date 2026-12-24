/**
 * @file GastdImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the GASTD governor model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>
#include <limits>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/GASTD/Gastd.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/GASTD/GastdData.hpp>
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
       * @brief Construct a GASTD governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Gastd<scalar_type, index_type>::Gastd(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<GastdInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Gastd<scalar_type, index_type>::~Gastd()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Gastd<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Gastd<scalar_type, index_type>::allocate()
      {
        const auto PMECH = static_cast<size_t>(GastdInternalVariables::PMECH);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<GastdExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<GastdSignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &(this->getVariableIndex(static_cast<IdxT>(PMECH))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the GASTD configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Gastd<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Gastd");

        checks.check(va_component_base_ > ZERO<RealT>, "Trate must be positive");
        checks.check(R_ > ZERO<RealT>, "R must be positive");
        checks.check(Vmin_ <= Vmax_, "Vmin must be less than or equal to Vmax");
        checks.check(dbL_ <= ZERO<RealT> && ZERO<RealT> <= dbH_, "dbL must be nonpositive and dbH nonnegative");
        checks.check(ports_.out.template get<GastdSignalOutputs::pmech>().connected(), "pmech output signal must be assigned");

        auto check_attached_signal = [&]<GastdSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<GastdSignalInputs::speed>("speed");
        check_attached_signal.template operator()<GastdSignalInputs::pref>("pref");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Gastd<scalar_type, index_type>::initialize()
      {
        const auto XVALVE = static_cast<size_t>(GastdInternalVariables::XVALVE);
        const auto XFLOW  = static_cast<size_t>(GastdInternalVariables::XFLOW);
        const auto XTEMP  = static_cast<size_t>(GastdInternalVariables::XTEMP);
        const auto VLOAD  = static_cast<size_t>(GastdInternalVariables::VLOAD);
        const auto VTEMP  = static_cast<size_t>(GastdInternalVariables::VTEMP);
        const auto VLV    = static_cast<size_t>(GastdInternalVariables::VLV);
        const auto PMECH  = static_cast<size_t>(GastdInternalVariables::PMECH);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Gastd: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT pmech = static_cast<RealT>(y[PMECH]);

        if (auto port = ports_.in.template get<GastdSignalInputs::speed>())
        {
          omega_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT omega = static_cast<RealT>(omega_set_);

        ret = std::isfinite(pmech) && std::isfinite(omega);
        if (!ret)
        {
          Log::error() << "Gastd: initial values must be finite\n";
          return 1;
        }

        const RealT wdb      = Math::deadband2(freq_system_base_ * omega, freq_system_base_ * dbL_, freq_system_base_ * dbH_) / freq_system_base_;
        const RealT xflow    = this->toComponentBase(pmech) + Dturb_ * wdb;
        // Rounding of the base conversion at a limit
        const RealT rounding = static_cast<RealT>(4.0) * std::numeric_limits<RealT>::epsilon();

        ret = xflow >= Vmin_ - rounding && xflow <= Vmax_ + rounding;
        if (!ret)
        {
          Log::error() << "Gastd: initial fuel flow is outside the limits\n";
          return 1;
        }

        const RealT xvalve = xflow;
        const RealT xtemp  = xflow;
        const RealT vtemp  = At_ + Kt_ * (At_ - xtemp);

        ret = s_valve_ == ZERO<RealT> || vtemp > xflow;
        if (!ret)
        {
          Log::error() << "Gastd: initial fuel flow is at or above the temperature limit\n";
          return 1;
        }

        const RealT vload = inverseMin(xflow, vtemp, s_valve_);
        const RealT vlv   = Math::min(vload, vtemp);

        y[XVALVE] = xvalve;
        y[XFLOW]  = xflow;
        y[XTEMP]  = xtemp;
        y[VLOAD]  = vload;
        y[VTEMP]  = vtemp;
        y[VLV]    = vlv;

        pref_set_ = this->toSystemBase(vload + wdb / R_);
        if (auto port = ports_.in.template get<GastdSignalInputs::pref>())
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
      int Gastd<scalar_type, index_type>::tagDifferentiable()
      {
        const auto XVALVE = static_cast<size_t>(GastdInternalVariables::XVALVE);
        const auto XFLOW  = static_cast<size_t>(GastdInternalVariables::XFLOW);
        const auto XTEMP  = static_cast<size_t>(GastdInternalVariables::XTEMP);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XVALVE] = true;
        tag_[XFLOW]  = true;
        tag_[XTEMP]  = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Gastd<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Gastd<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA = static_cast<size_t>(GastdExternalVariables::OMEGA);
        const auto PREF  = static_cast<size_t>(GastdExternalVariables::PREF);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<GastdSignalInputs::speed>())
        {
          ws_indices_[OMEGA] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<GastdSignalInputs::pref>())
        {
          ws_indices_[PREF] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Gastd<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA = static_cast<size_t>(GastdExternalVariables::OMEGA);
        const auto PREF  = static_cast<size_t>(GastdExternalVariables::PREF);

        auto* ws = ws_.getData();

        ws[OMEGA] = omega_set_;
        ws[PREF]  = pref_set_;

        if (auto port = ports_.in.template get<GastdSignalInputs::speed>())
        {
          ws[OMEGA] = port.readSignal();
        }
        if (auto port = ports_.in.template get<GastdSignalInputs::pref>())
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
      const Model::VariableMonitorBase* Gastd<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Gastd<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto XVALVE = static_cast<size_t>(GastdInternalVariables::XVALVE);
        const auto XFLOW  = static_cast<size_t>(GastdInternalVariables::XFLOW);
        const auto XTEMP  = static_cast<size_t>(GastdInternalVariables::XTEMP);
        const auto VLOAD  = static_cast<size_t>(GastdInternalVariables::VLOAD);
        const auto VTEMP  = static_cast<size_t>(GastdInternalVariables::VTEMP);
        const auto VLV    = static_cast<size_t>(GastdInternalVariables::VLV);
        const auto PMECH  = static_cast<size_t>(GastdInternalVariables::PMECH);

        const auto OMEGA = static_cast<size_t>(GastdExternalVariables::OMEGA);
        const auto PREF  = static_cast<size_t>(GastdExternalVariables::PREF);

        const ScalarT xvalve = y[XVALVE];
        const ScalarT xflow  = y[XFLOW];
        const ScalarT xtemp  = y[XTEMP];
        const ScalarT vload  = y[VLOAD];
        const ScalarT vtemp  = y[VTEMP];
        const ScalarT vlv    = y[VLV];
        const ScalarT pmech  = y[PMECH];

        const ScalarT xvalve_dot = yp[XVALVE];
        const ScalarT xflow_dot  = yp[XFLOW];
        const ScalarT xtemp_dot  = yp[XTEMP];

        const ScalarT omega = ws[OMEGA];
        const ScalarT pref  = this->toComponentBase(ws[PREF]);

        const ScalarT wdb = Math::deadband2(freq_system_base_ * omega, freq_system_base_ * dbL_, freq_system_base_ * dbH_) / freq_system_base_;

        f[XVALVE] = -xvalve_dot + s_valve_ * Math::antiwindup(xvalve, vlv - xvalve, Vmin_, Vmax_) / T1_;
        f[XFLOW]  = -xflow_dot + (xvalve - xflow) / T2_;
        f[XTEMP]  = -xtemp_dot + (xflow - xtemp) / T3_;
        f[VLOAD]  = -wdb + R_ * (pref - vload);
        f[VTEMP]  = -vtemp + At_ + Kt_ * (At_ - xtemp);
        f[VLV]    = -vlv + Math::min(vload, vtemp);
        f[PMECH]  = -this->toComponentBase(pmech) + xflow - Dturb_ * wdb;

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Invert the smooth ramp on its positive range
       *
       * Used only by initialize().
       *
       * @param[in] value Positive smooth-ramp output.
       * @return Input whose smooth-ramp output equals @p value.
       */
      template <typename scalar_type, typename index_type>
      typename Gastd<scalar_type, index_type>::RealT Gastd<scalar_type, index_type>::inverseRamp(RealT value) const
      {
        const RealT mu = Math::MU<RealT>;
        return value + std::log(-std::expm1(-mu * value)) / mu;
      }

      /**
       * @brief Invert the smooth low-value gate
       *
       * Used only by initialize().
       *
       * @param[in] value Gate output, below @p other when the gate is on.
       * @param[in] other Second gate input.
       * @param[in] on Gate mask.
       * @return First gate input.
       */
      template <typename scalar_type, typename index_type>
      typename Gastd<scalar_type, index_type>::RealT Gastd<scalar_type, index_type>::inverseMin(RealT value, RealT other, RealT on) const
      {
        if (on == ZERO<RealT>)
        {
          return value;
        }
        return other - inverseRamp(other - value);
      }

      /**
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Gastd<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Gastd");

        R_     = reader.readReal(Params::R).value_or(R_);
        T1_    = reader.readNonNegative(Params::T1).value_or(T1_);
        T2_    = reader.readNonNegative(Params::T2).value_or(T2_);
        T3_    = reader.readNonNegative(Params::T3).value_or(T3_);
        At_    = reader.readNonNegative(Params::At).value_or(At_);
        Kt_    = reader.readNonNegative(Params::Kt).value_or(Kt_);
        Vmax_  = reader.readReal(Params::Vmax).value_or(Vmax_);
        Vmin_  = reader.readReal(Params::Vmin).value_or(Vmin_);
        Dturb_ = reader.readNonNegative(Params::Dturb).value_or(Dturb_);
        dbH_   = reader.readReal(Params::dbH).value_or(dbH_);
        dbL_   = reader.readReal(Params::dbL).value_or(dbL_);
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
      void Gastd<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[static_cast<size_t>(GastdInternalVariables::PMECH)]; });
        monitor_->set(Variable::xvalve, [this]
                      { return y_.getData()[static_cast<size_t>(GastdInternalVariables::XVALVE)]; });
        monitor_->set(Variable::xflow, [this]
                      { return y_.getData()[static_cast<size_t>(GastdInternalVariables::XFLOW)]; });
        monitor_->set(Variable::xtemp, [this]
                      { return y_.getData()[static_cast<size_t>(GastdInternalVariables::XTEMP)]; });
        monitor_->set(Variable::vload, [this]
                      { return y_.getData()[static_cast<size_t>(GastdInternalVariables::VLOAD)]; });
        monitor_->set(Variable::vtemp, [this]
                      { return y_.getData()[static_cast<size_t>(GastdInternalVariables::VTEMP)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Gastd<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Gastd: T1, T2, and T3 below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Gastd<scalar_type, index_type>::setDerivedParameters()
      {
        if (T1_ < TIME_CONSTANT_MINIMUM || T2_ < TIME_CONSTANT_MINIMUM || T3_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        T1_ = std::max(T1_, TIME_CONSTANT_MINIMUM);
        T2_ = std::max(T2_, TIME_CONSTANT_MINIMUM);
        T3_ = std::max(T3_, TIME_CONSTANT_MINIMUM);

        if (Vmin_ < Vmax_)
        {
          s_valve_ = ONE<RealT>;
        }
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
