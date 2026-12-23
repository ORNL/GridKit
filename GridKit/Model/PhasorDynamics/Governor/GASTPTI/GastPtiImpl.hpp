/**
 * @file GastPtiImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the GASTPTI governor model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <format>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/GASTPTI/GastPti.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/GASTPTI/GastPtiData.hpp>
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
      /// Logger used for GASTPTI diagnostics.
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Construct a GASTPTI governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      GastPti<scalar_type, index_type>::GastPti(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<GastPtiInternalVariables>());
      }

      /**
       * @brief Destroy the governor and its optional variable monitor.
       */
      template <typename scalar_type, typename index_type>
      GastPti<scalar_type, index_type>::~GastPti()
      {
      }

      /**
       * @brief Set the component ID
       *
       * @param[in] component_id Identifier assigned by the system model.
       */
      template <typename scalar_type, typename index_type>
      int GastPti<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and wire the mechanical-power output
       *
       * Sizes the state, residual, and signal-interface buffers, seeds the
       * identity index maps, and points the assigned `pmech` node at the
       * internal state it publishes. Repeated allocation by this model reuses
       * its existing link.
       * GASTPTI attaches to no bus, so the bus-interface buffer stays empty.
       *
       */
      template <typename scalar_type, typename index_type>
      int GastPti<scalar_type, index_type>::allocate()
      {
        const auto PMECH = static_cast<size_t>(GastPtiInternalVariables::PMECH);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<GastPtiExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        ports_.out.template get<GastPtiSignalOutputs::pmech>().link(&y[PMECH],
                                                                    &(this->getVariableIndex(static_cast<IdxT>(PMECH))));

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the GASTPTI configuration
       *
       * Checks finiteness and static parameter relationships,
       * system/component bases, the required mechanical-power output
       * assignment, attached external signals, and distinct indexed ports.
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks GastPti<scalar_type, index_type>::verify() const
      {
        const auto PMECH = static_cast<size_t>(GastPtiInternalVariables::PMECH);

        Model::ConfigurationChecks checks("GastPti");

        checks.check(std::isfinite(R_) && R_ > ZERO<RealT>, "R must be finite and positive");
        checks.check(std::isfinite(At_) && At_ >= ZERO<RealT>,
                     "At must be finite and non-negative");
        checks.check(std::isfinite(Kt_) && Kt_ >= ZERO<RealT>,
                     "Kt must be finite and non-negative");

        const bool finite_limits = std::isfinite(Vmin_) && std::isfinite(Vmax_);
        checks.check(finite_limits, "Vmin and Vmax must be finite");
        if (finite_limits)
        {
          checks.check(Vmin_ <= Vmax_, "Vmin must be less than or equal to Vmax");
        }

        checks.check(std::isfinite(Dturb_) && Dturb_ >= ZERO<RealT>,
                     "Dturb must be finite and non-negative");
        const bool valid_component_base = std::isfinite(va_component_base_)
                                          && va_component_base_ > ZERO<RealT>;
        const bool valid_system_base = std::isfinite(va_system_base_)
                                       && va_system_base_ > ZERO<RealT>;
        checks.check(valid_component_base, "component power base must be finite and positive");
        checks.check(valid_system_base, "system power base must be finite and positive");

        if (valid_component_base && valid_system_base)
        {
          const RealT system_to_component = va_system_base_ / va_component_base_;
          const RealT component_to_system = va_component_base_ / va_system_base_;
          checks.check(std::isfinite(system_to_component)
                           && system_to_component > ZERO<RealT>
                           && std::isfinite(component_to_system)
                           && component_to_system > ZERO<RealT>,
                       "system/component power-base conversion ratios must be finite and positive");
        }

        checks.check(ports_.out.template get<GastPtiSignalOutputs::pmech>().connected(),
                     "pmech output must be assigned");

        // An attached port must resolve to writable signal storage.
        auto check_attached_signal =
            [&]<GastPtiSignalInputs variable>(const char* name) -> bool
        {
          auto port = ports_.in.template get<variable>();

          if (port.connected())
          {
            if (!port.linked())
            {
              checks.fail(std::format("{} port attached with no linked source", name));
            }
            else
            {
              return true;
            }
          }
          return false;
        };

        const auto omega_linked =
            check_attached_signal
                .template operator()<GastPtiSignalInputs::speed>("speed");
        const auto        pref_linked =
            check_attached_signal
                .template operator()<GastPtiSignalInputs::pref>("pref");

        if (variable_indices_.size() == static_cast<size_t>(size_))
        {
          const IdxT pmech_index = variable_indices_[PMECH];

          if (omega_linked)
          {
            auto omega = ports_.in.template get<GastPtiSignalInputs::speed>();
            checks.check(omega.signalVariableIndex() != pmech_index,
                         "speed and pmech ports must use distinct signals");
          }
          if (pref_linked)
          {
            auto pref = ports_.in.template get<GastPtiSignalInputs::pref>();
            checks.check(pref.signalVariableIndex() != pmech_index,
                         "pref and pmech ports must use distinct signals");
          }
          if (omega_linked && pref_linked)
          {
            auto omega       = ports_.in.template get<GastPtiSignalInputs::speed>();
            auto omega_index = omega.signalVariableIndex();
            auto pref        = ports_.in.template get<GastPtiSignalInputs::pref>();
            auto pref_index  = pref.signalVariableIndex();

            if (omega_index != INVALID_INDEX<IdxT>
                || pref_index != INVALID_INDEX<IdxT>)
            {
              checks.check(omega_index != pref_index,
                           "speed and pref ports must use distinct signals");
            }
          }
        }

        return checks;
      }

      /**
       * @brief Initialize GASTPTI from its initial values
       *
       * A fuel flow outside [Vmin, Vmax] starts at the nearest limit.
       *
       * @pre allocate() has completed.
       *
       * @return int 0 on success; nonzero when the allocation or configuration
       *             check fails.
       */
      template <typename scalar_type, typename index_type>
      int GastPti<scalar_type, index_type>::initialize()
      {
        const auto XVALVE = static_cast<size_t>(GastPtiInternalVariables::XVALVE);
        const auto XFLOW  = static_cast<size_t>(GastPtiInternalVariables::XFLOW);
        const auto XTEMP  = static_cast<size_t>(GastPtiInternalVariables::XTEMP);
        const auto VLOAD  = static_cast<size_t>(GastPtiInternalVariables::VLOAD);
        const auto VTEMP  = static_cast<size_t>(GastPtiInternalVariables::VTEMP);
        const auto VLV    = static_cast<size_t>(GastPtiInternalVariables::VLV);
        const auto PMECH  = static_cast<size_t>(GastPtiInternalVariables::PMECH);

        if (!allocated_)
        {
          Log::error() << "GastPti: allocate must complete before initialize\n";
          return 1;
        }

        if (!this->verifyAndLog())
        {
          Log::error() << "GastPti: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const ScalarT xflow{std::clamp(this->toComponentBase(pmech_) + Dturb_ * speed_, Vmin_, Vmax_)};
        const ScalarT vload{this->toComponentBase(pref_) - speed_ / R_};
        const ScalarT vtemp = At_ + Kt_ * (At_ - xflow);

        y[XVALVE] = xflow;
        y[XFLOW]  = xflow;
        y[XTEMP]  = xflow;
        y[VLOAD]  = vload;
        y[VTEMP]  = vtemp;
        y[VLV]    = Math::min(vload, vtemp);
        y[PMECH]  = pmech_;

        ports_.in.template get<GastPtiSignalInputs::speed>().setConstant(ScalarT{speed_});
        ports_.in.template get<GastPtiSignalInputs::pref>().writeValue(ScalarT{pref_});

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
       *
       * The fuel-valve, fuel-flow, and exhaust-temperature feedback states
       * carry derivatives; every other internal variable is algebraic.
       *
       */
      template <typename scalar_type, typename index_type>
      int GastPti<scalar_type, index_type>::tagDifferentiable()
      {
        const auto XVALVE = static_cast<size_t>(GastPtiInternalVariables::XVALVE);
        const auto XFLOW  = static_cast<size_t>(GastPtiInternalVariables::XFLOW);
        const auto XTEMP  = static_cast<size_t>(GastPtiInternalVariables::XTEMP);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XVALVE] = true;
        tag_[XFLOW]  = true;
        tag_[XTEMP]  = true;
        return 0;
      }

      /**
       * @brief Compute the absolute tolerance for each variable in the model
       *
       * All GASTPTI variables are per-unit quantities of the same order, so
       * their absolute and relative tolerances use the same value.
       *
       * @param[in] rel_tol Solver relative tolerance.
       */
      template <typename scalar_type, typename index_type>
      int GastPti<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the signal inputs
       *
       */
      template <typename scalar_type, typename index_type>
      int GastPti<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA = static_cast<size_t>(GastPtiExternalVariables::OMEGA);
        const auto PREF  = static_cast<size_t>(GastPtiExternalVariables::PREF);

        ws_indices_[OMEGA] = ports_.in.template get<GastPtiSignalInputs::speed>().signalVariableIndex();
        ws_indices_[PREF]  = ports_.in.template get<GastPtiSignalInputs::pref>().signalVariableIndex();

        return 0;
      }

      /**
       * @brief Evaluate the seven GASTPTI-owned residual rows
       *
       * Refreshes the signal interface buffers and evaluates the internal
       * residual. GASTPTI attaches to no bus, so there is no bus interface to
       * refresh.
       *
       */
      template <typename scalar_type, typename index_type>
      int GastPti<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA = static_cast<size_t>(GastPtiExternalVariables::OMEGA);
        const auto PREF  = static_cast<size_t>(GastPtiExternalVariables::PREF);

        auto* ws = ws_.getData();

        ws[OMEGA] = ports_.in.template get<GastPtiSignalInputs::speed>().readSignal();
        ws[PREF]  = ports_.in.template get<GastPtiSignalInputs::pref>().readSignal();

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();

        evaluateInternalResidual(y, yp, nullptr, ws, f);
        f_.setDataUpdated();
        return 0;
      }

      /// Hessian of the steady-state residual
      template <typename scalar_type, typename index_type>
      int GastPti<scalar_type, index_type>::evaluateHessian(const RealT* lambda)
      {
        return Component<ScalarT, IdxT>::evaluateHessian(*this, BusPorts<ScalarT, IdxT, ModelDataT>{}, lambda);
      }

      /**
       * @brief Access the monitor
       *
       * @return Monitor for this model, or nullptr when the model was
       *         constructed without data.
       */
      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* GastPti<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      /**
       * @brief Internal residual
       *
       * Evaluates the three turbine states and the four algebraic rows
       * documented in the model README. The body is kept free of branches
       * and loops so that sparse automatic differentiation resolves a fixed
       * structure; the valve mask is resolved before residual evaluation.
       *
       * @param[in] y Internal variables in `GastPtiInternalVariables` order;
       *              each variable uses the base documented by its enum.
       * @param[in] yp Internal derivatives in the same enum order and bases.
       * @param[in] wb Bus voltage components; unused, GASTPTI attaches to no bus.
       * @param[in] ws External signals in `GastPtiExternalVariables` order:
       *               per-unit speed deviation followed by system-base
       *               active-power reference.
       * @param[out] f Model-owned residuals in `GastPtiInternalVariables` order.
       */
      template <typename scalar_type, typename index_type>
      [[gnu::always_inline]] inline int
      GastPti<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto XVALVE = static_cast<size_t>(GastPtiInternalVariables::XVALVE);
        const auto XFLOW  = static_cast<size_t>(GastPtiInternalVariables::XFLOW);
        const auto XTEMP  = static_cast<size_t>(GastPtiInternalVariables::XTEMP);
        const auto VLOAD  = static_cast<size_t>(GastPtiInternalVariables::VLOAD);
        const auto VTEMP  = static_cast<size_t>(GastPtiInternalVariables::VTEMP);
        const auto VLV    = static_cast<size_t>(GastPtiInternalVariables::VLV);
        const auto PMECH  = static_cast<size_t>(GastPtiInternalVariables::PMECH);

        const auto OMEGA = static_cast<size_t>(GastPtiExternalVariables::OMEGA);
        const auto PREF  = static_cast<size_t>(GastPtiExternalVariables::PREF);

        static_cast<void>(wb);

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

        const ScalarT valve_target =
            Math::antiwindup(xvalve, vlv - xvalve, Vmin_, Vmax_);

        f[XVALVE] = -xvalve_dot + s_valve_ * valve_target / T1_;
        f[XFLOW]  = -xflow_dot + (-xflow + xvalve) / T2_;
        f[XTEMP]  = -xtemp_dot + (-xtemp + xflow) / T3_;
        f[VLOAD]  = -omega + R_ * (pref - vload);
        f[VTEMP]  = -vtemp + At_ + Kt_ * (At_ - xtemp);
        f[VLV]    = -vlv + Math::min(vload, vtemp);
        f[PMECH]  = -this->toComponentBase(pmech) + xflow - Dturb_ * omega;

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Floor one turbine time constant
       *
       * A value below the floor is raised and reported through the return
       * value.
       *
       * @param[in,out] value Time constant to floor.
       * @return true when the value was raised to the floor.
       */
      template <typename scalar_type, typename index_type>
      bool GastPti<scalar_type, index_type>::floorTimeConstant(RealT& value)
      {
        const bool raised = value < TIME_CONSTANT_MINIMUM;
        value             = std::max(value, TIME_CONSTANT_MINIMUM);
        return raised;
      }

      /**
       * @brief Read parameters and initial values from the model data
       *
       * Omitted optional parameters retain their documented defaults. Invalid
       * values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void GastPti<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::ParameterReader    reader(data, "GastPti");
        const Model::InitialValueReader initial_values(data, "GastPti");

        pmech_ = initial_values.readReal(InitialValue::pmech).value_or(pmech_);
        speed_ = initial_values.readReal(InitialValue::speed).value_or(speed_);
        pref_  = initial_values.readReal(InitialValue::pref).value_or(pref_);
        R_     = reader.readReal(Params::R).value_or(R_);
        T1_    = reader.readNonNegative(Params::T1).value_or(T1_);
        T2_    = reader.readNonNegative(Params::T2).value_or(T2_);
        T3_    = reader.readNonNegative(Params::T3).value_or(T3_);
        At_    = reader.readReal(Params::At).value_or(At_);
        Kt_    = reader.readReal(Params::Kt).value_or(Kt_);
        Vmax_  = reader.readReal(Params::Vmax).value_or(Vmax_);
        Vmin_  = reader.readReal(Params::Vmin).value_or(Vmin_);
        Dturb_ = reader.readReal(Params::Dturb).value_or(Dturb_);
        // A missing rating leaves the zero component base that verify() rejects
        if (const auto trate = reader.readReal(Params::Trate))
        {
          this->setComponentBase(*trate * static_cast<RealT>(1.0e6));
        }

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables to their internal states
       *
       * The mechanical-power output is published on the system base and the
       * remaining outputs on the component base, as documented in the model
       * README.
       */
      template <typename scalar_type, typename index_type>
      void GastPti<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[static_cast<size_t>(GastPtiInternalVariables::PMECH)]; });
        monitor_->set(Variable::xvalve, [this]
                      { return y_.getData()[static_cast<size_t>(GastPtiInternalVariables::XVALVE)]; });
        monitor_->set(Variable::xflow, [this]
                      { return y_.getData()[static_cast<size_t>(GastPtiInternalVariables::XFLOW)]; });
        monitor_->set(Variable::xtemp, [this]
                      { return y_.getData()[static_cast<size_t>(GastPtiInternalVariables::XTEMP)]; });
        monitor_->set(Variable::vload, [this]
                      { return y_.getData()[static_cast<size_t>(GastPtiInternalVariables::VLOAD)]; });
        monitor_->set(Variable::vtemp, [this]
                      { return y_.getData()[static_cast<size_t>(GastPtiInternalVariables::VTEMP)]; });
      }

      /**
       * @brief Static method to log time constant warnings
       *
       * @note Guarded by a static std::atomic<bool> flag so the warning is
       *       printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void GastPti<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "GastPti: T1, T2, and T3 below "
                       << TIME_CONSTANT_MINIMUM
                       << " s are raised to that floor to keep the turbine lags well posed\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       *
       * Raises each turbine lag in place so every explicit differential row
       * retains a nonzero denominator. Equal valve limits block the valve.
       */
      template <typename scalar_type, typename index_type>
      void GastPti<scalar_type, index_type>::setDerivedParameters()
      {
        bool floor_warning = false;

        floor_warning |= floorTimeConstant(T1_);
        floor_warning |= floorTimeConstant(T2_);
        floor_warning |= floorTimeConstant(T3_);

        if (floor_warning)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        s_valve_ = ZERO<RealT>;
        if (Vmin_ < Vmax_)
        {
          s_valve_ = ONE<RealT>;
        }
      }

    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
