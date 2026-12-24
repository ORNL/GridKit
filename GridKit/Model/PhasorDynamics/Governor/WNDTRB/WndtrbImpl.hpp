/**
 * @file WndtrbImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the WNDTRB governor model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>
#include <numbers>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WNDTRB/Wndtrb.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WNDTRB/WndtrbData.hpp>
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
       * @brief Construct a WNDTRB governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Wndtrb<scalar_type, index_type>::Wndtrb(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<WndtrbInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Wndtrb<scalar_type, index_type>::~Wndtrb()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Wndtrb<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Wndtrb<scalar_type, index_type>::allocate()
      {
        const auto PMECH = static_cast<size_t>(WndtrbInternalVariables::PMECH);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<WndtrbExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<WndtrbSignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &(this->getVariableIndex(static_cast<IdxT>(PMECH))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the WNDTRB configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Wndtrb<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Wndtrb");

        checks.check(va_component_base_ > ZERO<RealT>, "Trate must be positive");
        checks.check(BPRmx_ > ZERO<RealT>, "BPRmx must be positive");
        checks.check(Pwo_ > ZERO<RealT>, "Pwo must be positive");
        checks.check(ports_.out.template get<WndtrbSignalOutputs::pmech>().connected(), "pmech output signal must be assigned");

        auto check_attached_signal = [&]<WndtrbSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<WndtrbSignalInputs::speed>("speed");
        check_attached_signal.template operator()<WndtrbSignalInputs::wref>("wref");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Wndtrb<scalar_type, index_type>::initialize()
      {
        const auto XR    = static_cast<size_t>(WndtrbInternalVariables::XR);
        const auto THETA = static_cast<size_t>(WndtrbInternalVariables::THETA);
        const auto FP    = static_cast<size_t>(WndtrbInternalVariables::FP);
        const auto PMECH = static_cast<size_t>(WndtrbInternalVariables::PMECH);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Wndtrb: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT pmech = static_cast<RealT>(y[PMECH]);

        if (auto port = ports_.in.template get<WndtrbSignalInputs::speed>())
        {
          omega_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT omega = static_cast<RealT>(omega_set_);

        ret = std::isfinite(pmech) && std::isfinite(omega);
        if (!ret)
        {
          Log::error() << "Wndtrb: initial values must be finite\n";
          return 1;
        }

        const RealT xr = ZERO<RealT>;
        const RealT fp = this->toComponentBase(pmech) / Pwo_;

        ret = fp >= ZERO<RealT> && fp <= ONE<RealT>;
        if (!ret)
        {
          Log::error() << "Wndtrb: initial mechanical power must be between 0 and Pwo\n";
          return 1;
        }

        const RealT theta = std::acos(fp) * static_cast<RealT>(180.0) / std::numbers::pi_v<RealT>;

        y[XR]    = xr;
        y[THETA] = theta;
        y[FP]    = fp;

        wref_set_ = omega;
        if (auto port = ports_.in.template get<WndtrbSignalInputs::wref>())
        {
          port.writeValue(wref_set_);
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
      int Wndtrb<scalar_type, index_type>::tagDifferentiable()
      {
        const auto XR    = static_cast<size_t>(WndtrbInternalVariables::XR);
        const auto THETA = static_cast<size_t>(WndtrbInternalVariables::THETA);
        const auto FP    = static_cast<size_t>(WndtrbInternalVariables::FP);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XR]    = true;
        tag_[THETA] = true;
        tag_[FP]    = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Wndtrb<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Wndtrb<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA = static_cast<size_t>(WndtrbExternalVariables::OMEGA);
        const auto WREF  = static_cast<size_t>(WndtrbExternalVariables::WREF);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<WndtrbSignalInputs::speed>())
        {
          ws_indices_[OMEGA] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<WndtrbSignalInputs::wref>())
        {
          ws_indices_[WREF] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Wndtrb<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA = static_cast<size_t>(WndtrbExternalVariables::OMEGA);
        const auto WREF  = static_cast<size_t>(WndtrbExternalVariables::WREF);

        auto* ws = ws_.getData();

        ws[OMEGA] = omega_set_;
        ws[WREF]  = wref_set_;

        if (auto port = ports_.in.template get<WndtrbSignalInputs::speed>())
        {
          ws[OMEGA] = port.readSignal();
        }
        if (auto port = ports_.in.template get<WndtrbSignalInputs::wref>())
        {
          ws[WREF] = port.readSignal();
        }

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();

        evaluateInternalResidual(y, yp, nullptr, ws, f);
        f_.setDataUpdated();

        return 0;
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Wndtrb<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Wndtrb<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto XR    = static_cast<size_t>(WndtrbInternalVariables::XR);
        const auto THETA = static_cast<size_t>(WndtrbInternalVariables::THETA);
        const auto FP    = static_cast<size_t>(WndtrbInternalVariables::FP);
        const auto PMECH = static_cast<size_t>(WndtrbInternalVariables::PMECH);

        const auto OMEGA = static_cast<size_t>(WndtrbExternalVariables::OMEGA);
        const auto WREF  = static_cast<size_t>(WndtrbExternalVariables::WREF);

        const ScalarT xr    = y[XR];
        const ScalarT theta = y[THETA];
        const ScalarT fp    = y[FP];
        const ScalarT pmech = y[PMECH];

        const ScalarT xr_dot    = yp[XR];
        const ScalarT theta_dot = yp[THETA];
        const ScalarT fp_dot    = yp[FP];

        const ScalarT omega = ws[OMEGA];
        const ScalarT wref  = ws[WREF];

        const ScalarT ew   = omega - wref;
        const ScalarT rate = Math::slew(Kp_ * Math::leadlag(ew, xr, T1_, T2_), BPRmx_);

        f[XR]    = -xr_dot + (ew - xr) / T2_;
        f[THETA] = -theta_dot + Math::antiwindup(theta, rate, ZERO<RealT>, static_cast<RealT>(90.0));
        f[FP]    = -fp_dot + (std::cos(theta * std::numbers::pi_v<RealT> / static_cast<RealT>(180.0)) - fp) / Ta_;
        f[PMECH] = -this->toComponentBase(pmech) + Pwo_ * fp;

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
      void Wndtrb<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Wndtrb");

        // A missing rating leaves the zero component base that verify() rejects
        if (const auto rating = reader.readReal(Params::Trate))
        {
          this->setComponentBase(*rating * static_cast<RealT>(1.0e6));
        }
        Ta_    = reader.readNonNegative(Params::Ta).value_or(Ta_);
        Kp_    = reader.readNonNegative(Params::Kp).value_or(Kp_);
        T1_    = reader.readNonNegative(Params::T1).value_or(T1_);
        T2_    = reader.readNonNegative(Params::T2).value_or(T2_);
        BPRmx_ = reader.readReal(Params::BPRmx).value_or(BPRmx_);
        Pwo_   = reader.readReal(Params::Pwo).value_or(Pwo_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Wndtrb<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[static_cast<size_t>(WndtrbInternalVariables::PMECH)]; });
        monitor_->set(Variable::theta, [this]
                      { return y_.getData()[static_cast<size_t>(WndtrbInternalVariables::THETA)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Wndtrb<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Wndtrb: Ta and T2 below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Wndtrb<scalar_type, index_type>::setDerivedParameters()
      {
        if (Ta_ < TIME_CONSTANT_MINIMUM || T2_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Ta_ = std::max(Ta_, TIME_CONSTANT_MINIMUM);
        T2_ = std::max(T2_, TIME_CONSTANT_MINIMUM);
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
