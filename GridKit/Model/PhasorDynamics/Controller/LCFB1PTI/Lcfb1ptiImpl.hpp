/**
 * @file Lcfb1ptiImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the LCFB1PTI turbine load model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/LCFB1PTI/Lcfb1pti.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/LCFB1PTI/Lcfb1ptiData.hpp>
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
       * @brief Construct a LCFB1PTI turbine load from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Lcfb1pti<scalar_type, index_type>::Lcfb1pti(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Lcfb1ptiInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Lcfb1pti<scalar_type, index_type>::~Lcfb1pti()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Lcfb1pti<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Lcfb1pti<scalar_type, index_type>::allocate()
      {
        const auto PREF = static_cast<size_t>(Lcfb1ptiInternalVariables::PREF);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<Lcfb1ptiExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Lcfb1ptiSignalOutputs::pref>())
        {
          port.link(&y[PREF], &(this->getVariableIndex(static_cast<IdxT>(PREF))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the LCFB1PTI configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Lcfb1pti<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Lcfb1pti");

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(emax_ > ZERO<RealT>, "emax must be positive");
        checks.check(Irmax_ > ZERO<RealT>, "Irmax must be positive");
        checks.check(!FrequencyBiasFlag_ || ports_.in.template get<Lcfb1ptiSignalInputs::freq>().connected(), "freq signal is required when FrequencyBiasFlag is enabled");
        checks.check(ports_.out.template get<Lcfb1ptiSignalOutputs::pref>().connected(), "pref output signal must be assigned");
        checks.check(ports_.in.template get<Lcfb1ptiSignalInputs::pelec>().connected(), "pelec input signal must be assigned");

        auto check_attached_signal = [&]<Lcfb1ptiSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Lcfb1ptiSignalInputs::pelec>("pelec");
        check_attached_signal.template operator()<Lcfb1ptiSignalInputs::freq>("freq");
        check_attached_signal.template operator()<Lcfb1ptiSignalInputs::pmwset>("pmwset");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Lcfb1pti<scalar_type, index_type>::initialize()
      {
        const auto PF   = static_cast<size_t>(Lcfb1ptiInternalVariables::PF);
        const auto XI   = static_cast<size_t>(Lcfb1ptiInternalVariables::XI);
        const auto ERR  = static_cast<size_t>(Lcfb1ptiInternalVariables::ERR);
        const auto PREF = static_cast<size_t>(Lcfb1ptiInternalVariables::PREF);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Lcfb1pti: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT pref = static_cast<RealT>(y[PREF]);

        if (auto port = ports_.in.template get<Lcfb1ptiSignalInputs::pelec>())
        {
          pelec_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Lcfb1ptiSignalInputs::freq>())
        {
          freq_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT pelec = this->toComponentBase(static_cast<RealT>(pelec_set_));
        const RealT freq  = static_cast<RealT>(freq_set_);

        ret = std::isfinite(pref) && std::isfinite(pelec) && std::isfinite(freq);
        if (!ret)
        {
          Log::error() << "Lcfb1pti: initial values must be finite\n";
          return 1;
        }

        const RealT pf  = pelec;
        const RealT xi  = ZERO<RealT>;
        const RealT err = ZERO<RealT>;
        Pref0_          = this->toComponentBase(pref);

        y[PF]  = pf;
        y[XI]  = xi;
        y[ERR] = err;

        pmwset_set_ = this->toSystemBase(pf + bias_on_ * Fb_ * (ONE<RealT> - freq));
        if (auto port = ports_.in.template get<Lcfb1ptiSignalInputs::pmwset>())
        {
          port.writeValue(pmwset_set_);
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
      int Lcfb1pti<scalar_type, index_type>::tagDifferentiable()
      {
        const auto PF = static_cast<size_t>(Lcfb1ptiInternalVariables::PF);
        const auto XI = static_cast<size_t>(Lcfb1ptiInternalVariables::XI);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[PF] = true;
        tag_[XI] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Lcfb1pti<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Lcfb1pti<scalar_type, index_type>::setSignalIndices()
      {
        const auto PELEC  = static_cast<size_t>(Lcfb1ptiExternalVariables::PELEC);
        const auto FREQ   = static_cast<size_t>(Lcfb1ptiExternalVariables::FREQ);
        const auto PMWSET = static_cast<size_t>(Lcfb1ptiExternalVariables::PMWSET);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Lcfb1ptiSignalInputs::pelec>())
        {
          ws_indices_[PELEC] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Lcfb1ptiSignalInputs::freq>())
        {
          ws_indices_[FREQ] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Lcfb1ptiSignalInputs::pmwset>())
        {
          ws_indices_[PMWSET] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Lcfb1pti<scalar_type, index_type>::evaluateResidual()
      {
        const auto PELEC  = static_cast<size_t>(Lcfb1ptiExternalVariables::PELEC);
        const auto FREQ   = static_cast<size_t>(Lcfb1ptiExternalVariables::FREQ);
        const auto PMWSET = static_cast<size_t>(Lcfb1ptiExternalVariables::PMWSET);

        auto* ws = ws_.getData();

        ws[PELEC]  = pelec_set_;
        ws[FREQ]   = freq_set_;
        ws[PMWSET] = pmwset_set_;

        if (auto port = ports_.in.template get<Lcfb1ptiSignalInputs::pelec>())
        {
          ws[PELEC] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Lcfb1ptiSignalInputs::freq>())
        {
          ws[FREQ] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Lcfb1ptiSignalInputs::pmwset>())
        {
          ws[PMWSET] = port.readSignal();
        }

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();

        evaluateInternalResidual(y, yp, nullptr, ws, f);
        f_.setDataUpdated();

        return 0;
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Lcfb1pti<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Lcfb1pti<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto PF   = static_cast<size_t>(Lcfb1ptiInternalVariables::PF);
        const auto XI   = static_cast<size_t>(Lcfb1ptiInternalVariables::XI);
        const auto ERR  = static_cast<size_t>(Lcfb1ptiInternalVariables::ERR);
        const auto PREF = static_cast<size_t>(Lcfb1ptiInternalVariables::PREF);

        const auto PELEC  = static_cast<size_t>(Lcfb1ptiExternalVariables::PELEC);
        const auto FREQ   = static_cast<size_t>(Lcfb1ptiExternalVariables::FREQ);
        const auto PMWSET = static_cast<size_t>(Lcfb1ptiExternalVariables::PMWSET);

        const ScalarT pf   = y[PF];
        const ScalarT xi   = y[XI];
        const ScalarT err  = y[ERR];
        const ScalarT pref = y[PREF];

        const ScalarT pf_dot = yp[PF];
        const ScalarT xi_dot = yp[XI];

        const ScalarT pelec  = this->toComponentBase(ws[PELEC]);
        const ScalarT freq   = ws[FREQ];
        const ScalarT pmwset = this->toComponentBase(ws[PMWSET]);

        const ScalarT ep = power_on_ * (pmwset - bias_on_ * Fb_ * (ONE<RealT> - freq) - pf);

        f[PF]   = -pf_dot + (pelec - pf) / Tpelec_;
        f[XI]   = -xi_dot + Ki_ * emax_ * Math::antiwindup(xi / Irmax_, err / emax_, -ONE<RealT>, ONE<RealT>);
        f[ERR]  = -err + emax_ * Math::clamp(Math::deadband2(ep / emax_, -db_ / emax_, db_ / emax_), -ONE<RealT>, ONE<RealT>);
        f[PREF] = -this->toComponentBase(pref) + Pref0_ + Irmax_ * Math::clamp((xi + Kp_ * err) / Irmax_, -ONE<RealT>, ONE<RealT>);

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
      void Lcfb1pti<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Lcfb1pti");

        mva_               = reader.readReal(Params::mva).value_or(mva_);
        Type_              = reader.readInteger(Params::Type).value_or(Type_);
        FrequencyBiasFlag_ = reader.readBool(Params::FrequencyBiasFlag).value_or(FrequencyBiasFlag_);
        PowerControlFlag_  = reader.readBool(Params::PowerControlFlag).value_or(PowerControlFlag_);
        db_                = reader.readNonNegative(Params::db).value_or(db_);
        emax_              = reader.readReal(Params::emax).value_or(emax_);
        Fb_                = reader.readReal(Params::Fb).value_or(Fb_);
        Kp_                = reader.readNonNegative(Params::Kp).value_or(Kp_);
        Ki_                = reader.readNonNegative(Params::Ki).value_or(Ki_);
        Tpelec_            = reader.readNonNegative(Params::Tpelec).value_or(Tpelec_);
        Irmax_             = reader.readReal(Params::Irmax).value_or(Irmax_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Lcfb1pti<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pref, [this]
                      { return y_.getData()[static_cast<size_t>(Lcfb1ptiInternalVariables::PREF)]; });
        monitor_->set(Variable::error, [this]
                      { return y_.getData()[static_cast<size_t>(Lcfb1ptiInternalVariables::ERR)]; });
        monitor_->set(Variable::bias, [this]
                      { return y_.getData()[static_cast<size_t>(Lcfb1ptiInternalVariables::XI)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Lcfb1pti<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Lcfb1pti: Tpelec below " << TIME_CONSTANT_MINIMUM << " s is raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Lcfb1pti<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tpelec_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tpelec_ = std::max(Tpelec_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        bias_on_  = static_cast<RealT>(FrequencyBiasFlag_);
        power_on_ = static_cast<RealT>(PowerControlFlag_);
      }
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
