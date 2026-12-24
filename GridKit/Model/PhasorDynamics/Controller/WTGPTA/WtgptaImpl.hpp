/**
 * @file WtgptaImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the WTGPTA pitch-control model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WTGPTA/Wtgpta.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WTGPTA/WtgptaData.hpp>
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
       * @brief Construct a WTGPTA pitch-control from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Wtgpta<scalar_type, index_type>::Wtgpta(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<WtgptaInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Wtgpta<scalar_type, index_type>::~Wtgpta()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Wtgpta<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Wtgpta<scalar_type, index_type>::allocate()
      {
        const auto THETA = static_cast<size_t>(WtgptaInternalVariables::THETA);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<WtgptaExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<WtgptaSignalOutputs::theta>())
        {
          port.link(&y[THETA], &(this->getVariableIndex(static_cast<IdxT>(THETA))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the WTGPTA configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Wtgpta<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Wtgpta");

        checks.check(va_component_base_ > ZERO<RealT>, "MVABase must be positive");
        checks.check(ThetaMin_ < ThetaMax_, "ThetaMin must be less than ThetaMax");
        checks.check(RThetaMin_ < ZERO<RealT> && RThetaMax_ > ZERO<RealT>, "RThetaMin must be negative and RThetaMax positive");
        checks.check(ports_.out.template get<WtgptaSignalOutputs::theta>().connected(), "theta output signal must be assigned");

        auto check_attached_signal = [&]<WtgptaSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<WtgptaSignalInputs::speedt>("speedt");
        check_attached_signal.template operator()<WtgptaSignalInputs::wref>("wref");
        check_attached_signal.template operator()<WtgptaSignalInputs::pord>("pord");
        check_attached_signal.template operator()<WtgptaSignalInputs::pref>("pref");

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Wtgpta<scalar_type, index_type>::initialize()
      {
        const auto THETA    = static_cast<size_t>(WtgptaInternalVariables::THETA);
        const auto XW       = static_cast<size_t>(WtgptaInternalVariables::XW);
        const auto XC       = static_cast<size_t>(WtgptaInternalVariables::XC);
        const auto EP       = static_cast<size_t>(WtgptaInternalVariables::EP);
        const auto EW       = static_cast<size_t>(WtgptaInternalVariables::EW);
        const auto THETAREF = static_cast<size_t>(WtgptaInternalVariables::THETAREF);

        if (!this->verifyAndLog())
        {
          Log::error() << "Wtgpta: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const ScalarT theta{theta_};
        const ScalarT omegat{speedt_};
        const ScalarT wref{wref_};
        const ScalarT pord{this->toComponentBase(pord_)};
        const ScalarT pref{this->toComponentBase(pref_)};

        const ScalarT ep = pord - pref;
        const ScalarT ew = omegat - wref + Kcc_ * ep;
        const ScalarT yc{std::clamp(ZERO<RealT>, ThetaMin_, ThetaMax_)};
        const ScalarT xc{restingIntegral(static_cast<RealT>(yc), ThetaMin_, ThetaMax_) - Kpc_ * ep};
        const ScalarT xw{restingIntegral(static_cast<RealT>(theta - yc), ThetaMin_, ThetaMax_) - Kpp_ * ew};

        y[THETA]    = theta_;
        y[XW]       = xw;
        y[XC]       = xc;
        y[EP]       = ep;
        y[EW]       = ew;
        y[THETAREF] = Math::clamp(xw + Kpp_ * ew, ThetaMin_, ThetaMax_) + Math::clamp(xc + Kpc_ * ep, ThetaMin_, ThetaMax_);

        ports_.in.template get<WtgptaSignalInputs::speedt>().writeValue(ScalarT{speedt_});
        ports_.in.template get<WtgptaSignalInputs::wref>().writeValue(ScalarT{wref_});
        ports_.in.template get<WtgptaSignalInputs::pord>().writeValue(ScalarT{pord_});
        ports_.in.template get<WtgptaSignalInputs::pref>().writeValue(ScalarT{pref_});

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
      int Wtgpta<scalar_type, index_type>::tagDifferentiable()
      {
        const auto THETA = static_cast<size_t>(WtgptaInternalVariables::THETA);
        const auto XW    = static_cast<size_t>(WtgptaInternalVariables::XW);
        const auto XC    = static_cast<size_t>(WtgptaInternalVariables::XC);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[THETA] = true;
        tag_[XW]    = true;
        tag_[XC]    = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Wtgpta<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Wtgpta<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGAT = static_cast<size_t>(WtgptaExternalVariables::OMEGAT);
        const auto WREF   = static_cast<size_t>(WtgptaExternalVariables::WREF);
        const auto PORD   = static_cast<size_t>(WtgptaExternalVariables::PORD);
        const auto PREF   = static_cast<size_t>(WtgptaExternalVariables::PREF);

        ws_indices_[OMEGAT] = ports_.in.template get<WtgptaSignalInputs::speedt>().signalVariableIndex();
        ws_indices_[WREF]   = ports_.in.template get<WtgptaSignalInputs::wref>().signalVariableIndex();
        ws_indices_[PORD]   = ports_.in.template get<WtgptaSignalInputs::pord>().signalVariableIndex();
        ws_indices_[PREF]   = ports_.in.template get<WtgptaSignalInputs::pref>().signalVariableIndex();

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Wtgpta<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGAT = static_cast<size_t>(WtgptaExternalVariables::OMEGAT);
        const auto WREF   = static_cast<size_t>(WtgptaExternalVariables::WREF);
        const auto PORD   = static_cast<size_t>(WtgptaExternalVariables::PORD);
        const auto PREF   = static_cast<size_t>(WtgptaExternalVariables::PREF);

        auto* ws = ws_.getData();

        ws[OMEGAT] = ports_.in.template get<WtgptaSignalInputs::speedt>().readSignal();
        ws[WREF]   = ports_.in.template get<WtgptaSignalInputs::wref>().readSignal();
        ws[PORD]   = ports_.in.template get<WtgptaSignalInputs::pord>().readSignal();
        ws[PREF]   = ports_.in.template get<WtgptaSignalInputs::pref>().readSignal();

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();

        evaluateInternalResidual(y, yp, nullptr, ws, f);
        f_.setDataUpdated();

        return 0;
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Wtgpta<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Wtgpta<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto THETA    = static_cast<size_t>(WtgptaInternalVariables::THETA);
        const auto XW       = static_cast<size_t>(WtgptaInternalVariables::XW);
        const auto XC       = static_cast<size_t>(WtgptaInternalVariables::XC);
        const auto EP       = static_cast<size_t>(WtgptaInternalVariables::EP);
        const auto EW       = static_cast<size_t>(WtgptaInternalVariables::EW);
        const auto THETAREF = static_cast<size_t>(WtgptaInternalVariables::THETAREF);

        const auto OMEGAT = static_cast<size_t>(WtgptaExternalVariables::OMEGAT);
        const auto WREF   = static_cast<size_t>(WtgptaExternalVariables::WREF);
        const auto PORD   = static_cast<size_t>(WtgptaExternalVariables::PORD);
        const auto PREF   = static_cast<size_t>(WtgptaExternalVariables::PREF);

        const ScalarT theta    = y[THETA];
        const ScalarT xw       = y[XW];
        const ScalarT xc       = y[XC];
        const ScalarT ep       = y[EP];
        const ScalarT ew       = y[EW];
        const ScalarT thetaref = y[THETAREF];

        const ScalarT theta_dot = yp[THETA];
        const ScalarT xw_dot    = yp[XW];
        const ScalarT xc_dot    = yp[XC];

        const ScalarT omegat = ws[OMEGAT];
        const ScalarT wref   = ws[WREF];
        const ScalarT pord   = this->toComponentBase(ws[PORD]);
        const ScalarT pref   = this->toComponentBase(ws[PREF]);

        f[THETA]    = -theta_dot + Math::antiwindup(theta, Math::clamp((thetaref - theta) / Tp_, RThetaMin_, RThetaMax_), ThetaMin_, ThetaMax_);
        f[XW]       = -xw_dot + Math::antiwindup(xw, Kip_ * ew, ThetaMin_, ThetaMax_);
        f[XC]       = -xc_dot + Math::antiwindup(xc, Kic_ * ep, ThetaMin_, ThetaMax_);
        f[EP]       = -ep + pord - pref;
        f[EW]       = -ew + omegat - wref + Kcc_ * ep;
        f[THETAREF] = -thetaref + Math::clamp(xw + Kpp_ * ew, ThetaMin_, ThetaMax_) + Math::clamp(xc + Kpc_ * ep, ThetaMin_, ThetaMax_);

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Resting state of a limited integral
       *
       * An integral at a limit rests just beyond it, where the smooth limiter is closed to rounding.
       *
       * @param[in] value Limited value of the integral.
       * @param[in] lower Lower limit.
       * @param[in] upper Upper limit.
       * @return State whose limited value equals @p value.
       */
      template <typename scalar_type, typename index_type>
      typename Wtgpta<scalar_type, index_type>::RealT Wtgpta<scalar_type, index_type>::restingIntegral(RealT value, RealT lower, RealT upper) const
      {
        const RealT closed = static_cast<RealT>(36.0) / Math::MU<RealT>;
        if (value <= lower)
        {
          return lower - closed;
        }
        if (value >= upper)
        {
          return upper + closed;
        }
        return value;
      }

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Wtgpta<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Wtgpta");
        const Model::ParameterReader    reader(data, "Wtgpta");

        theta_  = initial_values.readReal(InitialValue::theta).value_or(theta_);
        speedt_ = initial_values.readReal(InitialValue::speedt).value_or(speedt_);
        wref_   = initial_values.readReal(InitialValue::wref).value_or(wref_);
        pord_   = initial_values.readReal(InitialValue::pord).value_or(pord_);
        pref_   = initial_values.readReal(InitialValue::pref).value_or(pref_);

        Tp_        = reader.readNonNegative(Params::Tp).value_or(Tp_);
        Kpp_       = reader.readNonNegative(Params::Kpp).value_or(Kpp_);
        Kip_       = reader.readNonNegative(Params::Kip).value_or(Kip_);
        Kpc_       = reader.readNonNegative(Params::Kpc).value_or(Kpc_);
        Kic_       = reader.readNonNegative(Params::Kic).value_or(Kic_);
        ThetaMin_  = reader.readReal(Params::ThetaMin).value_or(ThetaMin_);
        ThetaMax_  = reader.readReal(Params::ThetaMax).value_or(ThetaMax_);
        RThetaMin_ = reader.readReal(Params::RThetaMin).value_or(RThetaMin_);
        RThetaMax_ = reader.readReal(Params::RThetaMax).value_or(RThetaMax_);
        Kcc_       = reader.readReal(Params::Kcc).value_or(Kcc_);
        MVABase_   = reader.readReal(Params::MVABase).value_or(MVABase_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Wtgpta<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::theta, [this]
                      { return y_.getData()[static_cast<size_t>(WtgptaInternalVariables::THETA)]; });
        monitor_->set(Variable::pitchcontrol, [this]
                      { return y_.getData()[static_cast<size_t>(WtgptaInternalVariables::XW)]; });
        monitor_->set(Variable::pitchcomp, [this]
                      { return y_.getData()[static_cast<size_t>(WtgptaInternalVariables::XC)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Wtgpta<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Wtgpta: Tp below " << TIME_CONSTANT_MINIMUM << " s is raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Wtgpta<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tp_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tp_ = std::max(Tp_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(MVABase_ * static_cast<RealT>(1.0e6));
      }
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
