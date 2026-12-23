/**
 * @file WtgtrqaImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the WTGTRQA torque-control model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WTGTRQA/Wtgtrqa.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WTGTRQA/WtgtrqaData.hpp>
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
       * @brief Construct a WTGTRQA torque-control from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Wtgtrqa<scalar_type, index_type>::Wtgtrqa(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<WtgtrqaInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Wtgtrqa<scalar_type, index_type>::~Wtgtrqa()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Wtgtrqa<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Wtgtrqa<scalar_type, index_type>::allocate()
      {
        const auto WREF = static_cast<size_t>(WtgtrqaInternalVariables::WREF);
        const auto PREF = static_cast<size_t>(WtgtrqaInternalVariables::PREF);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<WtgtrqaExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<WtgtrqaSignalOutputs::pref>())
        {
          port.link(&y[PREF], &(this->getVariableIndex(static_cast<IdxT>(PREF))));
        }
        if (auto port = ports_.out.template get<WtgtrqaSignalOutputs::wref>())
        {
          port.link(&y[WREF], &(this->getVariableIndex(static_cast<IdxT>(WREF))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the WTGTRQA configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Wtgtrqa<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Wtgtrqa");

        checks.check(va_component_base_ > ZERO<RealT>, "MVABase must be positive");
        checks.check(Flag_ == 0 || Flag_ == 1, "Flag must be 0 or 1");
        checks.check(Temin_ < Temax_, "Temin must be less than Temax");
        checks.check(P1_ < P2_ && P2_ < P3_ && P3_ < P4_, "P1 to P4 must be increasing");
        checks.check(ports_.out.template get<WtgtrqaSignalOutputs::pref>().connected(), "pref output signal must be assigned");
        checks.check(ports_.in.template get<WtgtrqaSignalInputs::pelec>().connected(), "pelec input signal must be assigned");
        checks.check(ports_.in.template get<WtgtrqaSignalInputs::speedg>().connected(), "speedg input signal must be assigned");

        auto check_attached_signal = [&]<WtgtrqaSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<WtgtrqaSignalInputs::pelec>("pelec");
        check_attached_signal.template operator()<WtgtrqaSignalInputs::speedg>("speedg");
        check_attached_signal.template operator()<WtgtrqaSignalInputs::pref0>("pref0");
        check_attached_signal.template operator()<WtgtrqaSignalInputs::sdip>("sdip");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Wtgtrqa<scalar_type, index_type>::initialize()
      {
        const auto WREF = static_cast<size_t>(WtgtrqaInternalVariables::WREF);
        const auto PF   = static_cast<size_t>(WtgtrqaInternalVariables::PF);
        const auto XT   = static_cast<size_t>(WtgtrqaInternalVariables::XT);
        const auto ERR  = static_cast<size_t>(WtgtrqaInternalVariables::ERR);
        const auto TE   = static_cast<size_t>(WtgtrqaInternalVariables::TE);
        const auto PREF = static_cast<size_t>(WtgtrqaInternalVariables::PREF);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Wtgtrqa: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT pref = static_cast<RealT>(y[PREF]);

        if (auto port = ports_.in.template get<WtgtrqaSignalInputs::pelec>())
        {
          pelec_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<WtgtrqaSignalInputs::speedg>())
        {
          omegag_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<WtgtrqaSignalInputs::sdip>())
        {
          sdip_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT pelec  = this->toComponentBase(static_cast<RealT>(pelec_set_));
        const RealT omegag = static_cast<RealT>(omegag_set_);
        const RealT sdip   = static_cast<RealT>(sdip_set_);

        ret = std::isfinite(pref) && std::isfinite(pelec) && std::isfinite(omegag) && std::isfinite(sdip);
        if (!ret)
        {
          Log::error() << "Wtgtrqa: initial values must be finite\n";
          return 1;
        }

        ret = omegag > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Wtgtrqa: initial generator speed must be positive\n";
          return 1;
        }

        const RealT pf   = pelec;
        const RealT wref = static_cast<RealT>(speedCurve(static_cast<ScalarT>(pf)));
        const RealT err  = (ONE<RealT> - power_on_) * (omegag - wref);
        ret              = std::abs(err) <= static_cast<RealT>(1.0e-5);
        if (!ret)
        {
          Log::error() << "Wtgtrqa: initial generator speed must equal the speed reference " << wref << "\n";
          return 1;
        }
        const RealT te = this->toComponentBase(pref) / omegag;

        ret = te >= Temin_ && te <= Temax_;
        if (!ret)
        {
          Log::error() << "Wtgtrqa: initial torque is outside the limits\n";
          return 1;
        }

        const RealT xt = limiterInput(te, Temin_, Temax_) - Kpp_ * err;

        y[WREF] = wref;
        y[PF]   = pf;
        y[XT]   = xt;
        y[ERR]  = err;
        y[TE]   = te;

        pref0_set_ = this->toSystemBase(power_on_ * pf + (ONE<RealT> - power_on_) * this->toComponentBase(pref));
        if (auto port = ports_.in.template get<WtgtrqaSignalInputs::pref0>())
        {
          port.writeValue(pref0_set_);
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
      int Wtgtrqa<scalar_type, index_type>::tagDifferentiable()
      {
        const auto WREF = static_cast<size_t>(WtgtrqaInternalVariables::WREF);
        const auto PF   = static_cast<size_t>(WtgtrqaInternalVariables::PF);
        const auto XT   = static_cast<size_t>(WtgtrqaInternalVariables::XT);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[WREF] = true;
        tag_[PF]   = true;
        tag_[XT]   = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Wtgtrqa<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Wtgtrqa<scalar_type, index_type>::setSignalIndices()
      {
        const auto PELEC  = static_cast<size_t>(WtgtrqaExternalVariables::PELEC);
        const auto OMEGAG = static_cast<size_t>(WtgtrqaExternalVariables::OMEGAG);
        const auto PREF0  = static_cast<size_t>(WtgtrqaExternalVariables::PREF0);
        const auto SDIP   = static_cast<size_t>(WtgtrqaExternalVariables::SDIP);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<WtgtrqaSignalInputs::pelec>())
        {
          ws_indices_[PELEC] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<WtgtrqaSignalInputs::speedg>())
        {
          ws_indices_[OMEGAG] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<WtgtrqaSignalInputs::pref0>())
        {
          ws_indices_[PREF0] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<WtgtrqaSignalInputs::sdip>())
        {
          ws_indices_[SDIP] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Wtgtrqa<scalar_type, index_type>::evaluateResidual()
      {
        const auto PELEC  = static_cast<size_t>(WtgtrqaExternalVariables::PELEC);
        const auto OMEGAG = static_cast<size_t>(WtgtrqaExternalVariables::OMEGAG);
        const auto PREF0  = static_cast<size_t>(WtgtrqaExternalVariables::PREF0);
        const auto SDIP   = static_cast<size_t>(WtgtrqaExternalVariables::SDIP);

        auto* ws = ws_.getData();

        ws[PELEC]  = pelec_set_;
        ws[OMEGAG] = omegag_set_;
        ws[PREF0]  = pref0_set_;
        ws[SDIP]   = sdip_set_;

        if (auto port = ports_.in.template get<WtgtrqaSignalInputs::pelec>())
        {
          ws[PELEC] = port.readSignal();
        }
        if (auto port = ports_.in.template get<WtgtrqaSignalInputs::speedg>())
        {
          ws[OMEGAG] = port.readSignal();
        }
        if (auto port = ports_.in.template get<WtgtrqaSignalInputs::pref0>())
        {
          ws[PREF0] = port.readSignal();
        }
        if (auto port = ports_.in.template get<WtgtrqaSignalInputs::sdip>())
        {
          ws[SDIP] = port.readSignal();
        }

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();

        evaluateInternalResidual(y, yp, nullptr, ws, f);
        f_.setDataUpdated();

        return 0;
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Wtgtrqa<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Wtgtrqa<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto WREF = static_cast<size_t>(WtgtrqaInternalVariables::WREF);
        const auto PF   = static_cast<size_t>(WtgtrqaInternalVariables::PF);
        const auto XT   = static_cast<size_t>(WtgtrqaInternalVariables::XT);
        const auto ERR  = static_cast<size_t>(WtgtrqaInternalVariables::ERR);
        const auto TE   = static_cast<size_t>(WtgtrqaInternalVariables::TE);
        const auto PREF = static_cast<size_t>(WtgtrqaInternalVariables::PREF);

        const auto PELEC  = static_cast<size_t>(WtgtrqaExternalVariables::PELEC);
        const auto OMEGAG = static_cast<size_t>(WtgtrqaExternalVariables::OMEGAG);
        const auto PREF0  = static_cast<size_t>(WtgtrqaExternalVariables::PREF0);
        const auto SDIP   = static_cast<size_t>(WtgtrqaExternalVariables::SDIP);

        const ScalarT wref = y[WREF];
        const ScalarT pf   = y[PF];
        const ScalarT xt   = y[XT];
        const ScalarT err  = y[ERR];
        const ScalarT te   = y[TE];
        const ScalarT pref = y[PREF];

        const ScalarT wref_dot = yp[WREF];
        const ScalarT pf_dot   = yp[PF];
        const ScalarT xt_dot   = yp[XT];

        const ScalarT pelec  = this->toComponentBase(ws[PELEC]);
        const ScalarT omegag = ws[OMEGAG];
        const ScalarT pref0  = this->toComponentBase(ws[PREF0]);
        const ScalarT sdip   = ws[SDIP];

        const ScalarT wcurve = speedCurve(pf);

        f[WREF] = -wref_dot + (wcurve - wref) / Twref_;
        f[PF]   = -pf_dot + (pelec - pf) / Tp_;
        f[XT]   = -xt_dot + sdip * Math::antiwindup(xt, Kip_ * err, Temin_, Temax_);
        f[ERR]  = -err + power_on_ * (pref0 - pf) / omegag + (ONE<RealT> - power_on_) * (omegag - wref);
        f[TE]   = -te + Math::clamp(xt + Kpp_ * err, Temin_, Temax_);
        f[PREF] = -this->toComponentBase(pref) + te * omegag;

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Invert the smooth clamp on its closed range
       *
       * Used only by initialize(). A value at a limit is inverted a margin inside it.
       *
       * @param[in] value Smooth-clamp output on or between the limits.
       * @param[in] lower Lower limit.
       * @param[in] upper Upper limit.
       * @return Input whose smooth-clamp output equals @p value within the margin.
       */
      template <typename scalar_type, typename index_type>
      typename Wtgtrqa<scalar_type, index_type>::RealT Wtgtrqa<scalar_type, index_type>::limiterInput(RealT value, RealT lower, RealT upper) const
      {
        const RealT mu     = Math::MU<RealT>;
        const RealT margin = static_cast<RealT>(1.0e-12);
        const RealT above  = std::max(value - lower, margin);
        const RealT below  = std::max(upper - value, margin);
        return value + (std::log(-std::expm1(-mu * above)) - std::log(-std::expm1(-mu * below))) / mu;
      }

      /**
       * @brief Speed reference of the power lookup table
       *
       * @param[in] power Electrical power on component base.
       * @return Absolute per-unit speed reference.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Wtgtrqa<scalar_type, index_type>::speedCurve(ScalarT power) const
      {
        return Speed1_ + Math::linseg(power, P1_, P2_, Speed2_ - Speed1_)
               + Math::linseg(power, P2_, P3_, Speed3_ - Speed2_)
               + Math::linseg(power, P3_, P4_, Speed4_ - Speed3_);
      }

      /**
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Wtgtrqa<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Wtgtrqa");

        Flag_    = reader.readInteger(Params::Flag).value_or(Flag_);
        Kip_     = reader.readNonNegative(Params::Kip).value_or(Kip_);
        Kpp_     = reader.readNonNegative(Params::Kpp).value_or(Kpp_);
        Tp_      = reader.readNonNegative(Params::Tp).value_or(Tp_);
        Twref_   = reader.readNonNegative(Params::Twref).value_or(Twref_);
        Temax_   = reader.readReal(Params::Temax).value_or(Temax_);
        Temin_   = reader.readReal(Params::Temin).value_or(Temin_);
        P1_      = reader.readReal(Params::P1).value_or(P1_);
        Speed1_  = reader.readReal(Params::Speed1).value_or(Speed1_);
        P2_      = reader.readReal(Params::P2).value_or(P2_);
        Speed2_  = reader.readReal(Params::Speed2).value_or(Speed2_);
        P3_      = reader.readReal(Params::P3).value_or(P3_);
        Speed3_  = reader.readReal(Params::Speed3).value_or(Speed3_);
        P4_      = reader.readReal(Params::P4).value_or(P4_);
        Speed4_  = reader.readReal(Params::Speed4).value_or(Speed4_);
        MVABase_ = reader.readReal(Params::MVABase).value_or(MVABase_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Wtgtrqa<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pref, [this]
                      { return y_.getData()[static_cast<size_t>(WtgtrqaInternalVariables::PREF)]; });
        monitor_->set(Variable::wref, [this]
                      { return y_.getData()[static_cast<size_t>(WtgtrqaInternalVariables::WREF)]; });
        monitor_->set(Variable::te, [this]
                      { return y_.getData()[static_cast<size_t>(WtgtrqaInternalVariables::TE)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Wtgtrqa<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Wtgtrqa: Tp and Twref below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Wtgtrqa<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tp_ < TIME_CONSTANT_MINIMUM || Twref_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tp_    = std::max(Tp_, TIME_CONSTANT_MINIMUM);
        Twref_ = std::max(Twref_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(MVABase_ * static_cast<RealT>(1.0e6));

        if (Flag_ == 1)
        {
          power_on_ = ONE<RealT>;
        }
      }
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
