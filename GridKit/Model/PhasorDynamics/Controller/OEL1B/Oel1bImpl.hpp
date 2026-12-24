/**
 * @file Oel1bImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the OEL1B limiter model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/OEL1B/Oel1b.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/OEL1B/Oel1bData.hpp>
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
       * @brief Construct a OEL1B limiter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Oel1b<scalar_type, index_type>::Oel1b(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Oel1bInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Oel1b<scalar_type, index_type>::~Oel1b()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Oel1b<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Oel1b<scalar_type, index_type>::allocate()
      {
        const auto VOEL = static_cast<size_t>(Oel1bInternalVariables::VOEL);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<Oel1bExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Oel1bSignalOutputs::voel>())
        {
          port.link(&y[VOEL], &(this->getVariableIndex(static_cast<IdxT>(VOEL))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the OEL1B configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Oel1b<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Oel1b");

        checks.check(ITFpu_ > static_cast<RealT>(1.001), "ITFpu must be greater than 1");
        checks.check(IFDmax_ > ITFpu_, "IFDmax must be greater than ITFpu");
        checks.check(IFDlim_ > ZERO<RealT> && IFDlim_ < IFDmax_, "IFDlim must be positive and less than IFDmax");
        checks.check(HYST_ == ZERO<RealT>, "HYST must be 0");
        checks.check(KCD_ > ZERO<RealT> && Kramp_ > ZERO<RealT> && IFDrated_ > ZERO<RealT>, "KCD, Kramp, and IFDrated must be positive");
        checks.check(ports_.out.template get<Oel1bSignalOutputs::voel>().connected(), "voel output signal must be assigned");
        checks.check(ports_.in.template get<Oel1bSignalInputs::ifd>().connected(), "ifd input signal must be assigned");

        auto check_attached_signal = [&]<Oel1bSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Oel1bSignalInputs::ifd>("ifd");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the input signals
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Oel1b<scalar_type, index_type>::initialize()
      {
        const auto IPU  = static_cast<size_t>(Oel1bInternalVariables::IPU);
        const auto XT   = static_cast<size_t>(Oel1bInternalVariables::XT);
        const auto RT   = static_cast<size_t>(Oel1bInternalVariables::RT);
        const auto VOEL = static_cast<size_t>(Oel1bInternalVariables::VOEL);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Oel1b: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        if (auto port = ports_.in.template get<Oel1bSignalInputs::ifd>())
        {
          ifd_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT ifd = static_cast<RealT>(ifd_set_);

        ret = std::isfinite(ifd);
        if (!ret)
        {
          Log::error() << "Oel1b: initial values must be finite\n";
          return 1;
        }

        const RealT ipu = ifd / IFDrated_;

        ret = ipu < ITFpu_;
        if (!ret)
        {
          Log::error() << "Oel1b: initial field current is at or above the pickup level\n";
          return 1;
        }

        // Distance beyond a limit at which the sharp limiter is closed to rounding
        const RealT closed = static_cast<RealT>(0.01);
        const RealT rt     = Math::above(ipu, ITFpu_) - KCD_ * Math::ramp(ITFpu_ - ipu);
        const RealT xt     = -closed;
        const RealT ilim   = std::sqrt(ONE<RealT> + A_ / Math::max(xt, Tlow_));
        const RealT vinst  = Math::max(IFDmax_ + KL_ * (IFDmax_ - ipu), IFDmax_);
        const RealT vtimed = Math::max(ilim + KL_ * (ilim - ipu), IFDlim_);
        const RealT voel   = Math::min(IFDrated_ * Math::min(vinst, vtimed), Vopen_);

        y[IPU]  = ipu;
        y[XT]   = xt;
        y[RT]   = rt;
        y[VOEL] = voel;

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
      int Oel1b<scalar_type, index_type>::tagDifferentiable()
      {
        const auto IPU = static_cast<size_t>(Oel1bInternalVariables::IPU);
        const auto XT  = static_cast<size_t>(Oel1bInternalVariables::XT);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[IPU] = true;
        tag_[XT]  = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Oel1b<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Oel1b<scalar_type, index_type>::setSignalIndices()
      {
        const auto IFD = static_cast<size_t>(Oel1bExternalVariables::IFD);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Oel1bSignalInputs::ifd>())
        {
          ws_indices_[IFD] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Oel1b<scalar_type, index_type>::evaluateResidual()
      {
        const auto IFD = static_cast<size_t>(Oel1bExternalVariables::IFD);

        auto* ws = ws_.getData();

        ws[IFD] = ifd_set_;

        if (auto port = ports_.in.template get<Oel1bSignalInputs::ifd>())
        {
          ws[IFD] = port.readSignal();
        }

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();

        evaluateInternalResidual(y, yp, nullptr, ws, f);
        f_.setDataUpdated();

        return 0;
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Oel1b<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Oel1b<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto IPU  = static_cast<size_t>(Oel1bInternalVariables::IPU);
        const auto XT   = static_cast<size_t>(Oel1bInternalVariables::XT);
        const auto RT   = static_cast<size_t>(Oel1bInternalVariables::RT);
        const auto VOEL = static_cast<size_t>(Oel1bInternalVariables::VOEL);

        const auto IFD = static_cast<size_t>(Oel1bExternalVariables::IFD);

        const ScalarT ipu  = y[IPU];
        const ScalarT xt   = y[XT];
        const ScalarT rt   = y[RT];
        const ScalarT voel = y[VOEL];

        const ScalarT ipu_dot = yp[IPU];
        const ScalarT xt_dot  = yp[XT];

        const ScalarT ifd = ws[IFD];

        const ScalarT ilim   = std::sqrt(ONE<RealT> + A_ / Math::max(xt, Tlow_));
        const ScalarT vinst  = Math::max(IFDmax_ + KL_ * (IFDmax_ - ipu), IFDmax_);
        const ScalarT vtimed = Math::max(ilim + KL_ * (ilim - ipu), IFDlim_);

        f[IPU]  = -ipu_dot + (ifd / IFDrated_ - ipu) / Tm_;
        f[XT]   = -xt_dot + sharpAntiwindup(xt, rt, ZERO<RealT>, Ttop_);
        f[RT]   = -rt + Math::above(ipu, ITFpu_) - KCD_ * Math::ramp(ITFpu_ - ipu);
        f[VOEL] = -voel + Math::min(IFDrated_ * Math::min(vinst, vtimed), Vopen_);

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Smooth anti-windup derivative with a narrow transition
       *
       * Same rule as Math::antiwindup() on arguments scaled by 15.
       *
       * @param[in] x Limited state or output.
       * @param[in] f Unconstrained derivative of @p x.
       * @param[in] lower Lower limit.
       * @param[in] upper Upper limit.
       * @return Anti-windup-limited derivative.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Oel1b<scalar_type, index_type>::sharpAntiwindup(ScalarT x, ScalarT f, RealT lower, RealT upper)
      {
        const RealT   sharp = static_cast<RealT>(15.0);
        const ScalarT xs    = sharp * x;
        const ScalarT fs    = sharp * f;
        return Math::antiwindup(xs, fs, sharp * lower, sharp * upper) / sharp;
      }

      /**
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Oel1b<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Oel1b");

        ITFpu_    = reader.readReal(Params::ITFpu).value_or(ITFpu_);
        IFDmax_   = reader.readReal(Params::IFDmax).value_or(IFDmax_);
        IFDlim_   = reader.readReal(Params::IFDlim).value_or(IFDlim_);
        HYST_     = reader.readNonNegative(Params::HYST).value_or(HYST_);
        KCD_      = reader.readReal(Params::KCD).value_or(KCD_);
        Kramp_    = reader.readReal(Params::Kramp).value_or(Kramp_);
        IFDrated_ = reader.readReal(Params::IFDrated).value_or(IFDrated_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Oel1b<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::voel, [this]
                      { return y_.getData()[static_cast<size_t>(Oel1bInternalVariables::VOEL)]; });
        monitor_->set(Variable::ipu, [this]
                      { return y_.getData()[static_cast<size_t>(Oel1bInternalVariables::IPU)]; });
        monitor_->set(Variable::timer, [this]
                      { return y_.getData()[static_cast<size_t>(Oel1bInternalVariables::XT)]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Oel1b<scalar_type, index_type>::setDerivedParameters()
      {
        A_     = static_cast<RealT>(33.75);
        Tlow_  = static_cast<RealT>(0.1);
        Ttop_  = A_ / (ITFpu_ * ITFpu_ - ONE<RealT>);
        KL_    = static_cast<RealT>(10.0) * Kramp_;
        Tm_    = static_cast<RealT>(1.0e-3);
        Vopen_ = static_cast<RealT>(100.0);
      }
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
