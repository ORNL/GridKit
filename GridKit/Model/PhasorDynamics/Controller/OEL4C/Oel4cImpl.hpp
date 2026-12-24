/**
 * @file Oel4cImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the OEL4C limiter model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/OEL4C/Oel4c.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/OEL4C/Oel4cData.hpp>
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
       * @brief Construct a OEL4C limiter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Oel4c<scalar_type, index_type>::Oel4c(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Oel4cInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Oel4c<scalar_type, index_type>::~Oel4c()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Oel4c<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Oel4c<scalar_type, index_type>::allocate()
      {
        const auto VOEL = static_cast<size_t>(Oel4cInternalVariables::VOEL);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        wb_.resize(2);
        wb_.setToZero();

        const auto signal_size = Utilities::enum_size<Oel4cExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Oel4cSignalOutputs::voel>())
        {
          port.link(&y[VOEL], &(this->getVariableIndex(static_cast<IdxT>(VOEL))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the OEL4C configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Oel4c<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Oel4c");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Qref_ > ZERO<RealT>, "Qref must be positive");
        checks.check(TDelay_ == ZERO<RealT>, "TDelay must be 0");
        checks.check(Kp_ > ZERO<RealT> || Ki_ > ZERO<RealT>, "Kp and Ki must not both be zero");
        checks.check(Vmin_ < ZERO<RealT>, "Vmin must be negative");
        checks.check(ports_.out.template get<Oel4cSignalOutputs::voel>().connected(), "voel output signal must be assigned");
        checks.check(ports_.in.template get<Oel4cSignalInputs::ir>().connected(), "ir input signal must be assigned");
        checks.check(ports_.in.template get<Oel4cSignalInputs::ii>().connected(), "ii input signal must be assigned");

        auto check_attached_signal = [&]<Oel4cSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Oel4cSignalInputs::ir>("ir");
        check_attached_signal.template operator()<Oel4cSignalInputs::ii>("ii");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the input signals
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Oel4c<scalar_type, index_type>::initialize()
      {
        const auto XI   = static_cast<size_t>(Oel4cInternalVariables::XI);
        const auto QTF  = static_cast<size_t>(Oel4cInternalVariables::QTF);
        const auto VOEL = static_cast<size_t>(Oel4cInternalVariables::VOEL);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Oel4c: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT vtr = static_cast<RealT>(Vr());
        const RealT vti = static_cast<RealT>(Vi());

        if (auto port = ports_.in.template get<Oel4cSignalInputs::ir>())
        {
          ir_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Oel4cSignalInputs::ii>())
        {
          ii_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT ir = this->toComponentBase(static_cast<RealT>(ir_set_));
        const RealT ii = this->toComponentBase(static_cast<RealT>(ii_set_));

        ret = std::isfinite(ir) && std::isfinite(ii);
        if (!ret)
        {
          Log::error() << "Oel4c: initial values must be finite\n";
          return 1;
        }

        const RealT qtf  = vti * ir - vtr * ii;
        const RealT qerr = Qref_ - qtf;

        ret = qerr > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Oel4c: initial reactive power is at or above the limit\n";
          return 1;
        }

        // Distance beyond a limit at which the sharp limiter is closed to rounding
        const RealT closed   = static_cast<RealT>(0.01);
        RealT       integral = ZERO<RealT>;
        if (Ki_ > ZERO<RealT>)
        {
          integral = closed - Kp_ * qerr;
        }
        const RealT xi   = integral;
        const RealT voel = static_cast<RealT>(sharpClamp(static_cast<ScalarT>(xi + Kp_ * qerr), Vmin_, ZERO<RealT>));

        y[XI]   = xi;
        y[QTF]  = qtf;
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
      int Oel4c<scalar_type, index_type>::tagDifferentiable()
      {
        const auto XI  = static_cast<size_t>(Oel4cInternalVariables::XI);
        const auto QTF = static_cast<size_t>(Oel4cInternalVariables::QTF);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XI]  = true;
        tag_[QTF] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Oel4c<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Oel4c<scalar_type, index_type>::setSignalIndices()
      {
        const auto IR = static_cast<size_t>(Oel4cExternalVariables::IR);
        const auto II = static_cast<size_t>(Oel4cExternalVariables::II);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Oel4cSignalInputs::ir>())
        {
          ws_indices_[IR] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Oel4cSignalInputs::ii>())
        {
          ws_indices_[II] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Oel4c<scalar_type, index_type>::evaluateResidual()
      {
        const auto IR = static_cast<size_t>(Oel4cExternalVariables::IR);
        const auto II = static_cast<size_t>(Oel4cExternalVariables::II);

        auto* ws = ws_.getData();

        ws[IR] = ir_set_;
        ws[II] = ii_set_;

        if (auto port = ports_.in.template get<Oel4cSignalInputs::ir>())
        {
          ws[IR] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Oel4cSignalInputs::ii>())
        {
          ws[II] = port.readSignal();
        }

        auto* wb = wb_.getData();
        wb[0]    = Vr();
        wb[1]    = Vi();

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();

        evaluateInternalResidual(y, yp, wb, ws, f);
        f_.setDataUpdated();

        return 0;
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Oel4c<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Oel4c<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto XI   = static_cast<size_t>(Oel4cInternalVariables::XI);
        const auto QTF  = static_cast<size_t>(Oel4cInternalVariables::QTF);
        const auto VOEL = static_cast<size_t>(Oel4cInternalVariables::VOEL);

        const auto IR = static_cast<size_t>(Oel4cExternalVariables::IR);
        const auto II = static_cast<size_t>(Oel4cExternalVariables::II);

        const ScalarT xi   = y[XI];
        const ScalarT qtf  = y[QTF];
        const ScalarT voel = y[VOEL];

        const ScalarT xi_dot  = yp[XI];
        const ScalarT qtf_dot = yp[QTF];

        const ScalarT ir = this->toComponentBase(ws[IR]);
        const ScalarT ii = this->toComponentBase(ws[II]);

        const ScalarT vtr = wb[0];
        const ScalarT vti = wb[1];

        const ScalarT qerr = Qref_ - qtf;
        const ScalarT upi  = xi + Kp_ * qerr;

        f[XI]   = -xi_dot + Ki_ * sharpAntiwindup(upi, qerr, Vmin_, ZERO<RealT>);
        f[QTF]  = -qtf_dot + (vti * ir - vtr * ii - qtf) / Tq_;
        f[VOEL] = -voel + sharpClamp(upi, Vmin_, ZERO<RealT>);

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
      __attribute__((always_inline)) inline scalar_type Oel4c<scalar_type, index_type>::sharpAntiwindup(ScalarT x, ScalarT f, RealT lower, RealT upper)
      {
        const RealT   sharp = static_cast<RealT>(15.0);
        const ScalarT xs    = sharp * x;
        const ScalarT fs    = sharp * f;
        return Math::antiwindup(xs, fs, sharp * lower, sharp * upper) / sharp;
      }

      /**
       * @brief Smooth clamp with a narrow transition
       *
       * Same rule as Math::clamp() on arguments scaled by 15.
       *
       * @param[in] x Argument.
       * @param[in] lower Lower limit.
       * @param[in] upper Upper limit.
       * @return Limited argument.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Oel4c<scalar_type, index_type>::sharpClamp(ScalarT x, RealT lower, RealT upper)
      {
        const RealT   sharp = static_cast<RealT>(15.0);
        const ScalarT xs    = sharp * x;
        return Math::clamp(xs, sharp * lower, sharp * upper) / sharp;
      }

      /**
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Oel4c<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Oel4c");

        mva_    = reader.readReal(Params::mva).value_or(mva_);
        Qref_   = reader.readReal(Params::Qref).value_or(Qref_);
        TDelay_ = reader.readNonNegative(Params::TDelay).value_or(TDelay_);
        Kp_     = reader.readNonNegative(Params::Kp).value_or(Kp_);
        Ki_     = reader.readNonNegative(Params::Ki).value_or(Ki_);
        Vmin_   = reader.readReal(Params::Vmin).value_or(Vmin_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Oel4c<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::voel, [this]
                      { return y_.getData()[static_cast<size_t>(Oel4cInternalVariables::VOEL)]; });
        monitor_->set(Variable::qt, [this]
                      { return y_.getData()[static_cast<size_t>(Oel4cInternalVariables::QTF)]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Oel4c<scalar_type, index_type>::setDerivedParameters()
      {
        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        Tq_ = static_cast<RealT>(1.0e-3);
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Oel4c<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Oel4c<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
