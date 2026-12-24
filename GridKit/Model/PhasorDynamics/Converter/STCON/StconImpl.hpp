/**
 * @file StconImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the STCON converter model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/STCON/Stcon.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/STCON/StconData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Construct a STCON converter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Stcon<scalar_type, index_type>::Stcon(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<StconInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Stcon<scalar_type, index_type>::~Stcon()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Stcon<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Stcon<scalar_type, index_type>::allocate()
      {
        const auto IR  = static_cast<size_t>(StconInternalVariables::IR);
        const auto II  = static_cast<size_t>(StconInternalVariables::II);
        const auto QBR = static_cast<size_t>(StconInternalVariables::QBR);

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
        h_.resize(2);
        h_.setToZero();

        const auto signal_size = Utilities::enum_size<StconExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<StconSignalOutputs::ir>())
        {
          port.link(&y[IR], &(this->getVariableIndex(static_cast<IdxT>(IR))));
        }
        if (auto port = ports_.out.template get<StconSignalOutputs::ii>())
        {
          port.link(&y[II], &(this->getVariableIndex(static_cast<IdxT>(II))));
        }
        if (auto port = ports_.out.template get<StconSignalOutputs::qbranch>())
        {
          port.link(&y[QBR], &(this->getVariableIndex(static_cast<IdxT>(QBR))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the STCON configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Stcon<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Stcon");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Ki_ > ZERO<RealT>, "Ki must be positive");
        checks.check(Kil_ > ZERO<RealT>, "Kil must be positive");
        checks.check(Xt_ > ZERO<RealT>, "Xt must be positive");
        checks.check(Vmin_ < Vmax_, "Vmin must be less than Vmax");
        checks.check(Imax_ > Imxeps_, "Imax must be greater than Imxeps");

        auto check_attached_signal = [&]<StconSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<StconSignalInputs::vref>("vref");
        check_attached_signal.template operator()<StconSignalInputs::vs>("vs");
        check_attached_signal.template operator()<StconSignalInputs::qref>("qref");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the terminal current
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Stcon<scalar_type, index_type>::initialize()
      {
        const auto X1    = static_cast<size_t>(StconInternalVariables::X1);
        const auto X2    = static_cast<size_t>(StconInternalVariables::X2);
        const auto UMAX  = static_cast<size_t>(StconInternalVariables::UMAX);
        const auto UMIN  = static_cast<size_t>(StconInternalVariables::UMIN);
        const auto ISENS = static_cast<size_t>(StconInternalVariables::ISENS);
        const auto X6    = static_cast<size_t>(StconInternalVariables::X6);
        const auto VINT  = static_cast<size_t>(StconInternalVariables::VINT);
        const auto IQ    = static_cast<size_t>(StconInternalVariables::IQ);
        const auto IR    = static_cast<size_t>(StconInternalVariables::IR);
        const auto II    = static_cast<size_t>(StconInternalVariables::II);
        const auto QBR   = static_cast<size_t>(StconInternalVariables::QBR);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Stcon: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT vr = static_cast<RealT>(Vr());
        const RealT vi = static_cast<RealT>(Vi());
        const RealT ec = std::sqrt(vr * vr + vi * vi);
        const RealT ir = ir_;
        const RealT ii = ii_;

        if (auto port = ports_.in.template get<StconSignalInputs::vs>())
        {
          vs_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT vs = static_cast<RealT>(vs_set_);

        ret = std::isfinite(vr) && std::isfinite(vi) && std::isfinite(ir) && std::isfinite(ii) && std::isfinite(vs);
        if (!ret)
        {
          Log::error() << "Stcon: initial values must be finite\n";
          return 1;
        }

        ret = ec > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Stcon: initial bus voltage must be nonzero\n";
          return 1;
        }

        ret = std::abs(this->toComponentBase(vr * ir + vi * ii)) <= Ptol_;
        if (!ret)
        {
          Log::error() << "Stcon: initial active power must be zero\n";
          return 1;
        }

        const RealT qbr   = vi * ir - vr * ii;
        const RealT iq    = this->toComponentBase(qbr / ec);
        const RealT vint  = ec + Xt_ * iq;
        const RealT isens = Math::ramp(iq) + Math::ramp(-iq);

        ret = isens < Imax_ - Imxeps_ && ec > vthresh_;
        if (!ret)
        {
          Log::error() << "Stcon: initial current must be below Imax - Imxeps and the voltage above vthresh\n";
          return 1;
        }

        const RealT cap  = Math::above(iq, ZERO<RealT>);
        const RealT over = Kil_ * Math::above(isens, Imax_) * (isens - Imax_);
        const RealT rel  = Kil_ * Math::below(isens, Imax_ - Imxeps_) * Math::above(ec, vthresh_);
        const RealT umax = Vmax_ - cap * over / (cap * rel + (ONE<RealT> - cap) * Kil_);
        const RealT umin = Vmin_ + (ONE<RealT> - cap) * over / ((ONE<RealT> - cap) * rel + cap * Kil_);

        ret = vint > umin && vint < umax;
        if (!ret)
        {
          Log::error() << "Stcon: initial inverter voltage is outside Vmin and Vmax\n";
          return 1;
        }

        const RealT x1 = ec + R_ * iq;
        const RealT x2 = inverseClamp(vint, umin, umax);
        const RealT x6 = ZERO<RealT>;

        y[X1]    = x1;
        y[X2]    = x2;
        y[UMAX]  = umax;
        y[UMIN]  = umin;
        y[ISENS] = isens;
        y[X6]    = x6;
        y[VINT]  = vint;
        y[IQ]    = iq;
        y[IR]    = ir;
        y[II]    = ii;
        y[QBR]   = qbr;

        vref_set_ = x1 - vs;
        if (auto port = ports_.in.template get<StconSignalInputs::vref>())
        {
          port.writeValue(vref_set_);
        }
        qref_set_ = this->toSystemBase(this->toComponentBase(qbr));
        if (auto port = ports_.in.template get<StconSignalInputs::qref>())
        {
          port.writeValue(qref_set_);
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
      int Stcon<scalar_type, index_type>::tagDifferentiable()
      {
        const auto X1    = static_cast<size_t>(StconInternalVariables::X1);
        const auto X2    = static_cast<size_t>(StconInternalVariables::X2);
        const auto UMAX  = static_cast<size_t>(StconInternalVariables::UMAX);
        const auto UMIN  = static_cast<size_t>(StconInternalVariables::UMIN);
        const auto ISENS = static_cast<size_t>(StconInternalVariables::ISENS);
        const auto X6    = static_cast<size_t>(StconInternalVariables::X6);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[X1]    = true;
        tag_[X2]    = true;
        tag_[UMAX]  = true;
        tag_[UMIN]  = true;
        tag_[ISENS] = true;
        tag_[X6]    = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Stcon<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Stcon<scalar_type, index_type>::setSignalIndices()
      {
        const auto VREF = static_cast<size_t>(StconExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(StconExternalVariables::VS);
        const auto QREF = static_cast<size_t>(StconExternalVariables::QREF);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<StconSignalInputs::vref>())
        {
          ws_indices_[VREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<StconSignalInputs::vs>())
        {
          ws_indices_[VS] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<StconSignalInputs::qref>())
        {
          ws_indices_[QREF] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Stcon<scalar_type, index_type>::evaluateResidual()
      {
        const auto VREF = static_cast<size_t>(StconExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(StconExternalVariables::VS);
        const auto QREF = static_cast<size_t>(StconExternalVariables::QREF);

        auto* ws = ws_.getData();

        ws[VREF] = vref_set_;
        ws[VS]   = vs_set_;
        ws[QREF] = qref_set_;

        if (auto port = ports_.in.template get<StconSignalInputs::vref>())
        {
          ws[VREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<StconSignalInputs::vs>())
        {
          ws[VS] = port.readSignal();
        }
        if (auto port = ports_.in.template get<StconSignalInputs::qref>())
        {
          ws[QREF] = port.readSignal();
        }

        auto* wb = wb_.getData();
        wb[0]    = Vr();
        wb[1]    = Vi();

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();

        evaluateInternalResidual(y, yp, wb, ws, f);
        f_.setDataUpdated();

        auto* h = h_.getData();
        evaluateBusResidual(y, yp, wb, h);
        Ir() += h[0];
        Ii() += h[1];
        if (auto bus = bus_ports_.template get<ModelDataT::Buses::bus>(); bus->size() > 0)
        {
          bus->getResidual().setDataUpdated();
        }

        return 0;
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Stcon<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Stcon<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto X1    = static_cast<size_t>(StconInternalVariables::X1);
        const auto X2    = static_cast<size_t>(StconInternalVariables::X2);
        const auto UMAX  = static_cast<size_t>(StconInternalVariables::UMAX);
        const auto UMIN  = static_cast<size_t>(StconInternalVariables::UMIN);
        const auto ISENS = static_cast<size_t>(StconInternalVariables::ISENS);
        const auto X6    = static_cast<size_t>(StconInternalVariables::X6);
        const auto VINT  = static_cast<size_t>(StconInternalVariables::VINT);
        const auto IQ    = static_cast<size_t>(StconInternalVariables::IQ);
        const auto IR    = static_cast<size_t>(StconInternalVariables::IR);
        const auto II    = static_cast<size_t>(StconInternalVariables::II);
        const auto QBR   = static_cast<size_t>(StconInternalVariables::QBR);

        const auto VREF = static_cast<size_t>(StconExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(StconExternalVariables::VS);
        const auto QREF = static_cast<size_t>(StconExternalVariables::QREF);

        const ScalarT x1    = y[X1];
        const ScalarT x2    = y[X2];
        const ScalarT umax  = y[UMAX];
        const ScalarT umin  = y[UMIN];
        const ScalarT isens = y[ISENS];
        const ScalarT x6    = y[X6];
        const ScalarT vint  = y[VINT];
        const ScalarT iq    = y[IQ];
        const ScalarT ir    = y[IR];
        const ScalarT ii    = y[II];
        const ScalarT qbr   = y[QBR];

        const ScalarT x1_dot    = yp[X1];
        const ScalarT x2_dot    = yp[X2];
        const ScalarT umax_dot  = yp[UMAX];
        const ScalarT umin_dot  = yp[UMIN];
        const ScalarT isens_dot = yp[ISENS];
        const ScalarT x6_dot    = yp[X6];

        const ScalarT vref = ws[VREF];
        const ScalarT vs   = ws[VS];
        const ScalarT qref = this->toComponentBase(ws[QREF]);

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);
        const ScalarT vr = wb[0];
        const ScalarT vi = wb[1];

        const ScalarT verr = vref + vs + x6 - x1;
        const ScalarT cap  = Math::above(iq, ZERO<RealT>);
        const ScalarT over = Kil_ * Math::above(isens, Imax_) * (isens - Imax_);
        const ScalarT rel  = Kil_ * Math::below(isens, Imax_ - Imxeps_) * Math::above(ec, vthresh_);

        f[X1]    = -x1_dot + (ec + R_ * iq - x1) / Tf_;
        f[X2]    = -x2_dot + Math::antiwindup(x2, Ki_ * verr, Vmin_, Vmax_);
        f[UMAX]  = -umax_dot + cap * (rel * (Vmax_ - umax) - over) + (ONE<RealT> - cap) * Kil_ * (Vmax_ - umax);
        f[UMIN]  = -umin_dot + (ONE<RealT> - cap) * (rel * (Vmin_ - umin) + over) + cap * Kil_ * (Vmin_ - umin);
        f[ISENS] = -isens_dot + (Math::ramp(iq) + Math::ramp(-iq) - isens) / Tf_;
        f[X6]    = -x6_dot + Kqi_ * (qref - this->toComponentBase(qbr));
        f[VINT]  = -vint + clampMoving(Kp_ * verr + x2, umin, umax);
        f[IQ]    = -iq + (vint - ec) / Xt_;
        f[IR]    = -this->toComponentBase(ec * ir) + vi * iq;
        f[II]    = -this->toComponentBase(ec * ii) - vr * iq;
        f[QBR]   = -qbr + vi * ir - vr * ii;

        return 0;
      }

      /**
       * @brief Evaluate the terminal-current contribution to the bus
       *
       * @param[in] y Internal variables.
       * @param[in] yp Internal derivatives.
       * @param[in] wb Terminal-bus voltage components.
       * @param[out] h Bus-current contributions on system base.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Stcon<scalar_type, index_type>::evaluateBusResidual(
          const ScalarT*                  y,
          [[maybe_unused]] const ScalarT* yp,
          [[maybe_unused]] const ScalarT* wb,
          ScalarT*                        h)
      {
        const auto IR = static_cast<size_t>(StconInternalVariables::IR);
        const auto II = static_cast<size_t>(StconInternalVariables::II);

        h[0] = y[IR];
        h[1] = y[II];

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
      typename Stcon<scalar_type, index_type>::RealT Stcon<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
      {
        const RealT mu = Math::MU<RealT>;
        return value + (std::log(-std::expm1(-mu * (value - lower))) - std::log(-std::expm1(-mu * (upper - value)))) / mu;
      }

      /**
       * @brief Smooth clamp between moving limits
       *
       * Math::clamp asserts the order of the limits, which solver iterates can violate.
       *
       * @param[in] x Argument.
       * @param[in] lower Lower limit.
       * @param[in] upper Upper limit.
       * @return Limited argument.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Stcon<scalar_type, index_type>::clampMoving(ScalarT x, ScalarT lower, ScalarT upper)
      {
        return lower + Math::ramp(x - lower) - Math::ramp(x - upper);
      }

      /**
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Stcon<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Stcon");
        const Model::ParameterReader    reader(data, "Stcon");

        ir_      = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_      = initial_values.readReal(InitialValue::ii).value_or(ii_);
        mva_     = reader.readReal(Params::mva).value_or(mva_);
        R_       = reader.readNonNegative(Params::R).value_or(R_);
        Tf_      = reader.readNonNegative(Params::Tf).value_or(Tf_);
        Kp_      = reader.readNonNegative(Params::Kp).value_or(Kp_);
        Ki_      = reader.readReal(Params::Ki).value_or(Ki_);
        Xt_      = reader.readReal(Params::Xt).value_or(Xt_);
        Vmin_    = reader.readReal(Params::Vmin).value_or(Vmin_);
        Vmax_    = reader.readReal(Params::Vmax).value_or(Vmax_);
        Kil_     = reader.readReal(Params::Kil).value_or(Kil_);
        Imax_    = reader.readReal(Params::Imax).value_or(Imax_);
        Kqi_     = reader.readNonNegative(Params::Kqi).value_or(Kqi_);
        Imxeps_  = reader.readNonNegative(Params::Imxeps).value_or(Imxeps_);
        vthresh_ = reader.readReal(Params::vthresh).value_or(vthresh_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Stcon<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::ir, [this]
                      { return y_.getData()[static_cast<size_t>(StconInternalVariables::IR)]; });
        monitor_->set(Variable::ii, [this]
                      { return y_.getData()[static_cast<size_t>(StconInternalVariables::II)]; });
        monitor_->set(Variable::p, [this]
                      { return Vr() * y_.getData()[static_cast<size_t>(StconInternalVariables::IR)] + Vi() * y_.getData()[static_cast<size_t>(StconInternalVariables::II)]; });
        monitor_->set(Variable::q, [this]
                      { return y_.getData()[static_cast<size_t>(StconInternalVariables::QBR)]; });
        monitor_->set(Variable::vint, [this]
                      { return y_.getData()[static_cast<size_t>(StconInternalVariables::VINT)]; });
        monitor_->set(Variable::iq, [this]
                      { return y_.getData()[static_cast<size_t>(StconInternalVariables::IQ)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Stcon<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Stcon: Tf below " << TIME_CONSTANT_MINIMUM << " s is raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Stcon<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tf_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tf_ = std::max(Tf_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        Ptol_ = static_cast<RealT>(1.0e-6);
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Stcon<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Stcon<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Stcon<scalar_type, index_type>::Ir()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Ir();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Stcon<scalar_type, index_type>::Ii()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Ii();
      }
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
