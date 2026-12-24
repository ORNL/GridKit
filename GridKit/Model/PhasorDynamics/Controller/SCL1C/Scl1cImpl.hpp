/**
 * @file Scl1cImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the SCL1C limiter model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/SCL1C/Scl1c.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/SCL1C/Scl1cData.hpp>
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
       * @brief Construct a SCL1C limiter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Scl1c<scalar_type, index_type>::Scl1c(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Scl1cInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Scl1c<scalar_type, index_type>::~Scl1c()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Scl1c<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Scl1c<scalar_type, index_type>::allocate()
      {
        const auto VSCL = static_cast<size_t>(Scl1cInternalVariables::VSCL);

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

        const auto signal_size = Utilities::enum_size<Scl1cExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Scl1cSignalOutputs::vscl>())
        {
          port.link(&y[VSCL], &(this->getVariableIndex(static_cast<IdxT>(VSCL))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the SCL1C configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Scl1c<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Scl1c");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(SW1_ == static_cast<IdxT>(1) || SW1_ == static_cast<IdxT>(2), "SW1 must be 1 or 2");
        checks.check(SW1_ == static_cast<IdxT>(1) || SW2_ != static_cast<IdxT>(0) || TDSCL_ == ZERO<RealT>, "TDSCL must be 0 when SW1 is 2 and SW2 is 0");
        checks.check(ISCLim_ > ZERO<RealT> && K_ > ZERO<RealT>, "ISCLim and K must be positive");
        checks.check(KPoex_ + KIoex_ > ZERO<RealT> && KPuex_ + KIuex_ > ZERO<RealT>, "Each branch must have a positive gain");
        checks.check(VSCLmin_ <= ZERO<RealT> && VSCLmax_ > ZERO<RealT>, "VSCLmin must be at most 0 and VSCLmax must be positive");
        checks.check(ports_.out.template get<Scl1cSignalOutputs::vscl>().connected(), "vscl output signal must be assigned");
        checks.check(ports_.in.template get<Scl1cSignalInputs::ir>().connected(), "ir input signal must be assigned");
        checks.check(ports_.in.template get<Scl1cSignalInputs::ii>().connected(), "ii input signal must be assigned");

        auto check_attached_signal = [&]<Scl1cSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Scl1cSignalInputs::ir>("ir");
        check_attached_signal.template operator()<Scl1cSignalInputs::ii>("ii");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the input signals
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Scl1c<scalar_type, index_type>::initialize()
      {
        const auto IQ    = static_cast<size_t>(Scl1cInternalVariables::IQ);
        const auto IT    = static_cast<size_t>(Scl1cInternalVariables::IT);
        const auto ITINV = static_cast<size_t>(Scl1cInternalVariables::ITINV);
        const auto XOEX  = static_cast<size_t>(Scl1cInternalVariables::XOEX);
        const auto XUEX  = static_cast<size_t>(Scl1cInternalVariables::XUEX);
        const auto QTF   = static_cast<size_t>(Scl1cInternalVariables::QTF);
        const auto EOEX  = static_cast<size_t>(Scl1cInternalVariables::EOEX);
        const auto EUEX  = static_cast<size_t>(Scl1cInternalVariables::EUEX);
        const auto VOEX  = static_cast<size_t>(Scl1cInternalVariables::VOEX);
        const auto VUEX  = static_cast<size_t>(Scl1cInternalVariables::VUEX);
        const auto VSCL  = static_cast<size_t>(Scl1cInternalVariables::VSCL);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Scl1c: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT vtr = static_cast<RealT>(Vr());
        const RealT vti = static_cast<RealT>(Vi());
        const RealT ec  = std::sqrt(vtr * vtr + vti * vti);

        if (auto port = ports_.in.template get<Scl1cSignalInputs::ir>())
        {
          ir_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Scl1cSignalInputs::ii>())
        {
          ii_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT ir = this->toComponentBase(static_cast<RealT>(ir_set_));
        const RealT ii = this->toComponentBase(static_cast<RealT>(ii_set_));

        ret = std::isfinite(ec) && std::isfinite(ir) && std::isfinite(ii);
        if (!ret)
        {
          Log::error() << "Scl1c: initial values must be finite\n";
          return 1;
        }

        ret = ec > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Scl1c: initial bus voltage must be nonzero\n";
          return 1;
        }

        const RealT iq      = (vti * ir - vtr * ii) / ec;
        const RealT it      = std::sqrt(ir * ir + ii * ii + Imin_ * Imin_);
        const RealT itinv   = it;
        const RealT qtf     = vti * ir - vtr * ii;
        const RealT iqk     = static_cast<RealT>(signedPower(static_cast<ScalarT>(iq)));
        const RealT iserr   = static_cast<RealT>(signedPower(static_cast<ScalarT>(it))) - ISCLim_;
        const RealT act     = Math::above((ONE<RealT> - inv_on_) * iserr + inv_on_ * (itinv - ISCLim_), ZERO<RealT>);
        // Distance beyond a limit at which the sharp limiter is closed to rounding
        const RealT closed  = static_cast<RealT>(0.01);
        // Remainder of a smooth comparison that counts as zero
        const RealT residue = static_cast<RealT>(1.0e-5);
        const RealT eoex    = (ONE<RealT> - q_on_) * Math::min(iqk - IQmin_, iserr) + q_on_ * act * iserr * Math::above(qtf, VSCLdb_);
        const RealT euex    = (ONE<RealT> - q_on_) * Math::min(-iqk - IQmin_, iserr) + q_on_ * act * iserr * Math::above(-qtf, VSCLdb_);

        ret = KIoex_ == ZERO<RealT> || eoex <= residue;
        if (!ret)
        {
          Log::error() << "Scl1c: initial current is beyond the overexcited limit\n";
          return 1;
        }

        RealT integraloex = ZERO<RealT>;
        if (KIoex_ > ZERO<RealT> && (q_on_ == ZERO<RealT> || eoex < -residue))
        {
          integraloex = VSCLmin_ - closed - KPoex_ * eoex;
        }
        const RealT xoex = integraloex;
        const RealT voex = static_cast<RealT>(sharpClamp(static_cast<ScalarT>(KPoex_ * eoex + xoex), ZERO<RealT>, VSCLmax_));

        ret = KIuex_ == ZERO<RealT> || euex <= residue;
        if (!ret)
        {
          Log::error() << "Scl1c: initial current is beyond the underexcited limit\n";
          return 1;
        }

        RealT integraluex = ZERO<RealT>;
        if (KIuex_ > ZERO<RealT> && (q_on_ == ZERO<RealT> || euex < -residue))
        {
          integraluex = VSCLmin_ - closed - KPuex_ * euex;
        }
        const RealT xuex = integraluex;
        const RealT vuex = static_cast<RealT>(sharpClamp(static_cast<ScalarT>(KPuex_ * euex + xuex), ZERO<RealT>, VSCLmax_));
        const RealT vscl = vuex - voex;

        y[IQ]    = iq;
        y[IT]    = it;
        y[ITINV] = itinv;
        y[XOEX]  = xoex;
        y[XUEX]  = xuex;
        y[QTF]   = qtf;
        y[EOEX]  = eoex;
        y[EUEX]  = euex;
        y[VOEX]  = voex;
        y[VUEX]  = vuex;
        y[VSCL]  = vscl;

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
      int Scl1c<scalar_type, index_type>::tagDifferentiable()
      {
        const auto IQ    = static_cast<size_t>(Scl1cInternalVariables::IQ);
        const auto IT    = static_cast<size_t>(Scl1cInternalVariables::IT);
        const auto ITINV = static_cast<size_t>(Scl1cInternalVariables::ITINV);
        const auto XOEX  = static_cast<size_t>(Scl1cInternalVariables::XOEX);
        const auto XUEX  = static_cast<size_t>(Scl1cInternalVariables::XUEX);
        const auto QTF   = static_cast<size_t>(Scl1cInternalVariables::QTF);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[IQ]    = true;
        tag_[IT]    = true;
        tag_[ITINV] = true;
        tag_[XOEX]  = true;
        tag_[XUEX]  = true;
        tag_[QTF]   = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Scl1c<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Scl1c<scalar_type, index_type>::setSignalIndices()
      {
        const auto IR = static_cast<size_t>(Scl1cExternalVariables::IR);
        const auto II = static_cast<size_t>(Scl1cExternalVariables::II);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Scl1cSignalInputs::ir>())
        {
          ws_indices_[IR] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Scl1cSignalInputs::ii>())
        {
          ws_indices_[II] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Scl1c<scalar_type, index_type>::evaluateResidual()
      {
        const auto IR = static_cast<size_t>(Scl1cExternalVariables::IR);
        const auto II = static_cast<size_t>(Scl1cExternalVariables::II);

        auto* ws = ws_.getData();

        ws[IR] = ir_set_;
        ws[II] = ii_set_;

        if (auto port = ports_.in.template get<Scl1cSignalInputs::ir>())
        {
          ws[IR] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Scl1cSignalInputs::ii>())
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
      const Model::VariableMonitorBase* Scl1c<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Scl1c<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto IQ    = static_cast<size_t>(Scl1cInternalVariables::IQ);
        const auto IT    = static_cast<size_t>(Scl1cInternalVariables::IT);
        const auto ITINV = static_cast<size_t>(Scl1cInternalVariables::ITINV);
        const auto XOEX  = static_cast<size_t>(Scl1cInternalVariables::XOEX);
        const auto XUEX  = static_cast<size_t>(Scl1cInternalVariables::XUEX);
        const auto QTF   = static_cast<size_t>(Scl1cInternalVariables::QTF);
        const auto EOEX  = static_cast<size_t>(Scl1cInternalVariables::EOEX);
        const auto EUEX  = static_cast<size_t>(Scl1cInternalVariables::EUEX);
        const auto VOEX  = static_cast<size_t>(Scl1cInternalVariables::VOEX);
        const auto VUEX  = static_cast<size_t>(Scl1cInternalVariables::VUEX);
        const auto VSCL  = static_cast<size_t>(Scl1cInternalVariables::VSCL);

        const auto IR = static_cast<size_t>(Scl1cExternalVariables::IR);
        const auto II = static_cast<size_t>(Scl1cExternalVariables::II);

        const ScalarT iq    = y[IQ];
        const ScalarT it    = y[IT];
        const ScalarT itinv = y[ITINV];
        const ScalarT xoex  = y[XOEX];
        const ScalarT xuex  = y[XUEX];
        const ScalarT qtf   = y[QTF];
        const ScalarT eoex  = y[EOEX];
        const ScalarT euex  = y[EUEX];
        const ScalarT voex  = y[VOEX];
        const ScalarT vuex  = y[VUEX];
        const ScalarT vscl  = y[VSCL];

        const ScalarT iq_dot    = yp[IQ];
        const ScalarT it_dot    = yp[IT];
        const ScalarT itinv_dot = yp[ITINV];
        const ScalarT xoex_dot  = yp[XOEX];
        const ScalarT xuex_dot  = yp[XUEX];
        const ScalarT qtf_dot   = yp[QTF];

        const ScalarT ir = this->toComponentBase(ws[IR]);
        const ScalarT ii = this->toComponentBase(ws[II]);

        const ScalarT ec  = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);
        const ScalarT vtr = wb[0];
        const ScalarT vti = wb[1];

        const ScalarT iqk   = signedPower(iq);
        const ScalarT iserr = signedPower(it) - ISCLim_;
        const ScalarT act   = Math::above((ONE<RealT> - inv_on_) * iserr + inv_on_ * (itinv - ISCLim_), ZERO<RealT>);
        const ScalarT uoex  = KPoex_ * eoex + xoex;
        const ScalarT uuex  = KPuex_ * euex + xuex;

        f[IQ]    = -iq_dot + ((vti * ir - vtr * ii) / ec - iq) / TQSL_;
        f[IT]    = -it_dot + (std::sqrt(ir * ir + ii * ii + Imin_ * Imin_) - it) / TIT_;
        f[ITINV] = -itinv_dot + (std::sqrt(ir * ir + ii * ii + Imin_ * Imin_) - itinv) / TINV_;
        f[XOEX]  = -xoex_dot + KIoex_ * sharpAntiwindup(uoex, eoex, VSCLmin_, VSCLmax_);
        f[XUEX]  = -xuex_dot + KIuex_ * sharpAntiwindup(uuex, euex, VSCLmin_, VSCLmax_);
        f[QTF]   = -qtf_dot + (vti * ir - vtr * ii - qtf) / Tq_;
        f[EOEX]  = -eoex + (ONE<RealT> - q_on_) * Math::min(iqk - IQmin_, iserr) + q_on_ * act * iserr * Math::above(qtf, VSCLdb_);
        f[EUEX]  = -euex + (ONE<RealT> - q_on_) * Math::min(-iqk - IQmin_, iserr) + q_on_ * act * iserr * Math::above(-qtf, VSCLdb_);
        f[VOEX]  = -voex + sharpClamp(uoex, ZERO<RealT>, VSCLmax_);
        f[VUEX]  = -vuex + sharpClamp(uuex, ZERO<RealT>, VSCLmax_);
        f[VSCL]  = -vscl + vuex - voex;

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Raise a current to the exponent K and keep its sign
       *
       * @param[in] u Current.
       * @return Current to the power K with the sign of the current.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Scl1c<scalar_type, index_type>::signedPower(ScalarT u) const
      {
        const ScalarT magnitude = std::sqrt(u * u + Imin_ * Imin_);
        return u * std::exp((K_ - ONE<RealT>) *std::log(magnitude));
      }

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
      __attribute__((always_inline)) inline scalar_type Scl1c<scalar_type, index_type>::sharpAntiwindup(ScalarT x, ScalarT f, RealT lower, RealT upper)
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
      __attribute__((always_inline)) inline scalar_type Scl1c<scalar_type, index_type>::sharpClamp(ScalarT x, RealT lower, RealT upper)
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
      void Scl1c<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Scl1c");

        mva_     = reader.readReal(Params::mva).value_or(mva_);
        ISCLim_  = reader.readReal(Params::ISCLim).value_or(ISCLim_);
        TIT_     = reader.readNonNegative(Params::TIT).value_or(TIT_);
        K_       = reader.readReal(Params::K).value_or(K_);
        TQSL_    = reader.readNonNegative(Params::TQSL).value_or(TQSL_);
        IQmin_   = reader.readNonNegative(Params::IQmin).value_or(IQmin_);
        VSCLdb_  = reader.readNonNegative(Params::VSCLdb).value_or(VSCLdb_);
        TINV_    = reader.readNonNegative(Params::TINV).value_or(TINV_);
        TDSCL_   = reader.readNonNegative(Params::TDSCL).value_or(TDSCL_);
        SW1_     = reader.readInteger(Params::SW1).value_or(SW1_);
        SW2_     = reader.readInteger(Params::SW2).value_or(SW2_);
        KPoex_   = reader.readNonNegative(Params::KPoex).value_or(KPoex_);
        KIoex_   = reader.readNonNegative(Params::KIoex).value_or(KIoex_);
        KPuex_   = reader.readNonNegative(Params::KPuex).value_or(KPuex_);
        KIuex_   = reader.readNonNegative(Params::KIuex).value_or(KIuex_);
        VSCLmax_ = reader.readReal(Params::VSCLmax).value_or(VSCLmax_);
        VSCLmin_ = reader.readReal(Params::VSCLmin).value_or(VSCLmin_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Scl1c<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::vscl, [this]
                      { return y_.getData()[static_cast<size_t>(Scl1cInternalVariables::VSCL)]; });
        monitor_->set(Variable::voex, [this]
                      { return y_.getData()[static_cast<size_t>(Scl1cInternalVariables::VOEX)]; });
        monitor_->set(Variable::vuex, [this]
                      { return y_.getData()[static_cast<size_t>(Scl1cInternalVariables::VUEX)]; });
        monitor_->set(Variable::it, [this]
                      { return y_.getData()[static_cast<size_t>(Scl1cInternalVariables::IT)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Scl1c<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Scl1c: TIT, TQSL, and TINV below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Scl1c<scalar_type, index_type>::setDerivedParameters()
      {
        if (TIT_ < TIME_CONSTANT_MINIMUM || TQSL_ < TIME_CONSTANT_MINIMUM || TINV_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        TIT_  = std::max(TIT_, TIME_CONSTANT_MINIMUM);
        TQSL_ = std::max(TQSL_, TIME_CONSTANT_MINIMUM);
        TINV_ = std::max(TINV_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        if (SW1_ == static_cast<IdxT>(2))
        {
          q_on_ = ONE<RealT>;
        }
        if (SW2_ != static_cast<IdxT>(0))
        {
          inv_on_ = ONE<RealT>;
        }
        Imin_ = static_cast<RealT>(1.0e-3);
        Tq_   = static_cast<RealT>(1.0e-3);
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Scl1c<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Scl1c<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
