/**
 * @file Regfma1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the REGFMA1 converter model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>
#include <numbers>
#include <numeric>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/REGFMA1/Regfma1.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/REGFMA1/Regfma1Data.hpp>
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
       * @brief Construct a REGFMA1 converter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Regfma1<scalar_type, index_type>::Regfma1(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Regfma1InternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Regfma1<scalar_type, index_type>::~Regfma1()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Regfma1<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Regfma1<scalar_type, index_type>::allocate()
      {
        const auto OMEGA = static_cast<size_t>(Regfma1InternalVariables::OMEGA);
        const auto IR    = static_cast<size_t>(Regfma1InternalVariables::IR);
        const auto II    = static_cast<size_t>(Regfma1InternalVariables::II);
        const auto PBR   = static_cast<size_t>(Regfma1InternalVariables::PBR);
        const auto QBR   = static_cast<size_t>(Regfma1InternalVariables::QBR);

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

        const auto signal_size = Utilities::enum_size<Regfma1ExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Regfma1SignalOutputs::speed>())
        {
          port.link(&y[OMEGA], &(this->getVariableIndex(static_cast<IdxT>(OMEGA))));
        }
        if (auto port = ports_.out.template get<Regfma1SignalOutputs::ir>())
        {
          port.link(&y[IR], &(this->getVariableIndex(static_cast<IdxT>(IR))));
        }
        if (auto port = ports_.out.template get<Regfma1SignalOutputs::ii>())
        {
          port.link(&y[II], &(this->getVariableIndex(static_cast<IdxT>(II))));
        }
        if (auto port = ports_.out.template get<Regfma1SignalOutputs::pbranch>())
        {
          port.link(&y[PBR], &(this->getVariableIndex(static_cast<IdxT>(PBR))));
        }
        if (auto port = ports_.out.template get<Regfma1SignalOutputs::qbranch>())
        {
          port.link(&y[QBR], &(this->getVariableIndex(static_cast<IdxT>(QBR))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the REGFMA1 configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Regfma1<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Regfma1");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Xe_ >= static_cast<RealT>(1.0e-4), "Xe must be at least 1e-4");
        checks.check(Emin_ < Emax_, "Emin must be less than Emax");
        checks.check(Pmin_ < Pmax_, "Pmin must be less than Pmax");
        checks.check(Qmin_ < Qmax_, "Qmin must be less than Qmax");
        checks.check(Mp_ > ZERO<RealT>, "Mp must be positive");
        checks.check(Kiv_ > ZERO<RealT>, "Kiv must be positive");

        auto check_attached_signal = [&]<Regfma1SignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Regfma1SignalInputs::pref>("pref");
        check_attached_signal.template operator()<Regfma1SignalInputs::vref>("vref");
        check_attached_signal.template operator()<Regfma1SignalInputs::qref>("qref");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the terminal current
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Regfma1<scalar_type, index_type>::initialize()
      {
        const auto DELTA = static_cast<size_t>(Regfma1InternalVariables::DELTA);
        const auto XE    = static_cast<size_t>(Regfma1InternalVariables::XE);
        const auto PM    = static_cast<size_t>(Regfma1InternalVariables::PM);
        const auto QM    = static_cast<size_t>(Regfma1InternalVariables::QM);
        const auto VM    = static_cast<size_t>(Regfma1InternalVariables::VM);
        const auto XPMAX = static_cast<size_t>(Regfma1InternalVariables::XPMAX);
        const auto XPMIN = static_cast<size_t>(Regfma1InternalVariables::XPMIN);
        const auto XQMAX = static_cast<size_t>(Regfma1InternalVariables::XQMAX);
        const auto XQMIN = static_cast<size_t>(Regfma1InternalVariables::XQMIN);
        const auto OMEGA = static_cast<size_t>(Regfma1InternalVariables::OMEGA);
        const auto E     = static_cast<size_t>(Regfma1InternalVariables::E);
        const auto IR    = static_cast<size_t>(Regfma1InternalVariables::IR);
        const auto II    = static_cast<size_t>(Regfma1InternalVariables::II);
        const auto PBR   = static_cast<size_t>(Regfma1InternalVariables::PBR);
        const auto QBR   = static_cast<size_t>(Regfma1InternalVariables::QBR);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Regfma1: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT vr = static_cast<RealT>(Vr());
        const RealT vi = static_cast<RealT>(Vi());
        const RealT ec = std::sqrt(vr * vr + vi * vi);
        const RealT ir = ir_;
        const RealT ii = ii_;

        ret = std::isfinite(vr) && std::isfinite(vi) && std::isfinite(ir) && std::isfinite(ii);
        if (!ret)
        {
          Log::error() << "Regfma1: initial values must be finite\n";
          return 1;
        }

        ret = ec > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Regfma1: initial bus voltage must be nonzero\n";
          return 1;
        }

        const RealT pbr = vr * ir + vi * ii;
        const RealT qbr = vi * ir - vr * ii;
        const RealT pm  = this->toComponentBase(pbr);
        const RealT qm  = this->toComponentBase(qbr);

        ret = pm > Pmin_ && pm < Pmax_;
        if (!ret)
        {
          Log::error() << "Regfma1: initial active power is outside the limits\n";
          return 1;
        }

        ret = qm > Qmin_ && qm < Qmax_;
        if (!ret)
        {
          Log::error() << "Regfma1: initial reactive power is outside the limits\n";
          return 1;
        }

        const RealT vm  = ec;
        RealT       iur = this->toComponentBase(ir);
        RealT       iui = this->toComponentBase(ii);
        if (Imax_ > ZERO<RealT>)
        {
          const RealT limit  = Imax_ * Imax_;
          const RealT square = iur * iur + iui * iui;
          ret                = square < limit;
          if (!ret)
          {
            Log::error() << "Regfma1: initial terminal current exceeds Imax\n";
            return 1;
          }
          if (square > ZERO<RealT>)
          {
            // Square of the unlimited current whose limited value is the terminal current
            const RealT upper   = limit + Math::ramp(ZERO<RealT>) * square / (limit - square);
            const RealT source  = bisect(square, upper, [limit, square](RealT value)
                                        { return value * limit - square * (limit + Math::ramp(value - limit)); });
            iur                *= std::sqrt(source / square);
            iui                *= std::sqrt(source / square);
          }
        }
        const RealT er    = vr + Re_ * iur - Xe_ * iui;
        const RealT ei    = vi + Xe_ * iur + Re_ * iui;
        const RealT delta = std::atan2(ei, er);
        const RealT e     = std::sqrt(er * er + ei * ei);

        ret = e > Emin_ && e < Emax_;
        if (!ret)
        {
          Log::error() << "Regfma1: initial internal voltage is outside the limits\n";
          return 1;
        }

        const RealT xe    = inverseClamp(e, Emin_, Emax_);
        const RealT vcmd  = xe + vpi_on_ * (vm - xe);
        const RealT xpmax = -TIME_CONSTANT_MINIMUM * RP_ * inverseMin(ZERO<RealT>, Pmax_ - pm, ONE<RealT>);
        const RealT xpmin = -TIME_CONSTANT_MINIMUM * RP_ * inverseMax(ZERO<RealT>, Pmin_ - pm, ONE<RealT>);
        const RealT xqmax = -TIME_CONSTANT_MINIMUM * RQ_ * inverseMin(ZERO<RealT>, Qmax_ - qm, ONE<RealT>);
        const RealT xqmin = -TIME_CONSTANT_MINIMUM * RQ_ * inverseMax(ZERO<RealT>, Qmin_ - qm, ONE<RealT>);
        const RealT omega = ZERO<RealT>;
        const RealT upmax = SP_ * Math::min((Kppmax_ * (Pmax_ - pm) + xpmax) / SP_, ZERO<RealT>);
        const RealT upmin = SP_ * Math::max((Kppmax_ * (Pmin_ - pm) + xpmin) / SP_, ZERO<RealT>);
        const RealT uqmax = SQ_ * Math::min((Kpqmax_ * (Qmax_ - qm) + xqmax) / SQ_, ZERO<RealT>);
        const RealT uqmin = SQ_ * Math::max((Kpqmax_ * (Qmin_ - qm) + xqmin) / SQ_, ZERO<RealT>);
        const RealT qset  = qref_on_ * qm;

        y[DELTA] = delta;
        y[XE]    = xe;
        y[PM]    = pm;
        y[QM]    = qm;
        y[VM]    = vm;
        y[XPMAX] = xpmax;
        y[XPMIN] = xpmin;
        y[XQMAX] = xqmax;
        y[XQMIN] = xqmin;
        y[OMEGA] = omega;
        y[E]     = e;
        y[IR]    = ir;
        y[II]    = ii;
        y[PBR]   = pbr;
        y[QBR]   = qbr;

        pref_set_ = this->toSystemBase(pm - (upmax + upmin) / Mp_);
        if (auto port = ports_.in.template get<Regfma1SignalInputs::pref>())
        {
          port.writeValue(pref_set_);
        }
        qref_set_ = this->toSystemBase(qset);
        if (auto port = ports_.in.template get<Regfma1SignalInputs::qref>())
        {
          port.writeValue(qref_set_);
        }
        vref_set_ = vcmd - Mq_ * (qset - qm) - uqmax - uqmin;
        if (auto port = ports_.in.template get<Regfma1SignalInputs::vref>())
        {
          port.writeValue(vref_set_);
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
      int Regfma1<scalar_type, index_type>::tagDifferentiable()
      {
        const auto DELTA = static_cast<size_t>(Regfma1InternalVariables::DELTA);
        const auto XE    = static_cast<size_t>(Regfma1InternalVariables::XE);
        const auto PM    = static_cast<size_t>(Regfma1InternalVariables::PM);
        const auto QM    = static_cast<size_t>(Regfma1InternalVariables::QM);
        const auto VM    = static_cast<size_t>(Regfma1InternalVariables::VM);
        const auto XPMAX = static_cast<size_t>(Regfma1InternalVariables::XPMAX);
        const auto XPMIN = static_cast<size_t>(Regfma1InternalVariables::XPMIN);
        const auto XQMAX = static_cast<size_t>(Regfma1InternalVariables::XQMAX);
        const auto XQMIN = static_cast<size_t>(Regfma1InternalVariables::XQMIN);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[DELTA] = true;
        tag_[XE]    = true;
        tag_[PM]    = true;
        tag_[QM]    = true;
        tag_[VM]    = true;
        tag_[XPMAX] = true;
        tag_[XPMIN] = true;
        tag_[XQMAX] = true;
        tag_[XQMIN] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Regfma1<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Regfma1<scalar_type, index_type>::setSignalIndices()
      {
        const auto PREF = static_cast<size_t>(Regfma1ExternalVariables::PREF);
        const auto VREF = static_cast<size_t>(Regfma1ExternalVariables::VREF);
        const auto QREF = static_cast<size_t>(Regfma1ExternalVariables::QREF);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Regfma1SignalInputs::pref>())
        {
          ws_indices_[PREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Regfma1SignalInputs::vref>())
        {
          ws_indices_[VREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Regfma1SignalInputs::qref>())
        {
          ws_indices_[QREF] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Regfma1<scalar_type, index_type>::evaluateResidual()
      {
        const auto PREF = static_cast<size_t>(Regfma1ExternalVariables::PREF);
        const auto VREF = static_cast<size_t>(Regfma1ExternalVariables::VREF);
        const auto QREF = static_cast<size_t>(Regfma1ExternalVariables::QREF);

        auto* ws = ws_.getData();

        ws[PREF] = pref_set_;
        ws[VREF] = vref_set_;
        ws[QREF] = qref_set_;

        if (auto port = ports_.in.template get<Regfma1SignalInputs::pref>())
        {
          ws[PREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Regfma1SignalInputs::vref>())
        {
          ws[VREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Regfma1SignalInputs::qref>())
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
      const Model::VariableMonitorBase* Regfma1<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Regfma1<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto DELTA = static_cast<size_t>(Regfma1InternalVariables::DELTA);
        const auto XE    = static_cast<size_t>(Regfma1InternalVariables::XE);
        const auto PM    = static_cast<size_t>(Regfma1InternalVariables::PM);
        const auto QM    = static_cast<size_t>(Regfma1InternalVariables::QM);
        const auto VM    = static_cast<size_t>(Regfma1InternalVariables::VM);
        const auto XPMAX = static_cast<size_t>(Regfma1InternalVariables::XPMAX);
        const auto XPMIN = static_cast<size_t>(Regfma1InternalVariables::XPMIN);
        const auto XQMAX = static_cast<size_t>(Regfma1InternalVariables::XQMAX);
        const auto XQMIN = static_cast<size_t>(Regfma1InternalVariables::XQMIN);
        const auto OMEGA = static_cast<size_t>(Regfma1InternalVariables::OMEGA);
        const auto E     = static_cast<size_t>(Regfma1InternalVariables::E);
        const auto IR    = static_cast<size_t>(Regfma1InternalVariables::IR);
        const auto II    = static_cast<size_t>(Regfma1InternalVariables::II);
        const auto PBR   = static_cast<size_t>(Regfma1InternalVariables::PBR);
        const auto QBR   = static_cast<size_t>(Regfma1InternalVariables::QBR);

        const auto PREF = static_cast<size_t>(Regfma1ExternalVariables::PREF);
        const auto VREF = static_cast<size_t>(Regfma1ExternalVariables::VREF);
        const auto QREF = static_cast<size_t>(Regfma1ExternalVariables::QREF);

        const ScalarT delta = y[DELTA];
        const ScalarT xe    = y[XE];
        const ScalarT pm    = y[PM];
        const ScalarT qm    = y[QM];
        const ScalarT vm    = y[VM];
        const ScalarT xpmax = y[XPMAX];
        const ScalarT xpmin = y[XPMIN];
        const ScalarT xqmax = y[XQMAX];
        const ScalarT xqmin = y[XQMIN];
        const ScalarT omega = y[OMEGA];
        const ScalarT e     = y[E];
        const ScalarT ir    = y[IR];
        const ScalarT ii    = y[II];
        const ScalarT pbr   = y[PBR];
        const ScalarT qbr   = y[QBR];

        const ScalarT delta_dot = yp[DELTA];
        const ScalarT xe_dot    = yp[XE];
        const ScalarT pm_dot    = yp[PM];
        const ScalarT qm_dot    = yp[QM];
        const ScalarT vm_dot    = yp[VM];
        const ScalarT xpmax_dot = yp[XPMAX];
        const ScalarT xpmin_dot = yp[XPMIN];
        const ScalarT xqmax_dot = yp[XQMAX];
        const ScalarT xqmin_dot = yp[XQMIN];

        const ScalarT pref = this->toComponentBase(ws[PREF]);
        const ScalarT vref = ws[VREF];
        const ScalarT qref = this->toComponentBase(ws[QREF]);

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);
        const ScalarT vr = wb[0];
        const ScalarT vi = wb[1];

        const ScalarT upmax = SP_ * Math::min((Kppmax_ * (Pmax_ - pm) + xpmax) / SP_, ZERO<RealT>);
        const ScalarT upmin = SP_ * Math::max((Kppmax_ * (Pmin_ - pm) + xpmin) / SP_, ZERO<RealT>);
        const ScalarT uqmax = SQ_ * Math::min((Kpqmax_ * (Qmax_ - qm) + xqmax) / SQ_, ZERO<RealT>);
        const ScalarT uqmin = SQ_ * Math::max((Kpqmax_ * (Qmin_ - qm) + xqmin) / SQ_, ZERO<RealT>);
        const ScalarT vcmd  = vref + Mq_ * (qref - qm) + uqmax + uqmin;
        const ScalarT er    = e * std::cos(delta) - vr;
        const ScalarT ei    = e * std::sin(delta) - vi;
        const ScalarT iur   = G_ * er - B_ * ei;
        const ScalarT iui   = B_ * er + G_ * ei;
        const ScalarT scale = ONE<RealT> + limit_on_ * (Imax_ / std::sqrt(Imax_ * Imax_ + Math::ramp(iur * iur + iui * iui - Imax_ * Imax_)) - ONE<RealT>);

        f[DELTA] = -delta_dot + TWO<RealT> * std::numbers::pi_v<RealT> * freq_system_base_ * omega;
        f[XE]    = -xe_dot + vpi_on_ * Math::antiwindup(xe, Kiv_ * (vcmd - vm), Emin_, Emax_);
        f[PM]    = -pm_dot + (this->toComponentBase(pbr) - pm) / TPf_;
        f[QM]    = -qm_dot + (this->toComponentBase(qbr) - qm) / TQf_;
        f[VM]    = -vm_dot + (ec - vm) / TVf_;
        f[XPMAX] = -xpmax_dot + Kipmax_ * Math::min(Pmax_ - pm, -xpmax / (TIME_CONSTANT_MINIMUM * RP_));
        f[XPMIN] = -xpmin_dot + Kipmax_ * Math::max(Pmin_ - pm, -xpmin / (TIME_CONSTANT_MINIMUM * RP_));
        f[XQMAX] = -xqmax_dot + Kiqmax_ * Math::min(Qmax_ - qm, -xqmax / (TIME_CONSTANT_MINIMUM * RQ_));
        f[XQMIN] = -xqmin_dot + Kiqmax_ * Math::max(Qmin_ - qm, -xqmin / (TIME_CONSTANT_MINIMUM * RQ_));
        f[OMEGA] = -omega + Mp_ * (pref - pm) + upmax + upmin;
        f[E]     = -e + Math::clamp(vcmd + vpi_on_ * (Kpv_ * (vcmd - vm) + xe - vcmd), Emin_, Emax_);
        f[IR]    = -this->toComponentBase(ir) + scale * iur;
        f[II]    = -this->toComponentBase(ii) + scale * iui;
        f[PBR]   = -pbr + vr * ir + vi * ii;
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
      __attribute__((always_inline)) inline int Regfma1<scalar_type, index_type>::evaluateBusResidual(
          const ScalarT*                  y,
          [[maybe_unused]] const ScalarT* yp,
          [[maybe_unused]] const ScalarT* wb,
          ScalarT*                        h)
      {
        const auto IR = static_cast<size_t>(Regfma1InternalVariables::IR);
        const auto II = static_cast<size_t>(Regfma1InternalVariables::II);

        h[0] = y[IR];
        h[1] = y[II];

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Bisect a bracketed nondecreasing residual to machine rounding
       *
       * Used only by initialize().
       *
       * @param[in] a Lower endpoint.
       * @param[in] b Upper endpoint.
       * @param[in] residual Residual callable.
       * @return The endpoint with the smaller residual magnitude.
       */
      template <typename scalar_type, typename index_type>
      template <typename FuncT>
      typename Regfma1<scalar_type, index_type>::RealT Regfma1<scalar_type, index_type>::bisect(RealT a, RealT b, FuncT residual)
      {
        while (true)
        {
          const RealT mid = std::midpoint(a, b);
          if (mid <= a || b <= mid)
          {
            break;
          }
          if (residual(mid) <= ZERO<RealT>)
          {
            a = mid;
          }
          else
          {
            b = mid;
          }
        }
        if (std::abs(residual(a)) <= std::abs(residual(b)))
        {
          return a;
        }
        return b;
      }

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
      typename Regfma1<scalar_type, index_type>::RealT Regfma1<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
      {
        const RealT mu = Math::MU<RealT>;
        return value + (std::log(-std::expm1(-mu * (value - lower))) - std::log(-std::expm1(-mu * (upper - value)))) / mu;
      }

      /**
       * @brief Invert the smooth ramp on its positive range
       *
       * Used only by initialize().
       *
       * @param[in] value Positive smooth-ramp output.
       * @return Input whose smooth-ramp output equals @p value.
       */
      template <typename scalar_type, typename index_type>
      typename Regfma1<scalar_type, index_type>::RealT Regfma1<scalar_type, index_type>::inverseRamp(RealT value) const
      {
        const RealT mu = Math::MU<RealT>;
        return value + std::log(-std::expm1(-mu * value)) / mu;
      }

      /**
       * @brief Invert the smooth high-value gate
       *
       * Used only by initialize().
       *
       * @param[in] value Gate output, above @p other when the gate is on.
       * @param[in] other Second gate input.
       * @param[in] on Gate mask.
       * @return First gate input.
       */
      template <typename scalar_type, typename index_type>
      typename Regfma1<scalar_type, index_type>::RealT Regfma1<scalar_type, index_type>::inverseMax(RealT value, RealT other, RealT on) const
      {
        if (on == ZERO<RealT>)
        {
          return value;
        }
        return other + inverseRamp(value - other);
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
      typename Regfma1<scalar_type, index_type>::RealT Regfma1<scalar_type, index_type>::inverseMin(RealT value, RealT other, RealT on) const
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
      void Regfma1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Regfma1");
        const Model::ParameterReader    reader(data, "Regfma1");

        ir_     = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_     = initial_values.readReal(InitialValue::ii).value_or(ii_);
        mva_    = reader.readReal(Params::mva).value_or(mva_);
        TPf_    = reader.readNonNegative(Params::TPf).value_or(TPf_);
        TQf_    = reader.readNonNegative(Params::TQf).value_or(TQf_);
        TVf_    = reader.readNonNegative(Params::TVf).value_or(TVf_);
        Re_     = reader.readNonNegative(Params::Re).value_or(Re_);
        Xe_     = reader.readReal(Params::Xe).value_or(Xe_);
        Imax_   = reader.readNonNegative(Params::Imax).value_or(Imax_);
        Emax_   = reader.readReal(Params::Emax).value_or(Emax_);
        Emin_   = reader.readReal(Params::Emin).value_or(Emin_);
        Pmax_   = reader.readReal(Params::Pmax).value_or(Pmax_);
        Pmin_   = reader.readReal(Params::Pmin).value_or(Pmin_);
        Qmax_   = reader.readReal(Params::Qmax).value_or(Qmax_);
        Qmin_   = reader.readReal(Params::Qmin).value_or(Qmin_);
        Mp_     = reader.readReal(Params::Mp).value_or(Mp_);
        Mq_     = reader.readReal(Params::Mq).value_or(Mq_);
        Kpv_    = reader.readReal(Params::Kpv).value_or(Kpv_);
        Kiv_    = reader.readReal(Params::Kiv).value_or(Kiv_);
        Kppmax_ = reader.readNonNegative(Params::Kppmax).value_or(Kppmax_);
        Kipmax_ = reader.readNonNegative(Params::Kipmax).value_or(Kipmax_);
        Kpqmax_ = reader.readNonNegative(Params::Kpqmax).value_or(Kpqmax_);
        Kiqmax_ = reader.readNonNegative(Params::Kiqmax).value_or(Kiqmax_);
        Vflag_  = reader.readBool(Params::Vflag).value_or(Vflag_);
        QVflag_ = reader.readBool(Params::QVflag).value_or(QVflag_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Regfma1<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::ir, [this]
                      { return y_.getData()[static_cast<size_t>(Regfma1InternalVariables::IR)]; });
        monitor_->set(Variable::ii, [this]
                      { return y_.getData()[static_cast<size_t>(Regfma1InternalVariables::II)]; });
        monitor_->set(Variable::p, [this]
                      { return y_.getData()[static_cast<size_t>(Regfma1InternalVariables::PBR)]; });
        monitor_->set(Variable::q, [this]
                      { return y_.getData()[static_cast<size_t>(Regfma1InternalVariables::QBR)]; });
        monitor_->set(Variable::speed, [this]
                      { return y_.getData()[static_cast<size_t>(Regfma1InternalVariables::OMEGA)]; });
        monitor_->set(Variable::delta, [this]
                      { return y_.getData()[static_cast<size_t>(Regfma1InternalVariables::DELTA)]; });
        monitor_->set(Variable::e, [this]
                      { return y_.getData()[static_cast<size_t>(Regfma1InternalVariables::E)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Regfma1<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Regfma1: TPf, TQf, and TVf below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Regfma1<scalar_type, index_type>::setDerivedParameters()
      {
        if (TPf_ < TIME_CONSTANT_MINIMUM || TQf_ < TIME_CONSTANT_MINIMUM || TVf_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        TPf_ = std::max(TPf_, TIME_CONSTANT_MINIMUM);
        TQf_ = std::max(TQf_, TIME_CONSTANT_MINIMUM);
        TVf_ = std::max(TVf_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        G_    = Re_ / (Re_ * Re_ + Xe_ * Xe_);
        B_    = -Xe_ / (Re_ * Re_ + Xe_ * Xe_);
        Kmin_ = static_cast<RealT>(1.0e-6);
        SP_   = std::max(Kppmax_, Kmin_);
        SQ_   = std::max(Kpqmax_, Kmin_);
        RP_   = std::max(Kipmax_, Kmin_);
        RQ_   = std::max(Kiqmax_, Kmin_);
        if (Imax_ > ZERO<RealT>)
        {
          limit_on_ = ONE<RealT>;
        }
        if (Vflag_)
        {
          vpi_on_ = ONE<RealT>;
        }
        if (!QVflag_)
        {
          qref_on_ = ONE<RealT>;
        }
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Regfma1<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Regfma1<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Regfma1<scalar_type, index_type>::Ir()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Ir();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Regfma1<scalar_type, index_type>::Ii()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Ii();
      }
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
