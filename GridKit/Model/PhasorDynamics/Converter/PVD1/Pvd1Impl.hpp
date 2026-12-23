/**
 * @file Pvd1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the PVD1 converter model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>
#include <numbers>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/PVD1/Pvd1.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/PVD1/Pvd1Data.hpp>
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
       * @brief Construct a PVD1 converter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Pvd1<scalar_type, index_type>::Pvd1(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Pvd1InternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Pvd1<scalar_type, index_type>::~Pvd1()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Pvd1<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Pvd1<scalar_type, index_type>::allocate()
      {
        const auto IR  = static_cast<size_t>(Pvd1InternalVariables::IR);
        const auto II  = static_cast<size_t>(Pvd1InternalVariables::II);
        const auto PBR = static_cast<size_t>(Pvd1InternalVariables::PBR);
        const auto QBR = static_cast<size_t>(Pvd1InternalVariables::QBR);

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

        const auto signal_size = Utilities::enum_size<Pvd1ExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Pvd1SignalOutputs::ir>())
        {
          port.link(&y[IR], &(this->getVariableIndex(static_cast<IdxT>(IR))));
        }
        if (auto port = ports_.out.template get<Pvd1SignalOutputs::ii>())
        {
          port.link(&y[II], &(this->getVariableIndex(static_cast<IdxT>(II))));
        }
        if (auto port = ports_.out.template get<Pvd1SignalOutputs::pbranch>())
        {
          port.link(&y[PBR], &(this->getVariableIndex(static_cast<IdxT>(PBR))));
        }
        if (auto port = ports_.out.template get<Pvd1SignalOutputs::qbranch>())
        {
          port.link(&y[QBR], &(this->getVariableIndex(static_cast<IdxT>(QBR))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the PVD1 configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Pvd1<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Pvd1");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Qmn_ < ZERO<RealT> && Qmx_ > ZERO<RealT>, "Qmn must be negative and Qmx positive");
        checks.check(V0_ < V1_, "V0 must be less than V1");
        checks.check(Dqdv_ <= ZERO<RealT>, "Dqdv must not be positive");
        checks.check(fdbd_ <= ZERO<RealT>, "fdbd must not be positive");
        checks.check(Imax_ > ZERO<RealT>, "Imax must be positive");
        checks.check(Vt0_ < Vt1_ && Vt1_ < Vt2_ && Vt2_ < Vt3_, "Vt0 to Vt3 must be increasing");
        checks.check(Vrflag_ == ONE<RealT>, "Vrflag must be 1; partial and permanent voltage cut-out are not modeled");
        checks.check(Ft0_ < Ft1_ && Ft1_ < Ft2_ && Ft2_ < Ft3_, "Ft0 to Ft3 must be increasing");
        checks.check(Frflag_ == ONE<RealT>, "Frflag must be 1; partial and permanent frequency cut-out are not modeled");
        checks.check(lvpnt0_ < Lvpnt1_ && Lvpnt1_ < Vtmax_, "lvpnt0, Lvpnt1 and Vtmax must be increasing");

        auto check_attached_signal = [&]<Pvd1SignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Pvd1SignalInputs::freq>("freq");
        check_attached_signal.template operator()<Pvd1SignalInputs::freqref>("freqref");
        check_attached_signal.template operator()<Pvd1SignalInputs::paux>("paux");
        check_attached_signal.template operator()<Pvd1SignalInputs::pref>("pref");
        check_attached_signal.template operator()<Pvd1SignalInputs::qref>("qref");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the terminal current
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Pvd1<scalar_type, index_type>::initialize()
      {
        const auto IQ   = static_cast<size_t>(Pvd1InternalVariables::IQ);
        const auto IP   = static_cast<size_t>(Pvd1InternalVariables::IP);
        const auto FM   = static_cast<size_t>(Pvd1InternalVariables::FM);
        const auto VC   = static_cast<size_t>(Pvd1InternalVariables::VC);
        const auto IREM = static_cast<size_t>(Pvd1InternalVariables::IREM);
        const auto IPL  = static_cast<size_t>(Pvd1InternalVariables::IPL);
        const auto IQL  = static_cast<size_t>(Pvd1InternalVariables::IQL);
        const auto IQX  = static_cast<size_t>(Pvd1InternalVariables::IQX);
        const auto IR   = static_cast<size_t>(Pvd1InternalVariables::IR);
        const auto II   = static_cast<size_t>(Pvd1InternalVariables::II);
        const auto PBR  = static_cast<size_t>(Pvd1InternalVariables::PBR);
        const auto QBR  = static_cast<size_t>(Pvd1InternalVariables::QBR);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Pvd1: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT vr = static_cast<RealT>(Vr());
        const RealT vi = static_cast<RealT>(Vi());
        const RealT ec = std::sqrt(vr * vr + vi * vi);
        const RealT ir = ir_;
        const RealT ii = ii_;

        if (auto port = ports_.in.template get<Pvd1SignalInputs::freq>())
        {
          freq_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Pvd1SignalInputs::freqref>())
        {
          freqref_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Pvd1SignalInputs::paux>())
        {
          paux_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT freq    = static_cast<RealT>(freq_set_);
        const RealT freqref = static_cast<RealT>(freqref_set_);
        const RealT paux    = this->toComponentBase(static_cast<RealT>(paux_set_));

        ret = std::isfinite(vr) && std::isfinite(vi) && std::isfinite(ir) && std::isfinite(ii) && std::isfinite(freq) && std::isfinite(freqref) && std::isfinite(paux);
        if (!ret)
        {
          Log::error() << "Pvd1: initial values must be finite\n";
          return 1;
        }

        ret = ec > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Pvd1: initial bus voltage must be nonzero\n";
          return 1;
        }

        W0_ = TWO<RealT> * std::numbers::pi_v<RealT> * static_cast<RealT>(freq_system_base_);

        ret = ec >= Lvpnt1_ && ec < Vtmax_;
        if (!ret)
        {
          Log::error() << "Pvd1: initial terminal voltage must be at least Lvpnt1 and below Vtmax\n";
          return 1;
        }

        const RealT pbr = vr * ir + vi * ii;
        const RealT qbr = vi * ir - vr * ii;
        const RealT ip  = this->toComponentBase(pbr / ec) / Math::linseg(ec, lvpnt0_, Lvpnt1_, ONE<RealT>);
        const RealT iqx = inverseMin(ZERO<RealT>, Vtmax_ - ec, ONE<RealT>);
        const RealT iq  = this->toComponentBase(qbr / ec) + iqx;
        const RealT fm  = freq;
        const RealT vcr = vr - Xc_ * this->toComponentBase(ii);
        const RealT vci = vi + Xc_ * this->toComponentBase(ir);
        const RealT vc  = std::sqrt(vcr * vcr + vci * vci);
        const RealT wm  = W0_ * fm;
        const RealT fv  = Math::linseg(ec, Vt0_, Vt1_, ONE<RealT>) * (ONE<RealT> - Math::linseg(ec, Vt2_, Vt3_, ONE<RealT>));
        const RealT ff  = Math::linseg(wm, W0_ * Ft0_, W0_ * Ft1_, ONE<RealT>) * (ONE<RealT> - Math::linseg(wm, W0_ * Ft2_, W0_ * Ft3_, ONE<RealT>));
        const RealT cut = fv * ff;
        const RealT ipl = ip / cut;
        const RealT iql = iq / cut;

        ret = cut > ZERO<RealT> && std::abs(iq + pprio_ * (ip - iq)) < Imax_;
        if (!ret)
        {
          Log::error() << "Pvd1: generation is cut out or the initial current on the priority axis exceeds Imax\n";
          return 1;
        }

        const RealT ifirst = Math::clamp(iq + pprio_ * (ip - iq), -Imax_, Imax_);
        const RealT irem   = std::sqrt(Math::max(Imax_ * Imax_ - ifirst * ifirst, ZERO<RealT>));
        const RealT ipmax  = irem + pprio_ * (Imax_ - irem);
        const RealT iqmax  = Imax_ + pprio_ * (irem - Imax_);

        ret = ipl > ZERO<RealT> && ipl < ipmax && std::abs(iql) < iqmax;
        if (!ret)
        {
          Log::error() << "Pvd1: initial current is outside the limits\n";
          return 1;
        }

        const RealT pdrp = Ddn_ / W0_ * Math::min(W0_ * (freqref - fm - fdbd_), ZERO<RealT>);
        const RealT qdrp = Math::clamp(Dqdv_ * Math::deadband2(vc, V0_, V1_), Qmn_, Qmx_);
        const RealT vdiv = Math::max(ec, Vtmin_);
        const RealT ipu  = inverseMax(inverseMin(ipl, ipmax, ONE<RealT>), ZERO<RealT>, ONE<RealT>);
        const RealT iqu  = inverseMax(inverseMin(iql, iqmax, ONE<RealT>), -iqmax, ONE<RealT>);

        y[IQ]   = iq;
        y[IP]   = ip;
        y[FM]   = fm;
        y[VC]   = vc;
        y[IREM] = irem;
        y[IPL]  = ipl;
        y[IQL]  = iql;
        y[IQX]  = iqx;
        y[IR]   = ir;
        y[II]   = ii;
        y[PBR]  = pbr;
        y[QBR]  = qbr;

        pref_set_ = this->toSystemBase(vdiv * ipu - paux - pdrp);
        if (auto port = ports_.in.template get<Pvd1SignalInputs::pref>())
        {
          port.writeValue(pref_set_);
        }
        qref_set_ = this->toSystemBase(vdiv * iqu - qdrp);
        if (auto port = ports_.in.template get<Pvd1SignalInputs::qref>())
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
      int Pvd1<scalar_type, index_type>::tagDifferentiable()
      {
        const auto IQ = static_cast<size_t>(Pvd1InternalVariables::IQ);
        const auto IP = static_cast<size_t>(Pvd1InternalVariables::IP);
        const auto FM = static_cast<size_t>(Pvd1InternalVariables::FM);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[IQ] = true;
        tag_[IP] = true;
        tag_[FM] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Pvd1<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Pvd1<scalar_type, index_type>::setSignalIndices()
      {
        const auto FREQ    = static_cast<size_t>(Pvd1ExternalVariables::FREQ);
        const auto FREQREF = static_cast<size_t>(Pvd1ExternalVariables::FREQREF);
        const auto PAUX    = static_cast<size_t>(Pvd1ExternalVariables::PAUX);
        const auto PREF    = static_cast<size_t>(Pvd1ExternalVariables::PREF);
        const auto QREF    = static_cast<size_t>(Pvd1ExternalVariables::QREF);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Pvd1SignalInputs::freq>())
        {
          ws_indices_[FREQ] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Pvd1SignalInputs::freqref>())
        {
          ws_indices_[FREQREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Pvd1SignalInputs::paux>())
        {
          ws_indices_[PAUX] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Pvd1SignalInputs::pref>())
        {
          ws_indices_[PREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Pvd1SignalInputs::qref>())
        {
          ws_indices_[QREF] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Pvd1<scalar_type, index_type>::evaluateResidual()
      {
        const auto FREQ    = static_cast<size_t>(Pvd1ExternalVariables::FREQ);
        const auto FREQREF = static_cast<size_t>(Pvd1ExternalVariables::FREQREF);
        const auto PAUX    = static_cast<size_t>(Pvd1ExternalVariables::PAUX);
        const auto PREF    = static_cast<size_t>(Pvd1ExternalVariables::PREF);
        const auto QREF    = static_cast<size_t>(Pvd1ExternalVariables::QREF);

        auto* ws = ws_.getData();

        ws[FREQ]    = freq_set_;
        ws[FREQREF] = freqref_set_;
        ws[PAUX]    = paux_set_;
        ws[PREF]    = pref_set_;
        ws[QREF]    = qref_set_;

        if (auto port = ports_.in.template get<Pvd1SignalInputs::freq>())
        {
          ws[FREQ] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Pvd1SignalInputs::freqref>())
        {
          ws[FREQREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Pvd1SignalInputs::paux>())
        {
          ws[PAUX] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Pvd1SignalInputs::pref>())
        {
          ws[PREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Pvd1SignalInputs::qref>())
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
      const Model::VariableMonitorBase* Pvd1<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Pvd1<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto IQ   = static_cast<size_t>(Pvd1InternalVariables::IQ);
        const auto IP   = static_cast<size_t>(Pvd1InternalVariables::IP);
        const auto FM   = static_cast<size_t>(Pvd1InternalVariables::FM);
        const auto VC   = static_cast<size_t>(Pvd1InternalVariables::VC);
        const auto IREM = static_cast<size_t>(Pvd1InternalVariables::IREM);
        const auto IPL  = static_cast<size_t>(Pvd1InternalVariables::IPL);
        const auto IQL  = static_cast<size_t>(Pvd1InternalVariables::IQL);
        const auto IQX  = static_cast<size_t>(Pvd1InternalVariables::IQX);
        const auto IR   = static_cast<size_t>(Pvd1InternalVariables::IR);
        const auto II   = static_cast<size_t>(Pvd1InternalVariables::II);
        const auto PBR  = static_cast<size_t>(Pvd1InternalVariables::PBR);
        const auto QBR  = static_cast<size_t>(Pvd1InternalVariables::QBR);

        const auto FREQ    = static_cast<size_t>(Pvd1ExternalVariables::FREQ);
        const auto FREQREF = static_cast<size_t>(Pvd1ExternalVariables::FREQREF);
        const auto PAUX    = static_cast<size_t>(Pvd1ExternalVariables::PAUX);
        const auto PREF    = static_cast<size_t>(Pvd1ExternalVariables::PREF);
        const auto QREF    = static_cast<size_t>(Pvd1ExternalVariables::QREF);

        const ScalarT iq   = y[IQ];
        const ScalarT ip   = y[IP];
        const ScalarT fm   = y[FM];
        const ScalarT vc   = y[VC];
        const ScalarT irem = y[IREM];
        const ScalarT ipl  = y[IPL];
        const ScalarT iql  = y[IQL];
        const ScalarT iqx  = y[IQX];
        const ScalarT ir   = y[IR];
        const ScalarT ii   = y[II];
        const ScalarT pbr  = y[PBR];
        const ScalarT qbr  = y[QBR];

        const ScalarT iq_dot = yp[IQ];
        const ScalarT ip_dot = yp[IP];
        const ScalarT fm_dot = yp[FM];

        const ScalarT freq    = ws[FREQ];
        const ScalarT freqref = ws[FREQREF];
        const ScalarT paux    = this->toComponentBase(ws[PAUX]);
        const ScalarT pref    = this->toComponentBase(ws[PREF]);
        const ScalarT qref    = this->toComponentBase(ws[QREF]);

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);
        const ScalarT vr = wb[0];
        const ScalarT vi = wb[1];

        const ScalarT vcr    = vr - Xc_ * this->toComponentBase(ii);
        const ScalarT vci    = vi + Xc_ * this->toComponentBase(ir);
        const ScalarT wm     = W0_ * fm;
        const ScalarT fv     = Math::linseg(ec, Vt0_, Vt1_, ONE<RealT>) * (ONE<RealT> - Math::linseg(ec, Vt2_, Vt3_, ONE<RealT>));
        const ScalarT ff     = Math::linseg(wm, W0_ * Ft0_, W0_ * Ft1_, ONE<RealT>) * (ONE<RealT> - Math::linseg(wm, W0_ * Ft2_, W0_ * Ft3_, ONE<RealT>));
        const ScalarT pdrp   = Ddn_ / W0_ * Math::min(W0_ * (freqref - fm - fdbd_), ZERO<RealT>);
        const ScalarT qdrp   = Math::clamp(Dqdv_ * Math::deadband2(vc, V0_, V1_), Qmn_, Qmx_);
        const ScalarT vdiv   = Math::max(ec, Vtmin_);
        const ScalarT cut    = fv * ff;
        const ScalarT ipc    = cut * ipl;
        const ScalarT iqc    = cut * iql;
        const ScalarT ifirst = Math::clamp(iqc + pprio_ * (ipc - iqc), -Imax_, Imax_);
        const ScalarT ipmax  = irem + pprio_ * (Imax_ - irem);
        const ScalarT iqmax  = Imax_ + pprio_ * (irem - Imax_);
        const ScalarT ipnet  = ip * Math::linseg(ec, lvpnt0_, Lvpnt1_, ONE<RealT>);
        const ScalarT iqnet  = iq - iqx;

        f[IQ]   = -iq_dot + (iqc - iq) / Tg_;
        f[IP]   = -ip_dot + (ipc - ip) / Tg_;
        f[FM]   = -fm_dot + (freq - fm) / Tf_;
        f[VC]   = -vc + std::sqrt(vcr * vcr + vci * vci);
        f[IREM] = -irem + std::sqrt(Math::max(Imax_ * Imax_ - ifirst * ifirst, ZERO<RealT>));
        f[IPL]  = -ipl + Math::min(Math::max((pref + paux + pdrp) / vdiv, ZERO<RealT>), ipmax);
        f[IQL]  = -iql + Math::min(Math::max((qref + qdrp) / vdiv, -iqmax), iqmax);
        f[IQX]  = -Math::min(iqx, Vtmax_ - ec);
        f[IR]   = -this->toComponentBase(ec * ir) + vr * ipnet + vi * iqnet;
        f[II]   = -this->toComponentBase(ec * ii) + vi * ipnet - vr * iqnet;
        f[PBR]  = -pbr + vr * ir + vi * ii;
        f[QBR]  = -qbr + vi * ir - vr * ii;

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
      __attribute__((always_inline)) inline int Pvd1<scalar_type, index_type>::evaluateBusResidual(
          const ScalarT*                  y,
          [[maybe_unused]] const ScalarT* yp,
          [[maybe_unused]] const ScalarT* wb,
          ScalarT*                        h)
      {
        const auto IR = static_cast<size_t>(Pvd1InternalVariables::IR);
        const auto II = static_cast<size_t>(Pvd1InternalVariables::II);

        h[0] = y[IR];
        h[1] = y[II];

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Invert the smooth ramp on its positive range
       *
       * Used only by initialize().
       *
       * @param[in] value Positive smooth-ramp output.
       * @return Input whose smooth-ramp output equals @p value.
       */
      template <typename scalar_type, typename index_type>
      typename Pvd1<scalar_type, index_type>::RealT Pvd1<scalar_type, index_type>::inverseRamp(RealT value) const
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
      typename Pvd1<scalar_type, index_type>::RealT Pvd1<scalar_type, index_type>::inverseMax(RealT value, RealT other, RealT on) const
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
      typename Pvd1<scalar_type, index_type>::RealT Pvd1<scalar_type, index_type>::inverseMin(RealT value, RealT other, RealT on) const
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
      void Pvd1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Pvd1");
        const Model::ParameterReader    reader(data, "Pvd1");

        ir_     = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_     = initial_values.readReal(InitialValue::ii).value_or(ii_);
        mva_    = reader.readReal(Params::mva).value_or(mva_);
        Pqflag_ = reader.readBool(Params::Pqflag).value_or(Pqflag_);
        Xc_     = reader.readReal(Params::Xc).value_or(Xc_);
        Qmx_    = reader.readReal(Params::Qmx).value_or(Qmx_);
        Qmn_    = reader.readReal(Params::Qmn).value_or(Qmn_);
        V0_     = reader.readReal(Params::V0).value_or(V0_);
        V1_     = reader.readReal(Params::V1).value_or(V1_);
        Dqdv_   = reader.readReal(Params::Dqdv).value_or(Dqdv_);
        fdbd_   = reader.readReal(Params::fdbd).value_or(fdbd_);
        Ddn_    = reader.readNonNegative(Params::Ddn).value_or(Ddn_);
        Imax_   = reader.readReal(Params::Imax).value_or(Imax_);
        Vt0_    = reader.readReal(Params::Vt0).value_or(Vt0_);
        Vt1_    = reader.readReal(Params::Vt1).value_or(Vt1_);
        Vt2_    = reader.readReal(Params::Vt2).value_or(Vt2_);
        Vt3_    = reader.readReal(Params::Vt3).value_or(Vt3_);
        Vrflag_ = reader.readReal(Params::Vrflag).value_or(Vrflag_);
        Ft0_    = reader.readReal(Params::Ft0).value_or(Ft0_);
        Ft1_    = reader.readReal(Params::Ft1).value_or(Ft1_);
        Ft2_    = reader.readReal(Params::Ft2).value_or(Ft2_);
        Ft3_    = reader.readReal(Params::Ft3).value_or(Ft3_);
        Frflag_ = reader.readReal(Params::Frflag).value_or(Frflag_);
        Tg_     = reader.readNonNegative(Params::Tg).value_or(Tg_);
        Tf_     = reader.readNonNegative(Params::Tf).value_or(Tf_);
        Vtmax_  = reader.readReal(Params::Vtmax).value_or(Vtmax_);
        Lvpnt1_ = reader.readReal(Params::Lvpnt1).value_or(Lvpnt1_);
        lvpnt0_ = reader.readNonNegative(Params::lvpnt0).value_or(lvpnt0_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Pvd1<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::ir, [this]
                      { return y_.getData()[static_cast<size_t>(Pvd1InternalVariables::IR)]; });
        monitor_->set(Variable::ii, [this]
                      { return y_.getData()[static_cast<size_t>(Pvd1InternalVariables::II)]; });
        monitor_->set(Variable::p, [this]
                      { return y_.getData()[static_cast<size_t>(Pvd1InternalVariables::PBR)]; });
        monitor_->set(Variable::q, [this]
                      { return y_.getData()[static_cast<size_t>(Pvd1InternalVariables::QBR)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Pvd1<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Pvd1: Tg and Tf below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Pvd1<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tg_ < TIME_CONSTANT_MINIMUM || Tf_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tg_ = std::max(Tg_, TIME_CONSTANT_MINIMUM);
        Tf_ = std::max(Tf_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        if (Pqflag_)
        {
          pprio_ = ONE<RealT>;
        }
        Vtmin_ = static_cast<RealT>(0.01);
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Pvd1<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Pvd1<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Pvd1<scalar_type, index_type>::Ir()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Ir();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Pvd1<scalar_type, index_type>::Ii()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Ii();
      }
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
