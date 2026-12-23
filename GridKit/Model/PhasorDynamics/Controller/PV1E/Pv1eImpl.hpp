/**
 * @file Pv1eImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the PV1E electrical control model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/PV1E/Pv1e.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/PV1E/Pv1eData.hpp>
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
       * @brief Construct a PV1E electrical control from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Pv1e<scalar_type, index_type>::Pv1e(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Pv1eInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Pv1e<scalar_type, index_type>::~Pv1e()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Pv1e<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Pv1e<scalar_type, index_type>::allocate()
      {
        const auto IPCMD = static_cast<size_t>(Pv1eInternalVariables::IPCMD);
        const auto IQCMD = static_cast<size_t>(Pv1eInternalVariables::IQCMD);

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

        const auto signal_size = Utilities::enum_size<Pv1eExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Pv1eSignalOutputs::ipcmd>())
        {
          port.link(&y[IPCMD], &(this->getVariableIndex(static_cast<IdxT>(IPCMD))));
        }
        if (auto port = ports_.out.template get<Pv1eSignalOutputs::iqcmd>())
        {
          port.link(&y[IQCMD], &(this->getVariableIndex(static_cast<IdxT>(IQCMD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the PV1E configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Pv1e<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Pv1e");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(varflg_ == 0 || varflg_ == 1 || varflg_ == static_cast<IdxT>(-1), "varflg must be -1, 0 or 1");
        checks.check(Vmin_ < Vmax_, "Vmin must be less than Vmax");
        checks.check(Qmin_ < Qmax_, "Qmin must be less than Qmax");
        checks.check(VerMn_ < ZERO<RealT> && VerMx_ > ZERO<RealT>, "VerMn must be negative and VerMx positive");
        checks.check(Iphl_ > ZERO<RealT> && Iqhl_ > ZERO<RealT> && ImaxTD_ > ZERO<RealT> && Viqlim_ > ZERO<RealT>, "Iphl, Iqhl, ImaxTD and Viqlim must be positive");
        checks.check(ports_.out.template get<Pv1eSignalOutputs::ipcmd>().connected(), "ipcmd output signal must be assigned");
        checks.check(ports_.out.template get<Pv1eSignalOutputs::iqcmd>().connected(), "iqcmd output signal must be assigned");
        checks.check(ports_.in.template get<Pv1eSignalInputs::pelec>().connected(), "pelec input signal must be assigned");
        checks.check(ports_.in.template get<Pv1eSignalInputs::qgen>().connected(), "qgen input signal must be assigned");

        auto check_attached_signal = [&]<Pv1eSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Pv1eSignalInputs::pelec>("pelec");
        check_attached_signal.template operator()<Pv1eSignalInputs::qgen>("qgen");
        check_attached_signal.template operator()<Pv1eSignalInputs::vref>("vref");
        check_attached_signal.template operator()<Pv1eSignalInputs::qref>("qref");
        check_attached_signal.template operator()<Pv1eSignalInputs::pfaref>("pfaref");
        check_attached_signal.template operator()<Pv1eSignalInputs::pref>("pref");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Pv1e<scalar_type, index_type>::initialize()
      {
        const auto VQ    = static_cast<size_t>(Pv1eInternalVariables::VQ);
        const auto IQ    = static_cast<size_t>(Pv1eInternalVariables::IQ);
        const auto XP    = static_cast<size_t>(Pv1eInternalVariables::XP);
        const auto VM    = static_cast<size_t>(Pv1eInternalVariables::VM);
        const auto XI    = static_cast<size_t>(Pv1eInternalVariables::XI);
        const auto QORD  = static_cast<size_t>(Pv1eInternalVariables::QORD);
        const auto PM    = static_cast<size_t>(Pv1eInternalVariables::PM);
        const auto VQD   = static_cast<size_t>(Pv1eInternalVariables::VQD);
        const auto VERR  = static_cast<size_t>(Pv1eInternalVariables::VERR);
        const auto QCMD  = static_cast<size_t>(Pv1eInternalVariables::QCMD);
        const auto IREM  = static_cast<size_t>(Pv1eInternalVariables::IREM);
        const auto IQMX  = static_cast<size_t>(Pv1eInternalVariables::IQMX);
        const auto IPMX  = static_cast<size_t>(Pv1eInternalVariables::IPMX);
        const auto IPCMD = static_cast<size_t>(Pv1eInternalVariables::IPCMD);
        const auto IQCMD = static_cast<size_t>(Pv1eInternalVariables::IQCMD);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Pv1e: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT ipcmd = static_cast<RealT>(y[IPCMD]);
        const RealT iqcmd = static_cast<RealT>(y[IQCMD]);
        const RealT ec    = static_cast<RealT>(std::sqrt(Vr() * Vr() + Vi() * Vi()));

        if (auto port = ports_.in.template get<Pv1eSignalInputs::pelec>())
        {
          pelec_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Pv1eSignalInputs::qgen>())
        {
          qgen_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT pelec = this->toComponentBase(static_cast<RealT>(pelec_set_));
        const RealT qgen  = this->toComponentBase(static_cast<RealT>(qgen_set_));

        ret = std::isfinite(ipcmd) && std::isfinite(iqcmd) && std::isfinite(ec) && std::isfinite(pelec) && std::isfinite(qgen);
        if (!ret)
        {
          Log::error() << "Pv1e: initial values must be finite\n";
          return 1;
        }

        ret = ec > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Pv1e: initial bus voltage must be nonzero\n";
          return 1;
        }

        const RealT ip = this->toComponentBase(ipcmd);
        const RealT iq = this->toComponentBase(iqcmd);

        ret = std::abs(iq + pprio_ * (ip - iq)) < ImaxTD_;
        if (!ret)
        {
          Log::error() << "Pv1e: initial current on the priority axis exceeds ImaxTD\n";
          return 1;
        }

        const RealT ifirst = Math::clamp(iq + pprio_ * (ip - iq), -ImaxTD_, ImaxTD_);
        const RealT irem   = std::sqrt(Math::max(ImaxTD_ * ImaxTD_ - ifirst * ifirst, ZERO<RealT>));
        const RealT iqmx   = Iqlim_ + pprio_ * (Math::min(irem, Iqlim_) - Iqlim_);
        const RealT ipmx   = Iplim_ + (ONE<RealT> - pprio_) * (Math::min(irem, Iplim_) - Iplim_);

        ret = ip < ipmx && std::abs(iq) < iqmx - TIME_CONSTANT_MINIMUM;
        if (!ret)
        {
          Log::error() << "Pv1e: initial current command is outside the limits\n";
          return 1;
        }

        const RealT vq = ec;

        ret = vq > Vmin_ && vq < Vmax_;
        if (!ret)
        {
          Log::error() << "Pv1e: initial terminal voltage is outside Vmin and Vmax\n";
          return 1;
        }

        const RealT vm   = ec;
        const RealT pm   = pelec;
        const RealT vqd  = Kqd_ * qgen;
        const RealT qcmd = qgen;

        ret = qcmd > Qmin_ && qcmd < Qmax_;
        if (!ret)
        {
          Log::error() << "Pv1e: initial reactive power is outside Qmin and Qmax\n";
          return 1;
        }

        const RealT qord = inverseClamp(qcmd, Qmin_, Qmax_);

        ret = qord > Qmin_ && qord < Qmax_;
        if (!ret)
        {
          Log::error() << "Pv1e: initial reactive power is too close to Qmin or Qmax\n";
          return 1;
        }

        const RealT xi   = inverseClamp(qord, Qmin_, Qmax_);
        const RealT xp   = ZERO<RealT>;
        const RealT verr = ZERO<RealT>;

        ret = pfa_on_ == ZERO<RealT> || pm != ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Pv1e: power-factor control needs a nonzero initial active power\n";
          return 1;
        }

        RealT phi = ZERO<RealT>;
        if (pfa_on_ == ONE<RealT>)
        {
          phi = std::atan(qord / pm);
        }

        y[VQ]   = vq;
        y[IQ]   = iq;
        y[XP]   = xp;
        y[VM]   = vm;
        y[XI]   = xi;
        y[QORD] = qord;
        y[PM]   = pm;
        y[VQD]  = vqd;
        y[VERR] = verr;
        y[QCMD] = qcmd;
        y[IREM] = irem;
        y[IQMX] = iqmx;
        y[IPMX] = ipmx;

        vref_set_ = vm + vqd + inverseClamp(ZERO<RealT>, VerMn_, VerMx_);
        if (auto port = ports_.in.template get<Pv1eSignalInputs::vref>())
        {
          port.writeValue(vref_set_);
        }
        qref_set_ = this->toSystemBase(qref_on_ * qord);
        if (auto port = ports_.in.template get<Pv1eSignalInputs::qref>())
        {
          port.writeValue(qref_set_);
        }
        pfaref_set_ = phi;
        if (auto port = ports_.in.template get<Pv1eSignalInputs::pfaref>())
        {
          port.writeValue(pfaref_set_);
        }
        pref_set_ = this->toSystemBase(inverseMin(ip, ipmx, ONE<RealT>) * Math::max(ec, Vtmin_));
        if (auto port = ports_.in.template get<Pv1eSignalInputs::pref>())
        {
          port.writeValue(pref_set_);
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
      int Pv1e<scalar_type, index_type>::tagDifferentiable()
      {
        const auto VQ   = static_cast<size_t>(Pv1eInternalVariables::VQ);
        const auto IQ   = static_cast<size_t>(Pv1eInternalVariables::IQ);
        const auto XP   = static_cast<size_t>(Pv1eInternalVariables::XP);
        const auto VM   = static_cast<size_t>(Pv1eInternalVariables::VM);
        const auto XI   = static_cast<size_t>(Pv1eInternalVariables::XI);
        const auto QORD = static_cast<size_t>(Pv1eInternalVariables::QORD);
        const auto PM   = static_cast<size_t>(Pv1eInternalVariables::PM);
        const auto VQD  = static_cast<size_t>(Pv1eInternalVariables::VQD);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VQ]   = true;
        tag_[IQ]   = true;
        tag_[XP]   = true;
        tag_[VM]   = true;
        tag_[XI]   = true;
        tag_[QORD] = true;
        tag_[PM]   = true;
        tag_[VQD]  = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Pv1e<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Pv1e<scalar_type, index_type>::setSignalIndices()
      {
        const auto PELEC  = static_cast<size_t>(Pv1eExternalVariables::PELEC);
        const auto QGEN   = static_cast<size_t>(Pv1eExternalVariables::QGEN);
        const auto VREF   = static_cast<size_t>(Pv1eExternalVariables::VREF);
        const auto QREF   = static_cast<size_t>(Pv1eExternalVariables::QREF);
        const auto PFAREF = static_cast<size_t>(Pv1eExternalVariables::PFAREF);
        const auto PREF   = static_cast<size_t>(Pv1eExternalVariables::PREF);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Pv1eSignalInputs::pelec>())
        {
          ws_indices_[PELEC] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Pv1eSignalInputs::qgen>())
        {
          ws_indices_[QGEN] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Pv1eSignalInputs::vref>())
        {
          ws_indices_[VREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Pv1eSignalInputs::qref>())
        {
          ws_indices_[QREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Pv1eSignalInputs::pfaref>())
        {
          ws_indices_[PFAREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Pv1eSignalInputs::pref>())
        {
          ws_indices_[PREF] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Pv1e<scalar_type, index_type>::evaluateResidual()
      {
        const auto PELEC  = static_cast<size_t>(Pv1eExternalVariables::PELEC);
        const auto QGEN   = static_cast<size_t>(Pv1eExternalVariables::QGEN);
        const auto VREF   = static_cast<size_t>(Pv1eExternalVariables::VREF);
        const auto QREF   = static_cast<size_t>(Pv1eExternalVariables::QREF);
        const auto PFAREF = static_cast<size_t>(Pv1eExternalVariables::PFAREF);
        const auto PREF   = static_cast<size_t>(Pv1eExternalVariables::PREF);

        auto* ws = ws_.getData();

        ws[PELEC]  = pelec_set_;
        ws[QGEN]   = qgen_set_;
        ws[VREF]   = vref_set_;
        ws[QREF]   = qref_set_;
        ws[PFAREF] = pfaref_set_;
        ws[PREF]   = pref_set_;

        if (auto port = ports_.in.template get<Pv1eSignalInputs::pelec>())
        {
          ws[PELEC] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Pv1eSignalInputs::qgen>())
        {
          ws[QGEN] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Pv1eSignalInputs::vref>())
        {
          ws[VREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Pv1eSignalInputs::qref>())
        {
          ws[QREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Pv1eSignalInputs::pfaref>())
        {
          ws[PFAREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Pv1eSignalInputs::pref>())
        {
          ws[PREF] = port.readSignal();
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
      const Model::VariableMonitorBase* Pv1e<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Pv1e<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto VQ    = static_cast<size_t>(Pv1eInternalVariables::VQ);
        const auto IQ    = static_cast<size_t>(Pv1eInternalVariables::IQ);
        const auto XP    = static_cast<size_t>(Pv1eInternalVariables::XP);
        const auto VM    = static_cast<size_t>(Pv1eInternalVariables::VM);
        const auto XI    = static_cast<size_t>(Pv1eInternalVariables::XI);
        const auto QORD  = static_cast<size_t>(Pv1eInternalVariables::QORD);
        const auto PM    = static_cast<size_t>(Pv1eInternalVariables::PM);
        const auto VQD   = static_cast<size_t>(Pv1eInternalVariables::VQD);
        const auto VERR  = static_cast<size_t>(Pv1eInternalVariables::VERR);
        const auto QCMD  = static_cast<size_t>(Pv1eInternalVariables::QCMD);
        const auto IREM  = static_cast<size_t>(Pv1eInternalVariables::IREM);
        const auto IQMX  = static_cast<size_t>(Pv1eInternalVariables::IQMX);
        const auto IPMX  = static_cast<size_t>(Pv1eInternalVariables::IPMX);
        const auto IPCMD = static_cast<size_t>(Pv1eInternalVariables::IPCMD);
        const auto IQCMD = static_cast<size_t>(Pv1eInternalVariables::IQCMD);

        const auto PELEC  = static_cast<size_t>(Pv1eExternalVariables::PELEC);
        const auto QGEN   = static_cast<size_t>(Pv1eExternalVariables::QGEN);
        const auto VREF   = static_cast<size_t>(Pv1eExternalVariables::VREF);
        const auto QREF   = static_cast<size_t>(Pv1eExternalVariables::QREF);
        const auto PFAREF = static_cast<size_t>(Pv1eExternalVariables::PFAREF);
        const auto PREF   = static_cast<size_t>(Pv1eExternalVariables::PREF);

        const ScalarT vq    = y[VQ];
        const ScalarT iq    = y[IQ];
        const ScalarT xp    = y[XP];
        const ScalarT vm    = y[VM];
        const ScalarT xi    = y[XI];
        const ScalarT qord  = y[QORD];
        const ScalarT pm    = y[PM];
        const ScalarT vqd   = y[VQD];
        const ScalarT verr  = y[VERR];
        const ScalarT qcmd  = y[QCMD];
        const ScalarT irem  = y[IREM];
        const ScalarT iqmx  = y[IQMX];
        const ScalarT ipmx  = y[IPMX];
        const ScalarT ipcmd = y[IPCMD];
        const ScalarT iqcmd = y[IQCMD];

        const ScalarT vq_dot   = yp[VQ];
        const ScalarT iq_dot   = yp[IQ];
        const ScalarT xp_dot   = yp[XP];
        const ScalarT vm_dot   = yp[VM];
        const ScalarT xi_dot   = yp[XI];
        const ScalarT qord_dot = yp[QORD];
        const ScalarT pm_dot   = yp[PM];
        const ScalarT vqd_dot  = yp[VQD];

        const ScalarT pelec  = this->toComponentBase(ws[PELEC]);
        const ScalarT qgen   = this->toComponentBase(ws[QGEN]);
        const ScalarT vref   = ws[VREF];
        const ScalarT qref   = this->toComponentBase(ws[QREF]);
        const ScalarT pfaref = ws[PFAREF];
        const ScalarT pref   = this->toComponentBase(ws[PREF]);

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);

        const ScalarT ip     = this->toComponentBase(ipcmd);
        const ScalarT ifirst = Math::clamp(iq + pprio_ * (ip - iq), -ImaxTD_, ImaxTD_);
        const ScalarT awake  = Math::above(ec, Vfrz_);

        f[VQ]    = -vq_dot + Math::antiwindup(vq, Kqi_ * (qcmd - qgen), Vmin_, Vmax_);
        f[IQ]    = -iq_dot + Math::min(Math::max(Kvi_ * (vq - ec), (-iqmx - iq) / TIME_CONSTANT_MINIMUM), (iqmx - iq) / TIME_CONSTANT_MINIMUM);
        f[XP]    = -xp_dot + awake * (Kpv_ * Fn_ * verr - xp) / Tv_;
        f[VM]    = -vm_dot + (ec - vm) / Tr_;
        f[XI]    = -xi_dot + var_on_ * awake * Kiv_ * Fn_ * verr;
        f[QORD]  = -qord_dot + (Math::clamp(xi + xp, Qmin_, Qmax_) - qord) / Tc_;
        f[PM]    = -pm_dot + (pelec - pm) / Tpwr_;
        f[VQD]   = -vqd_dot + (Kqd_ * qgen - vqd) / Tlpqd_;
        f[VERR]  = -verr + Math::clamp(vref - vm - vqd, VerMn_, VerMx_);
        f[QCMD]  = -qcmd + Math::clamp(var_on_ * qord + pfa_on_ * pm * std::tan(pfaref) + qref_on_ * qref, Qmin_, Qmax_);
        f[IREM]  = -irem + std::sqrt(Math::max(ImaxTD_ * ImaxTD_ - ifirst * ifirst, ZERO<RealT>));
        f[IQMX]  = -iqmx + Iqlim_ + pprio_ * (Math::min(irem, Iqlim_) - Iqlim_);
        f[IPMX]  = -ipmx + Iplim_ + (ONE<RealT> - pprio_) * (Math::min(irem, Iplim_) - Iplim_);
        f[IPCMD] = -this->toComponentBase(ipcmd) + Math::min(pref / Math::max(ec, Vtmin_), ipmx);
        f[IQCMD] = -this->toComponentBase(iqcmd) + iq;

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
      typename Pv1e<scalar_type, index_type>::RealT Pv1e<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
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
      typename Pv1e<scalar_type, index_type>::RealT Pv1e<scalar_type, index_type>::inverseRamp(RealT value) const
      {
        const RealT mu = Math::MU<RealT>;
        return value + std::log(-std::expm1(-mu * value)) / mu;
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
      typename Pv1e<scalar_type, index_type>::RealT Pv1e<scalar_type, index_type>::inverseMin(RealT value, RealT other, RealT on) const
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
      void Pv1e<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Pv1e");

        mva_    = reader.readReal(Params::mva).value_or(mva_);
        varflg_ = reader.readInteger(Params::varflg).value_or(varflg_);
        Kqi_    = reader.readReal(Params::Kqi).value_or(Kqi_);
        Kvi_    = reader.readReal(Params::Kvi).value_or(Kvi_);
        Vmax_   = reader.readReal(Params::Vmax).value_or(Vmax_);
        Vmin_   = reader.readReal(Params::Vmin).value_or(Vmin_);
        Qmax_   = reader.readReal(Params::Qmax).value_or(Qmax_);
        Qmin_   = reader.readReal(Params::Qmin).value_or(Qmin_);
        Tr_     = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Tc_     = reader.readNonNegative(Params::Tc).value_or(Tc_);
        Kpv_    = reader.readReal(Params::Kpv).value_or(Kpv_);
        Kiv_    = reader.readReal(Params::Kiv).value_or(Kiv_);
        pfaflg_ = reader.readBool(Params::pfaflg).value_or(pfaflg_);
        Fn_     = reader.readReal(Params::Fn).value_or(Fn_);
        Tv_     = reader.readNonNegative(Params::Tv).value_or(Tv_);
        Tpwr_   = reader.readNonNegative(Params::Tpwr).value_or(Tpwr_);
        Iphl_   = reader.readReal(Params::Iphl).value_or(Iphl_);
        Iqhl_   = reader.readReal(Params::Iqhl).value_or(Iqhl_);
        Pqflag_ = reader.readBool(Params::Pqflag).value_or(Pqflag_);
        Kqd_    = reader.readReal(Params::Kqd).value_or(Kqd_);
        Tlpqd_  = reader.readNonNegative(Params::Tlpqd).value_or(Tlpqd_);
        VerMn_  = reader.readReal(Params::VerMn).value_or(VerMn_);
        VerMx_  = reader.readReal(Params::VerMx).value_or(VerMx_);
        Vfrz_   = reader.readNonNegative(Params::Vfrz).value_or(Vfrz_);
        ImaxTD_ = reader.readReal(Params::ImaxTD).value_or(ImaxTD_);
        Viqlim_ = reader.readReal(Params::Viqlim).value_or(Viqlim_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Pv1e<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::ipcmd, [this]
                      { return y_.getData()[static_cast<size_t>(Pv1eInternalVariables::IPCMD)]; });
        monitor_->set(Variable::iqcmd, [this]
                      { return y_.getData()[static_cast<size_t>(Pv1eInternalVariables::IQCMD)]; });
        monitor_->set(Variable::qcmd, [this]
                      { return y_.getData()[static_cast<size_t>(Pv1eInternalVariables::QCMD)]; });
        monitor_->set(Variable::vmeas, [this]
                      { return y_.getData()[static_cast<size_t>(Pv1eInternalVariables::VM)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Pv1e<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Pv1e: Tr, Tc, Tv, Tpwr, and Tlpqd below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Pv1e<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tr_ < TIME_CONSTANT_MINIMUM || Tc_ < TIME_CONSTANT_MINIMUM || Tv_ < TIME_CONSTANT_MINIMUM || Tpwr_ < TIME_CONSTANT_MINIMUM || Tlpqd_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tr_    = std::max(Tr_, TIME_CONSTANT_MINIMUM);
        Tc_    = std::max(Tc_, TIME_CONSTANT_MINIMUM);
        Tv_    = std::max(Tv_, TIME_CONSTANT_MINIMUM);
        Tpwr_  = std::max(Tpwr_, TIME_CONSTANT_MINIMUM);
        Tlpqd_ = std::max(Tlpqd_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        if (varflg_ == 1)
        {
          var_on_ = ONE<RealT>;
        }
        if (varflg_ == 0 && pfaflg_)
        {
          pfa_on_ = ONE<RealT>;
        }
        qref_on_ = ONE<RealT> - var_on_ - pfa_on_;
        if (Pqflag_)
        {
          pprio_ = ONE<RealT>;
        }
        Iqlim_ = std::min(std::min(Iqhl_, Viqlim_), ImaxTD_);
        Iplim_ = std::min(Iphl_, ImaxTD_);
        Vtmin_ = static_cast<RealT>(0.01);
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Pv1e<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Pv1e<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
