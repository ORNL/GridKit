/**
 * @file EwtgfcImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the EWTGFC electrical control model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/EWTGFC/Ewtgfc.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/EWTGFC/EwtgfcData.hpp>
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
       * @brief Construct a EWTGFC electrical control from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Ewtgfc<scalar_type, index_type>::Ewtgfc(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<EwtgfcInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Ewtgfc<scalar_type, index_type>::~Ewtgfc()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Ewtgfc<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Ewtgfc<scalar_type, index_type>::allocate()
      {
        const auto PDBR  = static_cast<size_t>(EwtgfcInternalVariables::PDBR);
        const auto IQCMD = static_cast<size_t>(EwtgfcInternalVariables::IQCMD);
        const auto IPCMD = static_cast<size_t>(EwtgfcInternalVariables::IPCMD);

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

        const auto signal_size = Utilities::enum_size<EwtgfcExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<EwtgfcSignalOutputs::iqcmd>())
        {
          port.link(&y[IQCMD], &(this->getVariableIndex(static_cast<IdxT>(IQCMD))));
        }
        if (auto port = ports_.out.template get<EwtgfcSignalOutputs::ipcmd>())
        {
          port.link(&y[IPCMD], &(this->getVariableIndex(static_cast<IdxT>(IPCMD))));
        }
        if (auto port = ports_.out.template get<EwtgfcSignalOutputs::pdbr>())
        {
          port.link(&y[PDBR], &(this->getVariableIndex(static_cast<IdxT>(PDBR))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the EWTGFC configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Ewtgfc<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Ewtgfc");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(varflg_ == 0 || varflg_ == 1 || varflg_ == static_cast<IdxT>(-1), "varflg must be -1, 0 or 1");
        checks.check(Kvi_ > ZERO<RealT>, "Kvi must be positive");
        checks.check(Fn_ > ZERO<RealT>, "Fn must be positive");
        checks.check(Vmin_ < Vmax_, "Vmin must be less than Vmax");
        checks.check(Qmin_ < Qmax_ && Qmax_ > ZERO<RealT>, "Qmax must be positive and exceed Qmin");
        checks.check(Iphl_ > ZERO<RealT> && Iqhl_ > ZERO<RealT>, "Iphl and Iqhl must be positive");
        checks.check(Ebst_ > ZERO<RealT>, "Ebst must be positive");
        checks.check(VerMn_ < ZERO<RealT> && VerMx_ > ZERO<RealT>, "VerMn must be negative and VerMx positive");
        checks.check(ports_.out.template get<EwtgfcSignalOutputs::iqcmd>().connected(), "iqcmd output signal must be assigned");
        checks.check(ports_.out.template get<EwtgfcSignalOutputs::ipcmd>().connected(), "ipcmd output signal must be assigned");
        checks.check(ports_.in.template get<EwtgfcSignalInputs::pelec>().connected(), "pelec input signal must be assigned");
        checks.check(ports_.in.template get<EwtgfcSignalInputs::qelec>().connected(), "qelec input signal must be assigned");

        auto check_attached_signal = [&]<EwtgfcSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<EwtgfcSignalInputs::pelec>("pelec");
        check_attached_signal.template operator()<EwtgfcSignalInputs::qelec>("qelec");
        check_attached_signal.template operator()<EwtgfcSignalInputs::vref>("vref");
        check_attached_signal.template operator()<EwtgfcSignalInputs::qref>("qref");
        check_attached_signal.template operator()<EwtgfcSignalInputs::pfaref>("pfaref");
        check_attached_signal.template operator()<EwtgfcSignalInputs::qext>("qext");
        check_attached_signal.template operator()<EwtgfcSignalInputs::pord>("pord");

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Ewtgfc<scalar_type, index_type>::initialize()
      {
        const auto VQ    = static_cast<size_t>(EwtgfcInternalVariables::VQ);
        const auto IQ    = static_cast<size_t>(EwtgfcInternalVariables::IQ);
        const auto XPV   = static_cast<size_t>(EwtgfcInternalVariables::XPV);
        const auto VM    = static_cast<size_t>(EwtgfcInternalVariables::VM);
        const auto XIV   = static_cast<size_t>(EwtgfcInternalVariables::XIV);
        const auto QORD  = static_cast<size_t>(EwtgfcInternalVariables::QORD);
        const auto PM    = static_cast<size_t>(EwtgfcInternalVariables::PM);
        const auto QF    = static_cast<size_t>(EwtgfcInternalVariables::QF);
        const auto EDBR  = static_cast<size_t>(EwtgfcInternalVariables::EDBR);
        const auto PDBR  = static_cast<size_t>(EwtgfcInternalVariables::PDBR);
        const auto QCMD  = static_cast<size_t>(EwtgfcInternalVariables::QCMD);
        const auto ICIRC = static_cast<size_t>(EwtgfcInternalVariables::ICIRC);
        const auto IQMAX = static_cast<size_t>(EwtgfcInternalVariables::IQMAX);
        const auto IPMAX = static_cast<size_t>(EwtgfcInternalVariables::IPMAX);
        const auto IQCMD = static_cast<size_t>(EwtgfcInternalVariables::IQCMD);
        const auto IPCMD = static_cast<size_t>(EwtgfcInternalVariables::IPCMD);

        if (!this->verifyAndLog())
        {
          Log::error() << "Ewtgfc: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const ScalarT ec = std::sqrt(Vr() * Vr() + Vi() * Vi());
        const ScalarT iqcmd{iqcmd_};
        const ScalarT ipcmd{ipcmd_};
        const ScalarT pelec{this->toComponentBase(pelec_)};
        const ScalarT qelec{this->toComponentBase(qelec_)};
        const ScalarT vref{vref_};

        const ScalarT ev  = Math::clamp(vref - Kqd_ * qelec - ec, VerMn_, VerMx_) / Fn_;
        const ScalarT xpv = Kpv_ * ev;

        ScalarT angle{ZERO<RealT>};
        if (pelec > ZERO<RealT>)
        {
          angle = std::atan(qelec / pelec);
        }

        const ScalarT iq    = this->toComponentBase(iqcmd);
        const ScalarT ih    = pq_on_ * this->toComponentBase(ipcmd) + (ONE<RealT> - pq_on_) * iq;
        const ScalarT icirc = sqrtramp((ImaxTD_ - ih) * (ImaxTD_ + ih));
        const ScalarT iqv   = Viqlim_ + Math::linseg(ec, ZERO<RealT>, ONE<RealT>, Qmax_ - Viqlim_);

        y[VQ]    = ec;
        y[IQ]    = iq;
        y[XPV]   = xpv;
        y[VM]    = ec;
        y[XIV]   = qelec;
        y[QORD]  = Math::clamp(xpv + qelec, Qmin_, Qmax_);
        y[PM]    = pelec;
        y[QF]    = qelec;
        y[EDBR]  = ZERO<RealT>;
        y[PDBR]  = pdbr_;
        y[QCMD]  = qelec;
        y[ICIRC] = icirc;
        y[IQMAX] = Math::min(Math::min(pq_on_ * icirc + (ONE<RealT> - pq_on_) * ImaxTD_, Iqhl_), iqv);
        y[IPMAX] = Math::min(pq_on_ * ImaxTD_ + (ONE<RealT> - pq_on_) * icirc, Iphl_);
        y[IQCMD] = iqcmd_;
        y[IPCMD] = ipcmd_;

        ports_.in.template get<EwtgfcSignalInputs::pelec>().writeValue(ScalarT{pelec_});
        ports_.in.template get<EwtgfcSignalInputs::qelec>().writeValue(ScalarT{qelec_});
        ports_.in.template get<EwtgfcSignalInputs::vref>().writeValue(ScalarT{vref_});
        ports_.in.template get<EwtgfcSignalInputs::qref>().writeValue(ScalarT{qref_});
        ports_.in.template get<EwtgfcSignalInputs::pfaref>().writeValue(ScalarT{pfaref_});
        ports_.in.template get<EwtgfcSignalInputs::qext>().writeValue(ScalarT{qext_});
        ports_.in.template get<EwtgfcSignalInputs::pord>().writeValue(ScalarT{pord_});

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
      int Ewtgfc<scalar_type, index_type>::tagDifferentiable()
      {
        const auto VQ   = static_cast<size_t>(EwtgfcInternalVariables::VQ);
        const auto IQ   = static_cast<size_t>(EwtgfcInternalVariables::IQ);
        const auto XPV  = static_cast<size_t>(EwtgfcInternalVariables::XPV);
        const auto VM   = static_cast<size_t>(EwtgfcInternalVariables::VM);
        const auto XIV  = static_cast<size_t>(EwtgfcInternalVariables::XIV);
        const auto QORD = static_cast<size_t>(EwtgfcInternalVariables::QORD);
        const auto PM   = static_cast<size_t>(EwtgfcInternalVariables::PM);
        const auto QF   = static_cast<size_t>(EwtgfcInternalVariables::QF);
        const auto EDBR = static_cast<size_t>(EwtgfcInternalVariables::EDBR);
        const auto PDBR = static_cast<size_t>(EwtgfcInternalVariables::PDBR);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VQ]   = true;
        tag_[IQ]   = true;
        tag_[XPV]  = true;
        tag_[VM]   = true;
        tag_[XIV]  = true;
        tag_[QORD] = true;
        tag_[PM]   = true;
        tag_[QF]   = true;
        tag_[EDBR] = true;
        tag_[PDBR] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Ewtgfc<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Ewtgfc<scalar_type, index_type>::setSignalIndices()
      {
        const auto PELEC  = static_cast<size_t>(EwtgfcExternalVariables::PELEC);
        const auto QELEC  = static_cast<size_t>(EwtgfcExternalVariables::QELEC);
        const auto VREF   = static_cast<size_t>(EwtgfcExternalVariables::VREF);
        const auto QREF   = static_cast<size_t>(EwtgfcExternalVariables::QREF);
        const auto PFAREF = static_cast<size_t>(EwtgfcExternalVariables::PFAREF);
        const auto QEXT   = static_cast<size_t>(EwtgfcExternalVariables::QEXT);
        const auto PORD   = static_cast<size_t>(EwtgfcExternalVariables::PORD);

        ws_indices_[PELEC]  = ports_.in.template get<EwtgfcSignalInputs::pelec>().signalVariableIndex();
        ws_indices_[QELEC]  = ports_.in.template get<EwtgfcSignalInputs::qelec>().signalVariableIndex();
        ws_indices_[VREF]   = ports_.in.template get<EwtgfcSignalInputs::vref>().signalVariableIndex();
        ws_indices_[QREF]   = ports_.in.template get<EwtgfcSignalInputs::qref>().signalVariableIndex();
        ws_indices_[PFAREF] = ports_.in.template get<EwtgfcSignalInputs::pfaref>().signalVariableIndex();
        ws_indices_[QEXT]   = ports_.in.template get<EwtgfcSignalInputs::qext>().signalVariableIndex();
        ws_indices_[PORD]   = ports_.in.template get<EwtgfcSignalInputs::pord>().signalVariableIndex();

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Ewtgfc<scalar_type, index_type>::evaluateResidual()
      {
        const auto PELEC  = static_cast<size_t>(EwtgfcExternalVariables::PELEC);
        const auto QELEC  = static_cast<size_t>(EwtgfcExternalVariables::QELEC);
        const auto VREF   = static_cast<size_t>(EwtgfcExternalVariables::VREF);
        const auto QREF   = static_cast<size_t>(EwtgfcExternalVariables::QREF);
        const auto PFAREF = static_cast<size_t>(EwtgfcExternalVariables::PFAREF);
        const auto QEXT   = static_cast<size_t>(EwtgfcExternalVariables::QEXT);
        const auto PORD   = static_cast<size_t>(EwtgfcExternalVariables::PORD);

        auto* ws = ws_.getData();

        ws[PELEC]  = ports_.in.template get<EwtgfcSignalInputs::pelec>().readSignal();
        ws[QELEC]  = ports_.in.template get<EwtgfcSignalInputs::qelec>().readSignal();
        ws[VREF]   = ports_.in.template get<EwtgfcSignalInputs::vref>().readSignal();
        ws[QREF]   = ports_.in.template get<EwtgfcSignalInputs::qref>().readSignal();
        ws[PFAREF] = ports_.in.template get<EwtgfcSignalInputs::pfaref>().readSignal();
        ws[QEXT]   = ports_.in.template get<EwtgfcSignalInputs::qext>().readSignal();
        ws[PORD]   = ports_.in.template get<EwtgfcSignalInputs::pord>().readSignal();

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
      const Model::VariableMonitorBase* Ewtgfc<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Ewtgfc<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto VQ    = static_cast<size_t>(EwtgfcInternalVariables::VQ);
        const auto IQ    = static_cast<size_t>(EwtgfcInternalVariables::IQ);
        const auto XPV   = static_cast<size_t>(EwtgfcInternalVariables::XPV);
        const auto VM    = static_cast<size_t>(EwtgfcInternalVariables::VM);
        const auto XIV   = static_cast<size_t>(EwtgfcInternalVariables::XIV);
        const auto QORD  = static_cast<size_t>(EwtgfcInternalVariables::QORD);
        const auto PM    = static_cast<size_t>(EwtgfcInternalVariables::PM);
        const auto QF    = static_cast<size_t>(EwtgfcInternalVariables::QF);
        const auto EDBR  = static_cast<size_t>(EwtgfcInternalVariables::EDBR);
        const auto PDBR  = static_cast<size_t>(EwtgfcInternalVariables::PDBR);
        const auto QCMD  = static_cast<size_t>(EwtgfcInternalVariables::QCMD);
        const auto ICIRC = static_cast<size_t>(EwtgfcInternalVariables::ICIRC);
        const auto IQMAX = static_cast<size_t>(EwtgfcInternalVariables::IQMAX);
        const auto IPMAX = static_cast<size_t>(EwtgfcInternalVariables::IPMAX);
        const auto IQCMD = static_cast<size_t>(EwtgfcInternalVariables::IQCMD);
        const auto IPCMD = static_cast<size_t>(EwtgfcInternalVariables::IPCMD);

        const auto PELEC  = static_cast<size_t>(EwtgfcExternalVariables::PELEC);
        const auto QELEC  = static_cast<size_t>(EwtgfcExternalVariables::QELEC);
        const auto VREF   = static_cast<size_t>(EwtgfcExternalVariables::VREF);
        const auto QREF   = static_cast<size_t>(EwtgfcExternalVariables::QREF);
        const auto PFAREF = static_cast<size_t>(EwtgfcExternalVariables::PFAREF);
        const auto QEXT   = static_cast<size_t>(EwtgfcExternalVariables::QEXT);
        const auto PORD   = static_cast<size_t>(EwtgfcExternalVariables::PORD);

        const ScalarT vq    = y[VQ];
        const ScalarT iq    = y[IQ];
        const ScalarT xpv   = y[XPV];
        const ScalarT vm    = y[VM];
        const ScalarT xiv   = y[XIV];
        const ScalarT qord  = y[QORD];
        const ScalarT pm    = y[PM];
        const ScalarT qf    = y[QF];
        const ScalarT edbr  = y[EDBR];
        const ScalarT pdbr  = y[PDBR];
        const ScalarT qcmd  = y[QCMD];
        const ScalarT icirc = y[ICIRC];
        const ScalarT iqmax = y[IQMAX];
        const ScalarT ipmax = y[IPMAX];
        const ScalarT iqcmd = y[IQCMD];
        const ScalarT ipcmd = y[IPCMD];

        const ScalarT vq_dot   = yp[VQ];
        const ScalarT iq_dot   = yp[IQ];
        const ScalarT xpv_dot  = yp[XPV];
        const ScalarT vm_dot   = yp[VM];
        const ScalarT xiv_dot  = yp[XIV];
        const ScalarT qord_dot = yp[QORD];
        const ScalarT pm_dot   = yp[PM];
        const ScalarT qf_dot   = yp[QF];
        const ScalarT edbr_dot = yp[EDBR];
        const ScalarT pdbr_dot = yp[PDBR];

        const ScalarT pelec  = this->toComponentBase(ws[PELEC]);
        const ScalarT qelec  = this->toComponentBase(ws[QELEC]);
        const ScalarT vref   = ws[VREF];
        const ScalarT qref   = this->toComponentBase(ws[QREF]);
        const ScalarT pfaref = ws[PFAREF];
        const ScalarT qext   = this->toComponentBase(ws[QEXT]);
        const ScalarT pord   = this->toComponentBase(ws[PORD]);

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);

        const ScalarT ev   = Math::clamp(vref - Kqd_ * qf - vm, VerMn_, VerMx_) / Fn_;
        const ScalarT thaw = Math::above(ec, Vfrz_);
        const ScalarT ih   = pq_on_ * this->toComponentBase(ipcmd) + (ONE<RealT> - pq_on_) * iq;
        const ScalarT iqv  = Viqlim_ + Math::linseg(ec, ZERO<RealT>, ONE<RealT>, Qmax_ - Viqlim_);
        const ScalarT udbr = pord - pelec - Kdbr_ * (Math::ramp(edbr - Ebst_) - Erest_);

        f[VQ]    = -vq_dot + Math::antiwindup(vq, Kqi_ * (qcmd - qelec), Vmin_, Vmax_);
        f[IQ]    = -iq_dot + Math::max(Math::min(Kvi_ * (vq - ec), (iqmax - iq) / TIME_CONSTANT_MINIMUM), (-iqmax - iq) / TIME_CONSTANT_MINIMUM);
        f[XPV]   = -xpv_dot + (Kpv_ * ev - xpv) / Tv_;
        f[VM]    = -vm_dot + (ec - vm) / Tr_;
        f[XIV]   = -xiv_dot + plant_on_ * Kiv_ * thaw * ev;
        f[QORD]  = -qord_dot + (Math::clamp(xpv + xiv, Qmin_, Qmax_) - qord) / Tc_;
        f[PM]    = -pm_dot + (pelec - pm) / Tp_;
        f[QF]    = -qf_dot + (qelec - qf) / Tlpqd_;
        f[EDBR]  = -edbr_dot + this->toComponentBase(pdbr);
        f[PDBR]  = -pdbr_dot + (this->toSystemBase(udbr * Math::inside(udbr, ZERO<RealT>, ONE<RealT>) + Math::above(udbr, ONE<RealT>)) - pdbr) / TIME_CONSTANT_MINIMUM;
        f[QCMD]  = -qcmd + Math::clamp(qset_on_ * qref + plant_on_ * qord + pf_on_ * pm * std::tan(pfaref) + ext_on_ * qext, Qmin_, Qmax_);
        f[ICIRC] = -icirc + sqrtramp((ImaxTD_ - ih) * (ImaxTD_ + ih));
        f[IQMAX] = -iqmax + Math::min(Math::min(pq_on_ * icirc + (ONE<RealT> - pq_on_) * ImaxTD_, Iqhl_), iqv);
        f[IPMAX] = -ipmax + Math::min(pq_on_ * ImaxTD_ + (ONE<RealT> - pq_on_) * icirc, Iphl_);
        f[IQCMD] = -this->toComponentBase(iqcmd) + iq;
        f[IPCMD] = -this->toComponentBase(ipcmd) + Math::min(pord / Math::max(ec, Vdiv_), ipmax);

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Smooth nonnegative square root
       *
       * Differentiable where the current circle closes.
       *
       * @param[in] x Argument.
       * @return Square root of the positive part of @p x.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Ewtgfc<scalar_type, index_type>::sqrtramp(ScalarT x)
      {
        const RealT   width  = ONE<RealT> / Math::MU<RealT>;
        const RealT   knee   = static_cast<RealT>(1.0e-6);
        const ScalarT hinged = HALF<RealT> * (x + std::sqrt(x * x + knee * knee));
        return hinged / std::sqrt(hinged + width * width);
      }

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Ewtgfc<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Ewtgfc");
        const Model::ParameterReader    reader(data, "Ewtgfc");

        iqcmd_  = initial_values.readReal(InitialValue::iqcmd).value_or(iqcmd_);
        ipcmd_  = initial_values.readReal(InitialValue::ipcmd).value_or(ipcmd_);
        pdbr_   = initial_values.readReal(InitialValue::pdbr).value_or(pdbr_);
        pelec_  = initial_values.readReal(InitialValue::pelec).value_or(pelec_);
        qelec_  = initial_values.readReal(InitialValue::qelec).value_or(qelec_);
        vref_   = initial_values.readReal(InitialValue::vref).value_or(vref_);
        qref_   = initial_values.readReal(InitialValue::qref).value_or(qref_);
        pfaref_ = initial_values.readReal(InitialValue::pfaref).value_or(pfaref_);
        qext_   = initial_values.readReal(InitialValue::qext).value_or(qext_);
        pord_   = initial_values.readReal(InitialValue::pord).value_or(pord_);

        mva_    = reader.readReal(Params::mva).value_or(mva_);
        varflg_ = reader.readInteger(Params::varflg).value_or(varflg_);
        Kqi_    = reader.readNonNegative(Params::Kqi).value_or(Kqi_);
        Kvi_    = reader.readReal(Params::Kvi).value_or(Kvi_);
        Vmax_   = reader.readReal(Params::Vmax).value_or(Vmax_);
        Vmin_   = reader.readReal(Params::Vmin).value_or(Vmin_);
        Qmax_   = reader.readReal(Params::Qmax).value_or(Qmax_);
        Qmin_   = reader.readReal(Params::Qmin).value_or(Qmin_);
        Tr_     = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Tc_     = reader.readNonNegative(Params::Tc).value_or(Tc_);
        Kpv_    = reader.readNonNegative(Params::Kpv).value_or(Kpv_);
        Kiv_    = reader.readNonNegative(Params::Kiv).value_or(Kiv_);
        pfaflg_ = reader.readBool(Params::pfaflg).value_or(pfaflg_);
        Fn_     = reader.readReal(Params::Fn).value_or(Fn_);
        Tv_     = reader.readNonNegative(Params::Tv).value_or(Tv_);
        Tp_     = reader.readNonNegative(Params::Tp).value_or(Tp_);
        Iphl_   = reader.readReal(Params::Iphl).value_or(Iphl_);
        Iqhl_   = reader.readReal(Params::Iqhl).value_or(Iqhl_);
        Pqflag_ = reader.readBool(Params::Pqflag).value_or(Pqflag_);
        Kdbr_   = reader.readNonNegative(Params::Kdbr).value_or(Kdbr_);
        Ebst_   = reader.readReal(Params::Ebst).value_or(Ebst_);
        Kqd_    = reader.readNonNegative(Params::Kqd).value_or(Kqd_);
        Tlpqd_  = reader.readNonNegative(Params::Tlpqd).value_or(Tlpqd_);
        VerMn_  = reader.readReal(Params::VerMn).value_or(VerMn_);
        VerMx_  = reader.readReal(Params::VerMx).value_or(VerMx_);
        Vfrz_   = reader.readNonNegative(Params::Vfrz).value_or(Vfrz_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Ewtgfc<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::iqcmd, [this]
                      { return y_.getData()[static_cast<size_t>(EwtgfcInternalVariables::IQCMD)]; });
        monitor_->set(Variable::ipcmd, [this]
                      { return y_.getData()[static_cast<size_t>(EwtgfcInternalVariables::IPCMD)]; });
        monitor_->set(Variable::qcmd, [this]
                      { return y_.getData()[static_cast<size_t>(EwtgfcInternalVariables::QCMD)]; });
        monitor_->set(Variable::vqref, [this]
                      { return y_.getData()[static_cast<size_t>(EwtgfcInternalVariables::VQ)]; });
        monitor_->set(Variable::pdbr, [this]
                      { return y_.getData()[static_cast<size_t>(EwtgfcInternalVariables::PDBR)]; });
        monitor_->set(Variable::edbr, [this]
                      { return y_.getData()[static_cast<size_t>(EwtgfcInternalVariables::EDBR)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Ewtgfc<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Ewtgfc: Tr, Tc, Tv, Tp, and Tlpqd below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Ewtgfc<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tr_ < TIME_CONSTANT_MINIMUM || Tc_ < TIME_CONSTANT_MINIMUM || Tv_ < TIME_CONSTANT_MINIMUM || Tp_ < TIME_CONSTANT_MINIMUM || Tlpqd_ < TIME_CONSTANT_MINIMUM)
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
        Tp_    = std::max(Tp_, TIME_CONSTANT_MINIMUM);
        Tlpqd_ = std::max(Tlpqd_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        if (varflg_ == 1)
        {
          plant_on_ = ONE<RealT>;
        }
        if (varflg_ == static_cast<IdxT>(-1))
        {
          ext_on_ = ONE<RealT>;
        }
        if (varflg_ == 0 && pfaflg_)
        {
          pf_on_ = ONE<RealT>;
        }
        if (varflg_ == 0 && !pfaflg_)
        {
          qset_on_ = ONE<RealT>;
        }
        if (Pqflag_)
        {
          pq_on_ = ONE<RealT>;
        }
        ImaxTD_ = static_cast<RealT>(1.7);
        Viqlim_ = static_cast<RealT>(1.6);
        Erest_  = Math::ramp(-Ebst_);
        Vdiv_   = static_cast<RealT>(0.01);
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Ewtgfc<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Ewtgfc<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
