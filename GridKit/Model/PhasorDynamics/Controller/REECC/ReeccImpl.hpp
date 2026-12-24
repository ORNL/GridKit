/**
 * @file ReeccImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the REECC electrical control model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REECC/Reecc.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REECC/ReeccData.hpp>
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
       * @brief Construct a REECC electrical control from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Reecc<scalar_type, index_type>::Reecc(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<ReeccInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Reecc<scalar_type, index_type>::~Reecc()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Reecc<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Reecc<scalar_type, index_type>::allocate()
      {
        const auto IQCMD = static_cast<size_t>(ReeccInternalVariables::IQCMD);
        const auto IPCMD = static_cast<size_t>(ReeccInternalVariables::IPCMD);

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

        const auto signal_size = Utilities::enum_size<ReeccExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<ReeccSignalOutputs::iqcmd>())
        {
          port.link(&y[IQCMD], &(this->getVariableIndex(static_cast<IdxT>(IQCMD))));
        }
        if (auto port = ports_.out.template get<ReeccSignalOutputs::ipcmd>())
        {
          port.link(&y[IPCMD], &(this->getVariableIndex(static_cast<IdxT>(IPCMD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the REECC configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Reecc<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Reecc");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "MVABase must be positive");
        checks.check(Vdip_ < Vup_, "Vdip must be less than Vup");
        checks.check(dbd1_ <= ZERO<RealT> && dbd2_ >= ZERO<RealT>, "dbd1 must be nonpositive and dbd2 nonnegative");
        checks.check(Iql1_ <= Iqh1_, "Iql1 must not exceed Iqh1");
        checks.check(Qmin_ < Qmax_, "Qmin must be less than Qmax");
        checks.check(Vmin_ < Vmax_, "Vmin must be less than Vmax");
        checks.check(dPmin_ < ZERO<RealT> && dPmax_ > ZERO<RealT>, "dPmin must be negative and dPmax positive");
        checks.check(Pmin_ < Pmax_, "Pmin must be less than Pmax");
        checks.check(Imax_ > ZERO<RealT>, "Imax must be positive");
        checks.check(SOCmin_ < SOCmax_ && SOCini_ >= SOCmin_ && SOCini_ <= SOCmax_, "SOCini must be between SOCmin and SOCmax, and SOCmin less than SOCmax");
        checks.check(vq1_ < vq2_ && vq2_ < vq3_ && vq3_ < vq4_, "vq1 to vq4 must be strictly increasing");
        checks.check(vp1_ < vp2_ && vp2_ < vp3_ && vp3_ < vp4_, "vp1 to vp4 must be strictly increasing");
        checks.check(ports_.out.template get<ReeccSignalOutputs::iqcmd>().connected(), "iqcmd output signal must be assigned");
        checks.check(ports_.out.template get<ReeccSignalOutputs::ipcmd>().connected(), "ipcmd output signal must be assigned");
        checks.check(ports_.in.template get<ReeccSignalInputs::pe>().connected(), "pe input signal must be assigned");
        checks.check(ports_.in.template get<ReeccSignalInputs::qgen>().connected(), "qgen input signal must be assigned");

        auto check_attached_signal = [&]<ReeccSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<ReeccSignalInputs::pe>("pe");
        check_attached_signal.template operator()<ReeccSignalInputs::qgen>("qgen");
        check_attached_signal.template operator()<ReeccSignalInputs::paux>("paux");
        check_attached_signal.template operator()<ReeccSignalInputs::qext>("qext");
        check_attached_signal.template operator()<ReeccSignalInputs::pfaref>("pfaref");
        check_attached_signal.template operator()<ReeccSignalInputs::pref>("pref");

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Reecc<scalar_type, index_type>::initialize()
      {
        const auto VM    = static_cast<size_t>(ReeccInternalVariables::VM);
        const auto PM    = static_cast<size_t>(ReeccInternalVariables::PM);
        const auto XPIQ  = static_cast<size_t>(ReeccInternalVariables::XPIQ);
        const auto XPIV  = static_cast<size_t>(ReeccInternalVariables::XPIV);
        const auto QV    = static_cast<size_t>(ReeccInternalVariables::QV);
        const auto PORD  = static_cast<size_t>(ReeccInternalVariables::PORD);
        const auto XSOC  = static_cast<size_t>(ReeccInternalVariables::XSOC);
        const auto IQINJ = static_cast<size_t>(ReeccInternalVariables::IQINJ);
        const auto QSEL  = static_cast<size_t>(ReeccInternalVariables::QSEL);
        const auto EQ    = static_cast<size_t>(ReeccInternalVariables::EQ);
        const auto VPIQ  = static_cast<size_t>(ReeccInternalVariables::VPIQ);
        const auto EV    = static_cast<size_t>(ReeccInternalVariables::EV);
        const auto IQTAB = static_cast<size_t>(ReeccInternalVariables::IQTAB);
        const auto IPTAB = static_cast<size_t>(ReeccInternalVariables::IPTAB);
        const auto ICIRC = static_cast<size_t>(ReeccInternalVariables::ICIRC);
        const auto IQMAX = static_cast<size_t>(ReeccInternalVariables::IQMAX);
        const auto IPMAX = static_cast<size_t>(ReeccInternalVariables::IPMAX);
        const auto IQRAW = static_cast<size_t>(ReeccInternalVariables::IQRAW);
        const auto IQCMD = static_cast<size_t>(ReeccInternalVariables::IQCMD);
        const auto IPCMD = static_cast<size_t>(ReeccInternalVariables::IPCMD);
        const auto SOC   = static_cast<size_t>(ReeccInternalVariables::SOC);

        if (!this->verifyAndLog())
        {
          Log::error() << "Reecc: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const ScalarT ec = std::sqrt(Vr() * Vr() + Vi() * Vi());
        const ScalarT iqcmd{iqcmd_};
        const ScalarT ipcmd{ipcmd_};
        const ScalarT pe{this->toComponentBase(pe_)};
        const ScalarT qgen{this->toComponentBase(qgen_)};
        const ScalarT paux{this->toComponentBase(paux_)};
        const ScalarT qext{qext_};
        const ScalarT pfaref{pfaref_};

        Vref_ = Vref0_;
        if (Vref0_ == ZERO<RealT>)
        {
          Vref_ = static_cast<RealT>(ec);
        }

        const ScalarT iqinj = Math::clamp(kqv_ * Math::deadband2(Vref_ - ec, dbd1_, dbd2_), Iql1_, Iqh1_);
        const ScalarT ih    = this->toComponentBase(pq_on_ * ipcmd + (ONE<RealT> - pq_on_) * iqcmd);
        const ScalarT icirc = sqrtramp((Imax_ - ih) * (Imax_ + ih));
        const ScalarT iqtab = lq1_ + Math::linseg(ec, vq1_, vq2_, lq2_ - lq1_) + Math::linseg(ec, vq2_, vq3_, lq3_ - lq2_) + Math::linseg(ec, vq3_, vq4_, lq4_ - lq3_);
        const ScalarT iptab = lp1_ + Math::linseg(ec, vp1_, vp2_, lp2_ - lp1_) + Math::linseg(ec, vp2_, vp3_, lp3_ - lp2_) + Math::linseg(ec, vp3_, vp4_, lp4_ - lp3_);
        const ScalarT qsel  = pf_on_ * pe * std::tan(pfaref) + (ONE<RealT> - pf_on_) * (direct_on_ * qext + (ONE<RealT> - direct_on_) * this->toComponentBase(qext));
        const ScalarT eq    = pi_on_ * (Math::clamp(qsel, Qmin_, Qmax_) - qgen);
        const ScalarT charge{SOCini_};
        const ScalarT iq    = this->toComponentBase(iqcmd);
        const ScalarT ip    = this->toComponentBase(ipcmd);
        const ScalarT vsafe = Math::max(ec, Vdiv_);
        const ScalarT iqctl = iq - iqinj;

        ScalarT selected = vsafe * iqctl;
        ScalarT integralq{ZERO<RealT>};
        ScalarT integralv{ZERO<RealT>};
        if (direct_on_ > ZERO<RealT>)
        {
          selected = ec;
        }
        if (pi_on_ > ZERO<RealT>)
        {
          selected  = qgen;
          integralq = ec;
        }
        if (q_on_ > ZERO<RealT>)
        {
          integralv = iqctl;
        }

        const ScalarT uq   = Kqp_ * eq + integralq;
        const ScalarT vpiq = Math::clamp(uq, Vmin_, Vmax_);

        y[VM]    = ec;
        y[PM]    = pe;
        y[XPIQ]  = integralq;
        y[XPIV]  = integralv;
        y[QV]    = (ONE<RealT> - q_on_) * iqctl;
        y[PORD]  = vsafe * ip - paux;
        y[XSOC]  = ZERO<RealT>;
        y[IQINJ] = iqinj;
        y[QSEL]  = qsel;
        y[EQ]    = eq;
        y[VPIQ]  = vpiq;
        y[EV]    = pi_on_ * vpiq + direct_on_ * Math::clamp(qsel, Vmin_, Vmax_) - q_on_ * ec;
        y[IQTAB] = iqtab;
        y[IPTAB] = iptab;
        y[ICIRC] = icirc;
        y[IQMAX] = Math::min(pq_on_ * icirc + (ONE<RealT> - pq_on_) * Imax_, iqtab);
        y[IPMAX] = Math::min(pq_on_ * Imax_ + (ONE<RealT> - pq_on_) * icirc, iptab);
        y[IQRAW] = iq;
        y[IQCMD] = iqcmd_;
        y[IPCMD] = ipcmd_;
        y[SOC]   = Math::clamp(charge, SOCmin_, SOCmax_);

        ports_.in.template get<ReeccSignalInputs::pe>().writeValue(ScalarT{pe_});
        ports_.in.template get<ReeccSignalInputs::qgen>().writeValue(ScalarT{qgen_});
        ports_.in.template get<ReeccSignalInputs::paux>().writeValue(ScalarT{paux_});
        ports_.in.template get<ReeccSignalInputs::qext>().writeValue(ScalarT{qext_});
        ports_.in.template get<ReeccSignalInputs::pfaref>().writeValue(ScalarT{pfaref_});
        ports_.in.template get<ReeccSignalInputs::pref>().writeValue(ScalarT{pref_});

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
      int Reecc<scalar_type, index_type>::tagDifferentiable()
      {
        const auto VM   = static_cast<size_t>(ReeccInternalVariables::VM);
        const auto PM   = static_cast<size_t>(ReeccInternalVariables::PM);
        const auto XPIQ = static_cast<size_t>(ReeccInternalVariables::XPIQ);
        const auto XPIV = static_cast<size_t>(ReeccInternalVariables::XPIV);
        const auto QV   = static_cast<size_t>(ReeccInternalVariables::QV);
        const auto PORD = static_cast<size_t>(ReeccInternalVariables::PORD);
        const auto XSOC = static_cast<size_t>(ReeccInternalVariables::XSOC);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VM]   = true;
        tag_[PM]   = true;
        tag_[XPIQ] = true;
        tag_[XPIV] = true;
        tag_[QV]   = true;
        tag_[PORD] = true;
        tag_[XSOC] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Reecc<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Reecc<scalar_type, index_type>::setSignalIndices()
      {
        const auto PE     = static_cast<size_t>(ReeccExternalVariables::PE);
        const auto QGEN   = static_cast<size_t>(ReeccExternalVariables::QGEN);
        const auto PAUX   = static_cast<size_t>(ReeccExternalVariables::PAUX);
        const auto QEXT   = static_cast<size_t>(ReeccExternalVariables::QEXT);
        const auto PFAREF = static_cast<size_t>(ReeccExternalVariables::PFAREF);
        const auto PREF   = static_cast<size_t>(ReeccExternalVariables::PREF);

        ws_indices_[PE]     = ports_.in.template get<ReeccSignalInputs::pe>().signalVariableIndex();
        ws_indices_[QGEN]   = ports_.in.template get<ReeccSignalInputs::qgen>().signalVariableIndex();
        ws_indices_[PAUX]   = ports_.in.template get<ReeccSignalInputs::paux>().signalVariableIndex();
        ws_indices_[QEXT]   = ports_.in.template get<ReeccSignalInputs::qext>().signalVariableIndex();
        ws_indices_[PFAREF] = ports_.in.template get<ReeccSignalInputs::pfaref>().signalVariableIndex();
        ws_indices_[PREF]   = ports_.in.template get<ReeccSignalInputs::pref>().signalVariableIndex();

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Reecc<scalar_type, index_type>::evaluateResidual()
      {
        const auto PE     = static_cast<size_t>(ReeccExternalVariables::PE);
        const auto QGEN   = static_cast<size_t>(ReeccExternalVariables::QGEN);
        const auto PAUX   = static_cast<size_t>(ReeccExternalVariables::PAUX);
        const auto QEXT   = static_cast<size_t>(ReeccExternalVariables::QEXT);
        const auto PFAREF = static_cast<size_t>(ReeccExternalVariables::PFAREF);
        const auto PREF   = static_cast<size_t>(ReeccExternalVariables::PREF);

        auto* ws = ws_.getData();

        ws[PE]     = ports_.in.template get<ReeccSignalInputs::pe>().readSignal();
        ws[QGEN]   = ports_.in.template get<ReeccSignalInputs::qgen>().readSignal();
        ws[PAUX]   = ports_.in.template get<ReeccSignalInputs::paux>().readSignal();
        ws[QEXT]   = ports_.in.template get<ReeccSignalInputs::qext>().readSignal();
        ws[PFAREF] = ports_.in.template get<ReeccSignalInputs::pfaref>().readSignal();
        ws[PREF]   = ports_.in.template get<ReeccSignalInputs::pref>().readSignal();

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
      const Model::VariableMonitorBase* Reecc<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Reecc<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto VM    = static_cast<size_t>(ReeccInternalVariables::VM);
        const auto PM    = static_cast<size_t>(ReeccInternalVariables::PM);
        const auto XPIQ  = static_cast<size_t>(ReeccInternalVariables::XPIQ);
        const auto XPIV  = static_cast<size_t>(ReeccInternalVariables::XPIV);
        const auto QV    = static_cast<size_t>(ReeccInternalVariables::QV);
        const auto PORD  = static_cast<size_t>(ReeccInternalVariables::PORD);
        const auto XSOC  = static_cast<size_t>(ReeccInternalVariables::XSOC);
        const auto IQINJ = static_cast<size_t>(ReeccInternalVariables::IQINJ);
        const auto QSEL  = static_cast<size_t>(ReeccInternalVariables::QSEL);
        const auto EQ    = static_cast<size_t>(ReeccInternalVariables::EQ);
        const auto VPIQ  = static_cast<size_t>(ReeccInternalVariables::VPIQ);
        const auto EV    = static_cast<size_t>(ReeccInternalVariables::EV);
        const auto IQTAB = static_cast<size_t>(ReeccInternalVariables::IQTAB);
        const auto IPTAB = static_cast<size_t>(ReeccInternalVariables::IPTAB);
        const auto ICIRC = static_cast<size_t>(ReeccInternalVariables::ICIRC);
        const auto IQMAX = static_cast<size_t>(ReeccInternalVariables::IQMAX);
        const auto IPMAX = static_cast<size_t>(ReeccInternalVariables::IPMAX);
        const auto IQRAW = static_cast<size_t>(ReeccInternalVariables::IQRAW);
        const auto IQCMD = static_cast<size_t>(ReeccInternalVariables::IQCMD);
        const auto IPCMD = static_cast<size_t>(ReeccInternalVariables::IPCMD);
        const auto SOC   = static_cast<size_t>(ReeccInternalVariables::SOC);

        const auto PE     = static_cast<size_t>(ReeccExternalVariables::PE);
        const auto QGEN   = static_cast<size_t>(ReeccExternalVariables::QGEN);
        const auto PAUX   = static_cast<size_t>(ReeccExternalVariables::PAUX);
        const auto QEXT   = static_cast<size_t>(ReeccExternalVariables::QEXT);
        const auto PFAREF = static_cast<size_t>(ReeccExternalVariables::PFAREF);
        const auto PREF   = static_cast<size_t>(ReeccExternalVariables::PREF);

        const ScalarT vm    = y[VM];
        const ScalarT pm    = y[PM];
        const ScalarT xpiq  = y[XPIQ];
        const ScalarT xpiv  = y[XPIV];
        const ScalarT qv    = y[QV];
        const ScalarT pord  = y[PORD];
        const ScalarT xsoc  = y[XSOC];
        const ScalarT iqinj = y[IQINJ];
        const ScalarT qsel  = y[QSEL];
        const ScalarT eq    = y[EQ];
        const ScalarT vpiq  = y[VPIQ];
        const ScalarT ev    = y[EV];
        const ScalarT iqtab = y[IQTAB];
        const ScalarT iptab = y[IPTAB];
        const ScalarT icirc = y[ICIRC];
        const ScalarT iqmax = y[IQMAX];
        const ScalarT ipmax = y[IPMAX];
        const ScalarT iqraw = y[IQRAW];
        const ScalarT iqcmd = y[IQCMD];
        const ScalarT ipcmd = y[IPCMD];
        const ScalarT soc   = y[SOC];

        const ScalarT vm_dot   = yp[VM];
        const ScalarT pm_dot   = yp[PM];
        const ScalarT xpiq_dot = yp[XPIQ];
        const ScalarT xpiv_dot = yp[XPIV];
        const ScalarT qv_dot   = yp[QV];
        const ScalarT pord_dot = yp[PORD];
        const ScalarT xsoc_dot = yp[XSOC];

        const ScalarT pe     = this->toComponentBase(ws[PE]);
        const ScalarT qgen   = this->toComponentBase(ws[QGEN]);
        const ScalarT paux   = this->toComponentBase(ws[PAUX]);
        const ScalarT qext   = ws[QEXT];
        const ScalarT pfaref = ws[PFAREF];
        const ScalarT pref   = this->toComponentBase(ws[PREF]);

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);

        const ScalarT sdip   = Math::inside(ec, Vdip_, Vup_);
        const ScalarT vsafe  = Math::max(vm, Vdiv_);
        const ScalarT uq     = Kqp_ * eq + xpiq;
        const ScalarT uv     = Kvp_ * ev + xpiv;
        const ScalarT ih     = this->toComponentBase(pq_on_ * ipcmd + (ONE<RealT> - pq_on_) * iqcmd);
        const ScalarT charge = SOCini_ - xsoc;

        f[VM]    = -vm_dot + (ec - vm) / Trv_;
        f[PM]    = -pm_dot + (pe - pm) / Tp_;
        f[XPIQ]  = -xpiq_dot + pi_on_ * Kqi_ * sdip * Math::antiwindup(uq, eq, Vmin_, Vmax_);
        f[XPIV]  = -xpiv_dot + q_on_ * sdip * awmoving(uv, Kvi_ * ev, -iqmax, iqmax);
        f[QV]    = -qv_dot + (ONE<RealT> - q_on_) * sdip * (qsel / vsafe - qv) / Tiq_;
        f[PORD]  = -pord_dot + sdip * Math::antiwindup(pord, Math::clamp((pref - pord) / Tpord_, dPmin_, dPmax_), Pmin_, Pmax_);
        f[XSOC]  = -xsoc_dot + ksoc_ * pe;
        f[IQINJ] = -iqinj + Math::clamp(kqv_ * Math::deadband2(Vref_ - vm, dbd1_, dbd2_), Iql1_, Iqh1_);
        f[QSEL]  = -qsel + pf_on_ * pm * std::tan(pfaref) + (ONE<RealT> - pf_on_) * (direct_on_ * qext + (ONE<RealT> - direct_on_) * this->toComponentBase(qext));
        f[EQ]    = -eq + pi_on_ * (Math::clamp(qsel, Qmin_, Qmax_) - qgen);
        f[VPIQ]  = -vpiq + Math::clamp(uq, Vmin_, Vmax_);
        f[EV]    = -ev + pi_on_ * vpiq + direct_on_ * Math::clamp(qsel, Vmin_, Vmax_) - q_on_ * vm;
        f[IQTAB] = -iqtab + lq1_ + Math::linseg(vm, vq1_, vq2_, lq2_ - lq1_) + Math::linseg(vm, vq2_, vq3_, lq3_ - lq2_) + Math::linseg(vm, vq3_, vq4_, lq4_ - lq3_);
        f[IPTAB] = -iptab + lp1_ + Math::linseg(vm, vp1_, vp2_, lp2_ - lp1_) + Math::linseg(vm, vp2_, vp3_, lp3_ - lp2_) + Math::linseg(vm, vp3_, vp4_, lp4_ - lp3_);
        f[ICIRC] = -icirc + sqrtramp((Imax_ - ih) * (Imax_ + ih));
        f[IQMAX] = -iqmax + Math::min(pq_on_ * icirc + (ONE<RealT> - pq_on_) * Imax_, iqtab);
        f[IPMAX] = -ipmax + Math::min(pq_on_ * Imax_ + (ONE<RealT> - pq_on_) * icirc, iptab);
        f[IQRAW] = -iqraw + q_on_ * clampMoving(uv, -iqmax, iqmax) + (ONE<RealT> - q_on_) * qv + iqinj;
        f[IQCMD] = -this->toComponentBase(iqcmd) + clampMoving(iqraw, -iqmax, iqmax);
        f[IPCMD] = -this->toComponentBase(ipcmd) + clampMoving((pord + paux) / vsafe, -ipmax * Math::below(charge, SOCmax_), ipmax * Math::above(charge, SOCmin_));
        f[SOC]   = -soc + Math::clamp(charge, SOCmin_, SOCmax_);

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Smooth anti-windup derivative between moving limits
       *
       * @param[in] x Limited state.
       * @param[in] f Unconstrained derivative of @p x.
       * @param[in] lower Lower limit.
       * @param[in] upper Upper limit.
       * @return Anti-windup-limited derivative.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Reecc<scalar_type, index_type>::awmoving(ScalarT x, ScalarT f, ScalarT lower, ScalarT upper)
      {
        const ScalarT above = Math::above(x - lower, ZERO<RealT>);
        const ScalarT below = Math::below(x - upper, ZERO<RealT>);
        return (above * below + (ONE<RealT> - below) * Math::sigmoid(-f) + (ONE<RealT> - above) * Math::sigmoid(f)) * f;
      }

      /**
       * @brief Smooth clamp between moving limits
       *
       * Math::clamp asserts the order of the limits, which solver iterates can violate at zero current.
       *
       * @param[in] x Argument.
       * @param[in] lower Lower limit.
       * @param[in] upper Upper limit.
       * @return Limited argument.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Reecc<scalar_type, index_type>::clampMoving(ScalarT x, ScalarT lower, ScalarT upper)
      {
        return lower + Math::ramp(x - lower) - Math::ramp(x - upper);
      }

      /**
       * @brief Smooth nonnegative square root
       *
       * Differentiable where the current circle closes.
       *
       * @param[in] x Argument.
       * @return Square root of the positive part of @p x.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Reecc<scalar_type, index_type>::sqrtramp(ScalarT x)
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
      void Reecc<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Reecc");
        const Model::ParameterReader    reader(data, "Reecc");

        iqcmd_  = initial_values.readReal(InitialValue::iqcmd).value_or(iqcmd_);
        ipcmd_  = initial_values.readReal(InitialValue::ipcmd).value_or(ipcmd_);
        pe_     = initial_values.readReal(InitialValue::pe).value_or(pe_);
        qgen_   = initial_values.readReal(InitialValue::qgen).value_or(qgen_);
        paux_   = initial_values.readReal(InitialValue::paux).value_or(paux_);
        qext_   = initial_values.readReal(InitialValue::qext).value_or(qext_);
        pfaref_ = initial_values.readReal(InitialValue::pfaref).value_or(pfaref_);
        pref_   = initial_values.readReal(InitialValue::pref).value_or(pref_);

        PfFlag_  = reader.readBool(Params::PfFlag).value_or(PfFlag_);
        VFlag_   = reader.readBool(Params::VFlag).value_or(VFlag_);
        QFlag_   = reader.readBool(Params::QFlag).value_or(QFlag_);
        Pqflag_  = reader.readBool(Params::Pqflag).value_or(Pqflag_);
        Vdip_    = reader.readReal(Params::Vdip).value_or(Vdip_);
        Vup_     = reader.readReal(Params::Vup).value_or(Vup_);
        Trv_     = reader.readNonNegative(Params::Trv).value_or(Trv_);
        dbd1_    = reader.readReal(Params::dbd1).value_or(dbd1_);
        dbd2_    = reader.readReal(Params::dbd2).value_or(dbd2_);
        kqv_     = reader.readNonNegative(Params::kqv).value_or(kqv_);
        Iqh1_    = reader.readReal(Params::Iqh1).value_or(Iqh1_);
        Iql1_    = reader.readReal(Params::Iql1).value_or(Iql1_);
        Vref0_   = reader.readNonNegative(Params::Vref0).value_or(Vref0_);
        Tp_      = reader.readNonNegative(Params::Tp).value_or(Tp_);
        Qmax_    = reader.readReal(Params::Qmax).value_or(Qmax_);
        Qmin_    = reader.readReal(Params::Qmin).value_or(Qmin_);
        Vmax_    = reader.readReal(Params::Vmax).value_or(Vmax_);
        Vmin_    = reader.readReal(Params::Vmin).value_or(Vmin_);
        Kqp_     = reader.readNonNegative(Params::Kqp).value_or(Kqp_);
        Kqi_     = reader.readNonNegative(Params::Kqi).value_or(Kqi_);
        Kvp_     = reader.readNonNegative(Params::Kvp).value_or(Kvp_);
        Kvi_     = reader.readNonNegative(Params::Kvi).value_or(Kvi_);
        Tiq_     = reader.readNonNegative(Params::Tiq).value_or(Tiq_);
        dPmax_   = reader.readReal(Params::dPmax).value_or(dPmax_);
        dPmin_   = reader.readReal(Params::dPmin).value_or(dPmin_);
        Pmax_    = reader.readReal(Params::Pmax).value_or(Pmax_);
        Pmin_    = reader.readReal(Params::Pmin).value_or(Pmin_);
        Tpord_   = reader.readNonNegative(Params::Tpord).value_or(Tpord_);
        Imax_    = reader.readReal(Params::Imax).value_or(Imax_);
        T_       = reader.readNonNegative(Params::T).value_or(T_);
        SOCini_  = reader.readNonNegative(Params::SOCini).value_or(SOCini_);
        SOCmax_  = reader.readReal(Params::SOCmax).value_or(SOCmax_);
        SOCmin_  = reader.readNonNegative(Params::SOCmin).value_or(SOCmin_);
        vq1_     = reader.readReal(Params::vq1).value_or(vq1_);
        lq1_     = reader.readNonNegative(Params::lq1).value_or(lq1_);
        vq2_     = reader.readReal(Params::vq2).value_or(vq2_);
        lq2_     = reader.readNonNegative(Params::lq2).value_or(lq2_);
        vq3_     = reader.readReal(Params::vq3).value_or(vq3_);
        lq3_     = reader.readNonNegative(Params::lq3).value_or(lq3_);
        vq4_     = reader.readReal(Params::vq4).value_or(vq4_);
        lq4_     = reader.readNonNegative(Params::lq4).value_or(lq4_);
        vp1_     = reader.readReal(Params::vp1).value_or(vp1_);
        lp1_     = reader.readNonNegative(Params::lp1).value_or(lp1_);
        vp2_     = reader.readReal(Params::vp2).value_or(vp2_);
        lp2_     = reader.readNonNegative(Params::lp2).value_or(lp2_);
        vp3_     = reader.readReal(Params::vp3).value_or(vp3_);
        lp3_     = reader.readNonNegative(Params::lp3).value_or(lp3_);
        vp4_     = reader.readReal(Params::vp4).value_or(vp4_);
        lp4_     = reader.readNonNegative(Params::lp4).value_or(lp4_);
        MVABase_ = reader.readReal(Params::MVABase).value_or(MVABase_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Reecc<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::iqcmd, [this]
                      { return y_.getData()[static_cast<size_t>(ReeccInternalVariables::IQCMD)]; });
        monitor_->set(Variable::ipcmd, [this]
                      { return y_.getData()[static_cast<size_t>(ReeccInternalVariables::IPCMD)]; });
        monitor_->set(Variable::pord, [this]
                      { return y_.getData()[static_cast<size_t>(ReeccInternalVariables::PORD)]; });
        monitor_->set(Variable::soc, [this]
                      { return y_.getData()[static_cast<size_t>(ReeccInternalVariables::SOC)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Reecc<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Reecc: Trv, Tp, Tiq, and Tpord below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Reecc<scalar_type, index_type>::setDerivedParameters()
      {
        if (Trv_ < TIME_CONSTANT_MINIMUM || Tp_ < TIME_CONSTANT_MINIMUM || Tiq_ < TIME_CONSTANT_MINIMUM || Tpord_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Trv_   = std::max(Trv_, TIME_CONSTANT_MINIMUM);
        Tp_    = std::max(Tp_, TIME_CONSTANT_MINIMUM);
        Tiq_   = std::max(Tiq_, TIME_CONSTANT_MINIMUM);
        Tpord_ = std::max(Tpord_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(MVABase_ * static_cast<RealT>(1.0e6));

        if (PfFlag_)
        {
          pf_on_ = ONE<RealT>;
        }
        if (QFlag_)
        {
          q_on_ = ONE<RealT>;
        }
        if (QFlag_ && VFlag_)
        {
          pi_on_ = ONE<RealT>;
        }
        if (QFlag_ && !VFlag_)
        {
          direct_on_ = ONE<RealT>;
        }
        if (Pqflag_)
        {
          pq_on_ = ONE<RealT>;
        }
        if (T_ > ZERO<RealT>)
        {
          ksoc_ = ONE<RealT> / T_;
        }
        Vdiv_ = static_cast<RealT>(0.01);
        // Empty limit tables leave Imax as the limit
        if (vq1_ == ZERO<RealT> && lq1_ == ZERO<RealT> && vq2_ == ZERO<RealT> && lq2_ == ZERO<RealT> && vq3_ == ZERO<RealT> && lq3_ == ZERO<RealT> && vq4_ == ZERO<RealT> && lq4_ == ZERO<RealT>)
        {
          vq1_ = static_cast<RealT>(0.0);
          lq1_ = Imax_ + ONE<RealT>;
          vq2_ = static_cast<RealT>(1.0);
          lq2_ = Imax_ + ONE<RealT>;
          vq3_ = static_cast<RealT>(2.0);
          lq3_ = Imax_ + ONE<RealT>;
          vq4_ = static_cast<RealT>(3.0);
          lq4_ = Imax_ + ONE<RealT>;
        }
        if (vp1_ == ZERO<RealT> && lp1_ == ZERO<RealT> && vp2_ == ZERO<RealT> && lp2_ == ZERO<RealT> && vp3_ == ZERO<RealT> && lp3_ == ZERO<RealT> && vp4_ == ZERO<RealT> && lp4_ == ZERO<RealT>)
        {
          vp1_ = static_cast<RealT>(0.0);
          lp1_ = Imax_ + ONE<RealT>;
          vp2_ = static_cast<RealT>(1.0);
          lp2_ = Imax_ + ONE<RealT>;
          vp3_ = static_cast<RealT>(2.0);
          lp3_ = Imax_ + ONE<RealT>;
          vp4_ = static_cast<RealT>(3.0);
          lp4_ = Imax_ + ONE<RealT>;
        }
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Reecc<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Reecc<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
