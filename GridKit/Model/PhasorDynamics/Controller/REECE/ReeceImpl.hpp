/**
 * @file ReeceImpl.hpp
 * @brief REECE equations and initialization.
 */
#pragma once
#include <algorithm>
#include <cmath>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/CurrentLimit.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REECE/Reece.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      using Log = ::GridKit::Utilities::Logger;

      template <typename scalar_type, typename index_type>
      Reece<scalar_type, index_type>::Reece(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<InternalVariablesT>());
      }

      template <typename scalar_type, typename index_type>
      Reece<scalar_type, index_type>::~Reece() = default;

      template <typename scalar_type, typename index_type>
      int Reece<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Reece<scalar_type, index_type>::allocate()
      {
        constexpr auto SDIP    = static_cast<size_t>(InternalVariablesT::SDIP);
        constexpr auto SBLK    = static_cast<size_t>(InternalVariablesT::SBLK);
        constexpr auto IPCMD   = static_cast<size_t>(InternalVariablesT::IPCMD);
        constexpr auto IQCMD   = static_cast<size_t>(InternalVariablesT::IQCMD);
        constexpr auto PORDSYS = static_cast<size_t>(InternalVariablesT::PORDSYS);

        if (!allocated_)
          this->allocateVectors(size_);
        const auto size = static_cast<size_t>(size_);
        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);
        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }
        const auto signal_size = Utilities::enum_size<ExternalVariablesT>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);
        wb_.resize(2);
        wb_.setToZero();
        auto* y = y_.getData();
        if (auto port = ports_.out.template get<ReeceSignalOutputs::iqcmd>())
        {
          port.link(&y[IQCMD], &this->getVariableIndex(static_cast<IdxT>(IQCMD)));
        }
        if (auto port = ports_.out.template get<ReeceSignalOutputs::ipcmd>())
        {
          port.link(&y[IPCMD], &this->getVariableIndex(static_cast<IdxT>(IPCMD)));
        }
        if (auto port = ports_.out.template get<ReeceSignalOutputs::pord>())
        {
          port.link(&y[PORDSYS], &this->getVariableIndex(static_cast<IdxT>(PORDSYS)));
        }
        if (auto port = ports_.out.template get<ReeceSignalOutputs::dip>())
        {
          port.link(&y[SDIP], &this->getVariableIndex(static_cast<IdxT>(SDIP)));
        }
        if (auto port = ports_.out.template get<ReeceSignalOutputs::block>())
        {
          port.link(&y[SBLK], &this->getVariableIndex(static_cast<IdxT>(SBLK)));
        }
        allocated_ = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Reece<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Reece");
        bus_ports_.verify(checks);
        checks.check(std::isfinite(va_system_base_) && va_system_base_ > 0, "system power base must be positive");
        checks.check(std::isfinite(va_component_base_) && va_component_base_ > 0, "component power base must be positive");
        for (auto key : Utilities::enum_values<typename ModelDataT::SignalInputs>())
        {
          const auto& port = ports_.in[key];
          if (port.connected() && !port.linked())
            checks.fail(std::format("{} signal attached with no linked source", Utilities::enum_name(key)));
        }
        checks.check(QFlag_ == 0 || QFlag_ == 1 || QFlag_ == 2, "QFlag must be 0, 1 or 2");
        checks.check(Trv_ >= 0 && Tr1_ >= 0 && Tp_ >= 0 && Tiq_ >= 0 && Tpord_ >= 0 && Thld2_ >= 0 && Tblkdelay_ >= 0, "invalid filter or delay");
        checks.check(Vdip_ < Vup_ && Vblkl_ < Vblkh_, "invalid dip or block thresholds");
        checks.check(dbd1_ <= 0 && dbd2_ >= 0 && dPmin_ < 0 && dPmax_ > 0, "invalid deadband or ramp limits");
        checks.check(kqv_ >= 0 && Kqp_ >= 0 && Kvp_ >= 0 && Kpp_ >= 0 && Kqi_ >= 0 && Kvi_ >= 0 && Kpi_ >= 0 && (!PEflag_ || Kpi_ > 0), "invalid controller gains");
        checks.check(Iql1_ <= Iqh1_ && QVmin_ <= QVmax_ && Vmin_ <= Vmax_ && Pmin_ <= Pmax_, "limits must be ordered");
        checks.check(Imax_ > 0 && Ke_ >= 0 && Ke_ <= 1, "invalid Imax or Ke");
        for (const auto* curve : {&p_curve_, &q_curve_})
        {
          checks.check(curve->voltage.front() >= 0, "voltage points must be nonnegative");
          for (size_t j = 1; j < 10; ++j)
            checks.check(curve->voltage[j] > curve->voltage[j - 1], "voltage points must increase");
        }
        for (auto ip : p_curve_.current)
          checks.check(ip >= 0, "active current limits must be nonnegative");

        return checks;
      }

      /// Validate the local equilibrium before publishing any outputs.
      template <typename scalar_type, typename index_type>
      int Reece<scalar_type, index_type>::initialize()
      {
        constexpr auto VMEAS   = static_cast<size_t>(InternalVariablesT::VMEAS);
        constexpr auto VCTRL   = static_cast<size_t>(InternalVariablesT::VCTRL);
        constexpr auto PMEAS   = static_cast<size_t>(InternalVariablesT::PMEAS);
        constexpr auto XPIQ    = static_cast<size_t>(InternalVariablesT::XPIQ);
        constexpr auto XPIV    = static_cast<size_t>(InternalVariablesT::XPIV);
        constexpr auto XPIP    = static_cast<size_t>(InternalVariablesT::XPIP);
        constexpr auto QV      = static_cast<size_t>(InternalVariablesT::QV);
        constexpr auto PLIM    = static_cast<size_t>(InternalVariablesT::PLIM);
        constexpr auto PORD    = static_cast<size_t>(InternalVariablesT::PORD);
        constexpr auto VT      = static_cast<size_t>(InternalVariablesT::VT);
        constexpr auto VCOMP   = static_cast<size_t>(InternalVariablesT::VCOMP);
        constexpr auto SDIP    = static_cast<size_t>(InternalVariablesT::SDIP);
        constexpr auto SBLK    = static_cast<size_t>(InternalVariablesT::SBLK);
        constexpr auto IQINJ   = static_cast<size_t>(InternalVariablesT::IQINJ);
        constexpr auto EQ      = static_cast<size_t>(InternalVariablesT::EQ);
        constexpr auto EV      = static_cast<size_t>(InternalVariablesT::EV);
        constexpr auto EP      = static_cast<size_t>(InternalVariablesT::EP);
        constexpr auto IPCMD   = static_cast<size_t>(InternalVariablesT::IPCMD);
        constexpr auto IQCMD   = static_cast<size_t>(InternalVariablesT::IQCMD);
        constexpr auto PORDSYS = static_cast<size_t>(InternalVariablesT::PORDSYS);

        if (!this->readyToInitialize("Reece"))
          return 1;
        const auto    bus  = bus_ports_.template get<ModelDataT::Buses::bus>();
        const ScalarT wb[] = {bus->initialVr(), bus->initialVi()};
        const ScalarT ws[] = {ScalarT{ir_}, ScalarT{ii_}, ScalarT{pe_}, ScalarT{qgen_}, ScalarT{speed_}, ScalarT{paux_}, ScalarT{qext_}, ScalarT{pfaref_}, ScalarT{pref_}};
        ScalarT       y[Utilities::enum_size<InternalVariablesT>()]{};
        const RealT   vr = static_cast<RealT>(wb[0]), vi = static_cast<RealT>(wb[1]);
        const RealT   vt    = std::hypot(vr, vi);
        const RealT   speed = 1 + (Pflag_ ? speed_ : 0);
        if (dip_ != 0 || block_ != 0 || vt < Vdip_ || vt > Vup_ || vt <= Vblkl_ || vt >= Vblkh_ || speed <= 0)
        {
          Log::error() << "Reece: invalid initial voltage, speed or blocking state\n";
          return 1;
        }
        dipping_ = blocking_ = false;
        hold_p_until_ = hold_q_until_ = unblock_at_ = 0;
        held_ip_ = held_iq_ = held_ipmax_ = 0;
        injection_reference_              = has_vref_ ? Vref0_ : vt;
        const RealT v                     = Math::max(vt, 0.01);
        const RealT ctrl                  = compensatedVoltage(vr, vi, ir_, ii_, vt, qgen_);
        const RealT p                     = this->toComponentBase(pe_);
        const RealT order                 = this->toComponentBase(pord_);
        if (order < Pmin_ || order > Pmax_)
          return 1;
        const RealT reference = command(qext_, p, pfaref_);
        const RealT iqv       = injection(vt);
        const RealT high      = reactiveLimit(vt, ipcmd_, Pqflag_);
        const RealT low       = -std::abs(high);
        const RealT eq        = reference - this->toComponentBase(qgen_);
        const RealT ep        = speed * this->toComponentBase(pref_) - p;
        RealT       xq{}, xv{}, xp{};
        if (QFlag_ == 1 && VFlag_)
        {
          if (!Math::iclamp(ctrl, Vmin_, Vmax_, xq))
            return 1;
          xq -= Kqp_ * eq;
        }
        const RealT yq = QFlag_ == 2 ? ZERO<RealT> : Math::clamp(xq + Kqp_ * eq, Vmin_, Vmax_);
        const RealT ev = (VFlag_ ? yq : Math::clamp(reference + Vref1_, Vmin_, Vmax_)) - ctrl;
        if (QFlag_ != 0)
        {
          RealT raw, control;
          if (!Math::iclamp(this->toComponentBase(iqcmd_), low, high, raw) || !Math::iclamp(raw - iqv, low, high, control))
          {
            Log::error() << "Reece: infeasible reactive current command\n";
            return 1;
          }
          if (QFlag_ == 1)
            xv = control - Kvp_ * ev;
          else
            xq = control - Kqp_ * eq;
        }
        if (PEflag_)
        {
          if (!Math::iclamp(order, Pmin_, Pmax_, xp))
            return 1;
          xp -= Kpp_ * ep;
        }
        y[VMEAS]   = vt;
        y[VCTRL]   = ctrl;
        y[PMEAS]   = p;
        y[XPIQ]    = xq;
        y[XPIV]    = xv;
        y[XPIP]    = xp;
        y[QV]      = reference / v;
        y[PLIM]    = this->toComponentBase(pref_);
        y[PORD]    = order;
        y[VT]      = vt;
        y[VCOMP]   = ctrl;
        y[SDIP]    = dip_;
        y[SBLK]    = block_;
        y[IQINJ]   = iqv;
        y[EQ]      = eq;
        y[EV]      = QFlag_ == 2 && VFlag_ ? Math::clamp(xq + Kqp_ * eq, low, high) - ctrl : ev;
        y[EP]      = ep;
        y[IPCMD]   = ipcmd_;
        y[IQCMD]   = iqcmd_;
        y[PORDSYS] = pord_;

        return this->finishInitialization(*this, y, wb, ws);
      }

      template <typename scalar_type, typename index_type>
      int Reece<scalar_type, index_type>::tagDifferentiable()
      {
        constexpr auto VMEAS = static_cast<size_t>(InternalVariablesT::VMEAS);
        constexpr auto VCTRL = static_cast<size_t>(InternalVariablesT::VCTRL);
        constexpr auto PMEAS = static_cast<size_t>(InternalVariablesT::PMEAS);
        constexpr auto XPIQ  = static_cast<size_t>(InternalVariablesT::XPIQ);
        constexpr auto XPIV  = static_cast<size_t>(InternalVariablesT::XPIV);
        constexpr auto XPIP  = static_cast<size_t>(InternalVariablesT::XPIP);
        constexpr auto QV    = static_cast<size_t>(InternalVariablesT::QV);
        constexpr auto PLIM  = static_cast<size_t>(InternalVariablesT::PLIM);
        constexpr auto PORD  = static_cast<size_t>(InternalVariablesT::PORD);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VMEAS] = true;
        tag_[VCTRL] = true;
        tag_[PMEAS] = true;
        tag_[XPIQ]  = true;
        tag_[XPIV]  = true;
        tag_[XPIP]  = true;
        tag_[QV]    = true;
        tag_[PLIM]  = true;
        tag_[PORD]  = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Reece<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Reece<scalar_type, index_type>::setSignalIndices()
      {
        constexpr auto IR     = static_cast<size_t>(ExternalVariablesT::IR);
        constexpr auto II     = static_cast<size_t>(ExternalVariablesT::II);
        constexpr auto PE     = static_cast<size_t>(ExternalVariablesT::PE);
        constexpr auto QGEN   = static_cast<size_t>(ExternalVariablesT::QGEN);
        constexpr auto OMEGA  = static_cast<size_t>(ExternalVariablesT::OMEGA);
        constexpr auto PAUX   = static_cast<size_t>(ExternalVariablesT::PAUX);
        constexpr auto QEXT   = static_cast<size_t>(ExternalVariablesT::QEXT);
        constexpr auto PFAREF = static_cast<size_t>(ExternalVariablesT::PFAREF);
        constexpr auto PREF   = static_cast<size_t>(ExternalVariablesT::PREF);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<ReeceSignalInputs::ir>())
          ws_indices_[IR] = port.signalVariableIndex();
        if (auto port = ports_.in.template get<ReeceSignalInputs::ii>())
          ws_indices_[II] = port.signalVariableIndex();
        if (auto port = ports_.in.template get<ReeceSignalInputs::pe>())
          ws_indices_[PE] = port.signalVariableIndex();
        if (auto port = ports_.in.template get<ReeceSignalInputs::qgen>())
          ws_indices_[QGEN] = port.signalVariableIndex();
        if (auto port = ports_.in.template get<ReeceSignalInputs::speed>())
          ws_indices_[OMEGA] = port.signalVariableIndex();
        if (auto port = ports_.in.template get<ReeceSignalInputs::paux>())
          ws_indices_[PAUX] = port.signalVariableIndex();
        if (auto port = ports_.in.template get<ReeceSignalInputs::qext>())
          ws_indices_[QEXT] = port.signalVariableIndex();
        if (auto port = ports_.in.template get<ReeceSignalInputs::pfaref>())
          ws_indices_[PFAREF] = port.signalVariableIndex();
        if (auto port = ports_.in.template get<ReeceSignalInputs::pref>())
          ws_indices_[PREF] = port.signalVariableIndex();
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Reece<scalar_type, index_type>::evaluateResidual()
      {
        constexpr auto IR     = static_cast<size_t>(ExternalVariablesT::IR);
        constexpr auto II     = static_cast<size_t>(ExternalVariablesT::II);
        constexpr auto PE     = static_cast<size_t>(ExternalVariablesT::PE);
        constexpr auto QGEN   = static_cast<size_t>(ExternalVariablesT::QGEN);
        constexpr auto OMEGA  = static_cast<size_t>(ExternalVariablesT::OMEGA);
        constexpr auto PAUX   = static_cast<size_t>(ExternalVariablesT::PAUX);
        constexpr auto QEXT   = static_cast<size_t>(ExternalVariablesT::QEXT);
        constexpr auto PFAREF = static_cast<size_t>(ExternalVariablesT::PFAREF);
        constexpr auto PREF   = static_cast<size_t>(ExternalVariablesT::PREF);

        auto* ws = ws_.getData();
        ws[IR]   = ir_;
        if (auto port = ports_.in.template get<ReeceSignalInputs::ir>())
          ws[IR] = port.readSignal();
        ws[II] = ii_;
        if (auto port = ports_.in.template get<ReeceSignalInputs::ii>())
          ws[II] = port.readSignal();
        ws[PE] = pe_;
        if (auto port = ports_.in.template get<ReeceSignalInputs::pe>())
          ws[PE] = port.readSignal();
        ws[QGEN] = qgen_;
        if (auto port = ports_.in.template get<ReeceSignalInputs::qgen>())
          ws[QGEN] = port.readSignal();
        ws[OMEGA] = speed_;
        if (auto port = ports_.in.template get<ReeceSignalInputs::speed>())
          ws[OMEGA] = port.readSignal();
        ws[PAUX] = paux_;
        if (auto port = ports_.in.template get<ReeceSignalInputs::paux>())
          ws[PAUX] = port.readSignal();
        ws[QEXT] = qext_;
        if (auto port = ports_.in.template get<ReeceSignalInputs::qext>())
          ws[QEXT] = port.readSignal();
        ws[PFAREF] = pfaref_;
        if (auto port = ports_.in.template get<ReeceSignalInputs::pfaref>())
          ws[PFAREF] = port.readSignal();
        ws[PREF] = pref_;
        if (auto port = ports_.in.template get<ReeceSignalInputs::pref>())
          ws[PREF] = port.readSignal();
        auto*      wb  = wb_.getData();
        const auto bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        wb[0]          = bus->Vr();
        wb[1]          = bus->Vi();
        evaluateInternalResidual(y_.getData(), yp_.getData(), wb, ws, f_.getData());
        f_.setDataUpdated();
        return 0;
      }

      /// Internal equations in model variable order.
      template <typename scalar_type, typename index_type>
      template <typename ValueT>
      [[gnu::always_inline]] inline int Reece<scalar_type, index_type>::evaluateInternalResidual(const ValueT* y, [[maybe_unused]] const ValueT* yp, [[maybe_unused]] const ValueT* wb, const ValueT* ws, ValueT* f)
      {
        constexpr auto VMEAS   = static_cast<size_t>(InternalVariablesT::VMEAS);
        constexpr auto VCTRL   = static_cast<size_t>(InternalVariablesT::VCTRL);
        constexpr auto PMEAS   = static_cast<size_t>(InternalVariablesT::PMEAS);
        constexpr auto XPIQ    = static_cast<size_t>(InternalVariablesT::XPIQ);
        constexpr auto XPIV    = static_cast<size_t>(InternalVariablesT::XPIV);
        constexpr auto XPIP    = static_cast<size_t>(InternalVariablesT::XPIP);
        constexpr auto QV      = static_cast<size_t>(InternalVariablesT::QV);
        constexpr auto PLIM    = static_cast<size_t>(InternalVariablesT::PLIM);
        constexpr auto PORD    = static_cast<size_t>(InternalVariablesT::PORD);
        constexpr auto VT      = static_cast<size_t>(InternalVariablesT::VT);
        constexpr auto VCOMP   = static_cast<size_t>(InternalVariablesT::VCOMP);
        constexpr auto SDIP    = static_cast<size_t>(InternalVariablesT::SDIP);
        constexpr auto SBLK    = static_cast<size_t>(InternalVariablesT::SBLK);
        constexpr auto IQINJ   = static_cast<size_t>(InternalVariablesT::IQINJ);
        constexpr auto EQ      = static_cast<size_t>(InternalVariablesT::EQ);
        constexpr auto EV      = static_cast<size_t>(InternalVariablesT::EV);
        constexpr auto EP      = static_cast<size_t>(InternalVariablesT::EP);
        constexpr auto IPCMD   = static_cast<size_t>(InternalVariablesT::IPCMD);
        constexpr auto IQCMD   = static_cast<size_t>(InternalVariablesT::IQCMD);
        constexpr auto PORDSYS = static_cast<size_t>(InternalVariablesT::PORDSYS);
        constexpr auto IR      = static_cast<size_t>(ExternalVariablesT::IR);
        constexpr auto II      = static_cast<size_t>(ExternalVariablesT::II);
        constexpr auto PE      = static_cast<size_t>(ExternalVariablesT::PE);
        constexpr auto QGEN    = static_cast<size_t>(ExternalVariablesT::QGEN);
        constexpr auto OMEGA   = static_cast<size_t>(ExternalVariablesT::OMEGA);
        constexpr auto PAUX    = static_cast<size_t>(ExternalVariablesT::PAUX);
        constexpr auto QEXT    = static_cast<size_t>(ExternalVariablesT::QEXT);
        constexpr auto PFAREF  = static_cast<size_t>(ExternalVariablesT::PFAREF);
        constexpr auto PREF    = static_cast<size_t>(ExternalVariablesT::PREF);

        const ValueT v        = Math::max(y[VMEAS], 0.01);
        const ValueT g        = ONE<RealT> - y[SDIP];
        const ValueT u        = command(ws[QEXT], y[PMEAS], ws[PFAREF]);
        const ValueT pset     = y[PLIM] * (ONE<RealT> + static_cast<RealT>(Pflag_) * ws[OMEGA]);
        const bool   priority = dipping_ ? PqflagFRT_ : Pqflag_;
        const ValueT iqmax    = blocking_ ? ValueT{0.0} : reactiveLimit(y[VMEAS], y[IPCMD], priority);
        const ValueT iqmin    = -std::abs(iqmax);
        const ValueT ipmax    = blocking_ ? ValueT{0.0} : hold_p_until_ > 0 ? ValueT{held_ipmax_}
                                                                            : activeLimit(y[VMEAS], y[IQCMD], priority);
        const ValueT qmin     = QFlag_ == 2 ? iqmin : ValueT{Vmin_};
        const ValueT qmax     = QFlag_ == 2 ? iqmax : ValueT{Vmax_};
        const ValueT yq       = Math::clamp(y[XPIQ] + Kqp_ * y[EQ], qmin, qmax);
        const ValueT ypwr     = Math::clamp(y[XPIP] + Kpp_ * y[EP], Pmin_, Pmax_);
        const ValueT fv       = QFlag_ == 1 ? Math::antiwindup(y[XPIV], Kvi_ * y[EV], iqmin, iqmax) : ValueT{0.0};
        ValueT       fq       = QFlag_ == 2 || (QFlag_ == 1 && VFlag_) ? Math::antiwindup(y[XPIQ], Kqi_ * y[EQ], qmin, qmax) : ValueT{0.0};
        if (QFlag_ == 1 && VFlag_ && ((y[XPIV] >= iqmax && y[EV] > 0.0 && fq > 0.0) || (y[XPIV] <= iqmin && y[EV] < 0.0 && fq < 0.0)))
          fq = 0.0;
        const ValueT fp    = PEflag_ ? Math::antiwindup(y[XPIP], Kpi_ * y[EP], Pmin_, Pmax_) : ValueT{0.0};
        const ValueT rate  = (this->toComponentBase(ws[PREF]) - y[PLIM]) / static_cast<RealT>(1e-3);
        const ValueT order = ((PEflag_ ? ypwr : pset) - y[PORD]) / Tpord_;
        const ValueT ip    = (y[PORD] + this->toComponentBase(ws[PAUX])) / v;
        const ValueT iq    = hold_q_until_ > 0 ? ValueT{held_iq_} : rawReactive(y, iqmin, iqmax);
        const ValueT ipcmd = hold_p_until_ > 0 ? ValueT{held_ip_} : limitActiveCurrent(ip, -Ke_ * ipmax, ipmax);
        f[VMEAS]           = -yp[VMEAS] + (y[VT] - y[VMEAS]) / Trv_;
        f[VCTRL]           = -yp[VCTRL] + (y[VCOMP] - y[VCTRL]) / Tr1_;
        f[PMEAS]           = -yp[PMEAS] + (this->toComponentBase(ws[PE]) - y[PMEAS]) / Tp_;
        f[XPIQ]            = -yp[XPIQ] + g * fq;
        f[XPIV]            = -yp[XPIV] + g * fv;
        f[XPIP]            = -yp[XPIP] + g * fp;
        f[QV]              = -yp[QV] + g * (u / v - y[QV]) / Tiq_;
        f[PLIM]            = -yp[PLIM] + Math::aslew(rate, dPmin_, dPmax_);
        f[PORD]            = -yp[PORD] + g * Math::antiwindup(y[PORD], order, Pmin_, Pmax_);
        f[VT]              = -y[VT] * y[VT] + wb[0] * wb[0] + wb[1] * wb[1];
        f[VCOMP]           = -y[VCOMP] + compensatedVoltage(wb[0], wb[1], ws[IR], ws[II], y[VT], ws[QGEN]);
        f[SDIP]            = -y[SDIP] + static_cast<RealT>(dipping_);
        f[SBLK]            = -y[SBLK] + static_cast<RealT>(blocking_);
        f[IQINJ]           = -y[IQINJ] + injection(y[VMEAS]);
        f[EQ]              = -y[EQ] + u - this->toComponentBase(ws[QGEN]);
        f[EV]              = -y[EV] + (VFlag_ ? yq : Math::clamp(u + Vref1_, Vmin_, Vmax_)) - y[VCTRL];
        f[EP]              = -y[EP] + pset - y[PMEAS];
        f[IPCMD]           = -this->toComponentBase(y[IPCMD]) + (blocking_ ? ValueT{0.0} : ipcmd);
        f[IQCMD]           = -this->toComponentBase(y[IQCMD]) + (blocking_ ? ValueT{0.0} : Math::clamp(iq, iqmin, iqmax));
        f[PORDSYS]         = -this->toComponentBase(y[PORDSYS]) + y[PORD];

        return 0;
      }

      template <typename scalar_type, typename index_type>
      void Reece<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;
        const Model::ParameterReader parameters(data, "Reece");
        mva_       = parameters.requireReal(Params::mva);
        Vcmpflag_  = parameters.readBool(Params::Vcmpflag).value_or(Vcmpflag_);
        PfFlag_    = parameters.readBool(Params::PfFlag).value_or(PfFlag_);
        VFlag_     = parameters.readBool(Params::VFlag).value_or(VFlag_);
        QFlag_     = parameters.readReal(Params::QFlag).value_or(QFlag_);
        PEflag_    = parameters.readBool(Params::PEflag).value_or(PEflag_);
        Pflag_     = parameters.readBool(Params::Pflag).value_or(Pflag_);
        Pqflag_    = parameters.readBool(Params::Pqflag).value_or(Pqflag_);
        PqflagFRT_ = parameters.readBool(Params::PqflagFRT).value_or(PqflagFRT_);
        Trv_       = parameters.readReal(Params::Trv).value_or(Trv_);
        Tr1_       = parameters.readReal(Params::Tr1).value_or(Tr1_);
        Rc_        = parameters.readReal(Params::Rc).value_or(Rc_);
        Xc_        = parameters.readReal(Params::Xc).value_or(Xc_);
        Kc_        = parameters.readReal(Params::Kc).value_or(Kc_);
        Vdip_      = parameters.readReal(Params::Vdip).value_or(Vdip_);
        Vup_       = parameters.readReal(Params::Vup).value_or(Vup_);
        has_vref_  = parameters.readReal(Params::Vref0).has_value();
        Vref0_     = parameters.readReal(Params::Vref0).value_or(Vref0_);
        Vref1_     = parameters.readReal(Params::Vref1).value_or(Vref1_);
        dbd1_      = parameters.readReal(Params::dbd1).value_or(dbd1_);
        dbd2_      = parameters.readReal(Params::dbd2).value_or(dbd2_);
        kqv_       = parameters.readReal(Params::kqv).value_or(kqv_);
        Iql1_      = parameters.readReal(Params::Iql1).value_or(Iql1_);
        Iqh1_      = parameters.readReal(Params::Iqh1).value_or(Iqh1_);
        Iqfrz_     = parameters.readReal(Params::Iqfrz).value_or(Iqfrz_);
        Thld_      = parameters.readReal(Params::Thld).value_or(Thld_);
        Thld2_     = parameters.readReal(Params::Thld2).value_or(Thld2_);
        Tp_        = parameters.readReal(Params::Tp).value_or(Tp_);
        QVmin_     = parameters.requireReal(Params::QVmin);
        QVmax_     = parameters.requireReal(Params::QVmax);
        Vmin_      = parameters.readReal(Params::Vmin).value_or(Vmin_);
        Vmax_      = parameters.readReal(Params::Vmax).value_or(Vmax_);
        Kqp_       = parameters.requireReal(Params::Kqp);
        Kvp_       = parameters.requireReal(Params::Kvp);
        Kpp_       = parameters.requireReal(Params::Kpp);
        Kqi_       = parameters.requireReal(Params::Kqi);
        Kvi_       = parameters.requireReal(Params::Kvi);
        Kpi_       = parameters.requireReal(Params::Kpi);
        Tiq_       = parameters.readReal(Params::Tiq).value_or(Tiq_);
        Tpord_     = parameters.readReal(Params::Tpord).value_or(Tpord_);
        dPmin_     = parameters.readReal(Params::dPmin).value_or(dPmin_);
        dPmax_     = parameters.readReal(Params::dPmax).value_or(dPmax_);
        Pmin_      = parameters.readReal(Params::Pmin).value_or(Pmin_);
        Pmax_      = parameters.readReal(Params::Pmax).value_or(Pmax_);
        Imax_      = parameters.readReal(Params::Imax).value_or(Imax_);
        Ke_        = parameters.readReal(Params::Ke).value_or(Ke_);
        Vblkl_     = parameters.requireReal(Params::Vblkl);
        Vblkh_     = parameters.requireReal(Params::Vblkh);
        Tblkdelay_ = parameters.readReal(Params::Tblkdelay).value_or(Tblkdelay_);
        for (size_t j = 0; j < 10; ++j)
        {
          const auto offset   = 2 * j;
          p_curve_.voltage[j] = parameters.requireReal(static_cast<Params>(static_cast<size_t>(Params::Vp1) + offset));
          p_curve_.current[j] = parameters.requireReal(static_cast<Params>(static_cast<size_t>(Params::Ip1) + offset));
          q_curve_.voltage[j] = parameters.requireReal(static_cast<Params>(static_cast<size_t>(Params::Vq1) + offset));
          q_curve_.current[j] = parameters.requireReal(static_cast<Params>(static_cast<size_t>(Params::Iq1) + offset));
        }
        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));
        if (!data.initial_values.empty())
        {
          using InitialValue = typename ModelDataT::InitialValues;
          const Model::InitialValueReader initial_values(data, "Reece");
          ir_                       = initial_values.requireReal(InitialValue::ir);
          ii_                       = initial_values.requireReal(InitialValue::ii);
          pe_                       = initial_values.requireReal(InitialValue::pe);
          qgen_                     = initial_values.requireReal(InitialValue::qgen);
          speed_                    = initial_values.requireReal(InitialValue::speed);
          paux_                     = initial_values.requireReal(InitialValue::paux);
          qext_                     = initial_values.requireReal(InitialValue::qext);
          pfaref_                   = initial_values.requireReal(InitialValue::pfaref);
          pref_                     = initial_values.requireReal(InitialValue::pref);
          iqcmd_                    = initial_values.requireReal(InitialValue::iqcmd);
          ipcmd_                    = initial_values.requireReal(InitialValue::ipcmd);
          pord_                     = initial_values.requireReal(InitialValue::pord);
          dip_                      = initial_values.requireReal(InitialValue::dip);
          block_                    = initial_values.requireReal(InitialValue::block);
          this->has_initial_values_ = true;
        }
        setDerivedParameters();
      }

      template <typename scalar_type, typename index_type>
      void Reece<scalar_type, index_type>::setDerivedParameters()
      {
        for (auto* t : {&Trv_, &Tr1_, &Tp_, &Tiq_, &Tpord_})
          if (*t >= 0)
            *t = std::max(*t, static_cast<RealT>(1e-3));
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Reece<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      void Reece<scalar_type, index_type>::initializeMonitor()
      {
        constexpr auto VMEAS   = static_cast<size_t>(InternalVariablesT::VMEAS);
        constexpr auto SDIP    = static_cast<size_t>(InternalVariablesT::SDIP);
        constexpr auto SBLK    = static_cast<size_t>(InternalVariablesT::SBLK);
        constexpr auto IPCMD   = static_cast<size_t>(InternalVariablesT::IPCMD);
        constexpr auto IQCMD   = static_cast<size_t>(InternalVariablesT::IQCMD);
        constexpr auto PORDSYS = static_cast<size_t>(InternalVariablesT::PORDSYS);

        using Variable = typename ModelDataT::MonitorableVariables;
        monitor_->set(Variable::ipcmd, [this]
                      { return y_.getData()[IPCMD]; });
        monitor_->set(Variable::iqcmd, [this]
                      { return y_.getData()[IQCMD]; });
        monitor_->set(Variable::pord, [this]
                      { return y_.getData()[PORDSYS]; });
        monitor_->set(Variable::vmeas, [this]
                      { return y_.getData()[VMEAS]; });
        monitor_->set(Variable::dip, [this]
                      { return y_.getData()[SDIP]; });
        monitor_->set(Variable::block, [this]
                      { return y_.getData()[SBLK]; });
      }

      template <typename scalar_type, typename index_type>
      template <typename T>
      T Reece<scalar_type, index_type>::rawReactive(const T* y, T lower, T upper) const
      {
        using V = InternalVariablesT;
        if (QFlag_ == 0)
          return y[static_cast<size_t>(V::IQINJ)] + y[static_cast<size_t>(V::QV)];
        const T controller = QFlag_ == 1 ? y[static_cast<size_t>(V::XPIV)] + Kvp_ * y[static_cast<size_t>(V::EV)] : y[static_cast<size_t>(V::XPIQ)] + Kqp_ * y[static_cast<size_t>(V::EQ)];
        return y[static_cast<size_t>(V::IQINJ)] + Math::clamp(controller, lower, upper);
      }

      template <typename scalar_type, typename index_type>
      void Reece<scalar_type, index_type>::evaluateRoots(RealT* roots) const
      {
        const RealT v = static_cast<RealT>(y_.getData()[static_cast<size_t>(InternalVariablesT::VMEAS)]);
        roots[0]      = v - Vdip_;
        roots[1]      = v - Vup_;
        roots[2]      = v - Vblkl_;
        roots[3]      = v - Vblkh_;
        roots[4]      = hold_p_until_ > 0 ? this->time_ - hold_p_until_ : -1;
        roots[5]      = hold_q_until_ > 0 ? this->time_ - hold_q_until_ : -1;
        roots[6]      = unblock_at_ > 0 ? this->time_ - unblock_at_ : -1;
      }

      template <typename scalar_type, typename index_type>
      void Reece<scalar_type, index_type>::handleRoots(const int* direction)
      {
        if (direction[4])
          hold_p_until_ = 0;
        if (direction[5])
          hold_q_until_ = 0;
        if (direction[6])
        {
          unblock_at_ = 0;
          blocking_   = false;
        }
        if (direction[0] < 0 || direction[1] > 0)
        {
          dipping_      = true;
          hold_p_until_ = hold_q_until_ = 0;
        }
        else if (direction[0] > 0 || direction[1] < 0)
        {
          // Sample the left limits before changing the current priority.
          const auto*   y    = y_.getData();
          const auto    v    = y[static_cast<size_t>(InternalVariablesT::VMEAS)];
          const auto    ip   = y[static_cast<size_t>(InternalVariablesT::IPCMD)];
          const auto    iq   = y[static_cast<size_t>(InternalVariablesT::IQCMD)];
          const ScalarT high = reactiveLimit(v, ip, PqflagFRT_);
          held_ip_           = static_cast<RealT>(this->toComponentBase(ip));
          held_ipmax_        = static_cast<RealT>(activeLimit(v, iq, PqflagFRT_));
          held_iq_           = Thld_ < 0 ? Iqfrz_ : static_cast<RealT>(rawReactive(y, -std::abs(high), high));
          if (Thld2_ > 0)
            hold_p_until_ = this->time_ + Thld2_;
          if (Thld_ != 0)
            hold_q_until_ = this->time_ + std::abs(Thld_);
          dipping_ = false;
        }
        if (direction[2] < 0 || direction[3] > 0)
        {
          blocking_   = true;
          unblock_at_ = 0;
        }
        else if (direction[2] > 0 || direction[3] < 0)
        {
          if (Tblkdelay_ > 0)
            unblock_at_ = this->time_ + Tblkdelay_;
          else
            blocking_ = false;
        }
      }
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
