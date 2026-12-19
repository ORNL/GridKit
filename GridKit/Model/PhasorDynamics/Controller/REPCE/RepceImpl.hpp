/**
 * @file RepceImpl.hpp
 * @brief REPCE equations and initialization.
 */
#pragma once
#include <algorithm>
#include <cmath>
#include <limits>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REPCE/Repce.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      using Log = ::GridKit::Utilities::Logger;

      // Frequency deadbands can be much narrower than the shared smooth ramp.
      template <typename scalar_type, typename index_type>
      template <typename ValueT>
      [[gnu::always_inline]] inline ValueT Repce<scalar_type, index_type>::frequencyResponse(const ValueT& df, RealT lower, RealT upper, RealT minimum, RealT maximum, RealT down, RealT up)
      {
        const auto positive = [](const ValueT& x)
        { return 0.5 * (x + std::abs(x)); };
        const ValueT error   = positive(df - upper) - positive(lower - df);
        const ValueT limited = error + positive(minimum - error) - positive(error - maximum);
        return up * positive(limited) - down * positive(-limited);
      }

      template <typename scalar_type, typename index_type>
      Repce<scalar_type, index_type>::Repce(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_  = static_cast<IdxT>(Utilities::enum_size<InternalVariablesT>());
        size_ += static_cast<IdxT>(2 * (units_ - 1) + shunts_);
      }

      template <typename scalar_type, typename index_type>
      Repce<scalar_type, index_type>::~Repce() = default;

      template <typename scalar_type, typename index_type>
      int Repce<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Repce<scalar_type, index_type>::allocate()
      {
        constexpr auto QEXT = static_cast<size_t>(InternalVariablesT::QEXT);
        constexpr auto PEXT = static_cast<size_t>(InternalVariablesT::PEXT);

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
        const auto signal_size = Utilities::enum_size<ExternalVariablesT>() + units_ - 1;
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);
        wb_.resize(2);
        wb_.setToZero();
        auto* y = y_.getData();
        if (auto port = ports_.out.template get<RepceSignalOutputs::pext>())
        {
          port.link(&y[PEXT], &this->getVariableIndex(static_cast<IdxT>(PEXT)));
        }
        if (auto port = ports_.out.template get<RepceSignalOutputs::qext>())
        {
          port.link(&y[QEXT], &this->getVariableIndex(static_cast<IdxT>(QEXT)));
        }
        for (size_t i = 0; units_ > 1 && i < units_; ++i)
        {
          auto&      p = ports_.out[numbered(RepceSignalOutputs::pext1, i)];
          auto&      q = ports_.out[numbered(RepceSignalOutputs::qext1, i)];
          const auto j = unitQ(i);
          if (p)
            p.link(&y[j + 1], &this->getVariableIndex(static_cast<IdxT>(j + 1)));
          if (q)
            q.link(&y[j], &this->getVariableIndex(static_cast<IdxT>(j)));
        }
        for (size_t i = 0; i < shunts_; ++i)
        {
          auto&      port = ports_.out[numbered(RepceSignalOutputs::shunt1, i)];
          const auto j    = shuntIndex(i);
          if (port)
            port.link(&y[j], &this->getVariableIndex(static_cast<IdxT>(j)));
        }
        allocated_ = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Repce<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Repce");
        bus_ports_.verify(checks);
        checks.check(std::isfinite(va_system_base_) && va_system_base_ > 0, "system power base must be positive");
        checks.check(std::isfinite(va_component_base_) && va_component_base_ > 0, "component power base must be positive");
        for (auto key : Utilities::enum_values<typename ModelDataT::SignalInputs>())
        {
          const auto& port = ports_.in[key];
          if (port.connected() && !port.linked())
            checks.fail(std::format("{} signal attached with no linked source", Utilities::enum_name(key)));
        }
        checks.check(mva_ >= 0 && RefFlag_ >= 0 && RefFlag_ <= 4 && std::floor(RefFlag_) == RefFlag_, "invalid base or control mode");
        checks.check(Vfrz_ < Vfrzhigh_ && Tfrz_ >= 0, "invalid freeze settings");
        checks.check(-1 <= pfmin_ && pfmin_ < 0 && pfmax_ > 0 && pfmax_ <= 1, "invalid power factor bounds");
        checks.check(!Ffwrd_flag_ || (Pefd_flag_ && Kig_ > 0), "active feedforward requires feedback and integral action");
        checks.check(!QVCntrlMode_ || ki_ > 0, "voltage commands require integral action");
        checks.check(RefFlag_ != 3 || Kdqdv_ > 0, "droop mode requires positive Kdqdv");
        checks.check(Tfltr_ > 0 && Tq_ > 0 && Tp_ > 0 && Tc_ > 0 && Tqv_ > 0 && Tfv_ > 0 && Tfrq_ > 0 && Tpfr_ > 0 && Tsfr_ > 0 && Tlag_ > 0, "invalid time constant");
        checks.check(Kc_ >= 0 && Kdqdv_ >= 0 && Kpqv_ >= 0 && Kiqv_ >= 0 && Kpq_ >= 0 && Kiq_ >= 0 && Kpv_ >= 0 && Kiv_ >= 0 && Kpg_ >= 0 && Kig_ >= 0 && Ddn_ >= 0 && Dup_ >= 0 && Ddn1_ >= 0 && Dup1_ >= 0, "negative gain");
        checks.check(Dbdqv_ >= 0 && dbd1q_ <= 0 && dbd2q_ >= 0 && dbd1v_ <= 0 && dbd2v_ >= 0 && fdbd1_ <= 0 && fdbd2_ >= 0 && fdbd3_ <= 0 && fdbd4_ >= 0, "deadbands must contain zero");
        checks.check(Prmin_ < 0 && Prmax_ > 0 && Qrmin_ < 0 && Qrmax_ > 0 && Vrmin_ < 0 && Vrmax_ > 0 && dprmin_ < 0 && dprmax_ > 0 && dqrefmin_ < 0 && dqrefmax_ > 0, "rate limits must span zero");
        checks.check(Vrefmin_ <= Vrefmax_ && Qrefmin_ <= Qrefmax_ && Qminpom_ <= Qmaxpom_ && Eqvmin_ <= Eqvmax_ && Qemin_ <= Qemax_ && Vemin_ <= Vemax_ && Qimin_ <= Qimax_ && Qmin_ <= Qmax_ && Vmin_ <= Vmax_, "invalid reactive limits");
        checks.check(frmin_ <= frmax_ && dfmin_ <= dfmax_ && dfmin1_ <= dfmax1_ && Prefmin_ <= Prefmax_ && femin_ <= femax_ && Pimin_ <= Pimax_ && Pmin_ <= Pmax_, "invalid active limits");
        RealT z{}, w{};
        for (size_t i = 0; i < units_; ++i)
        {
          const auto& u = unit_[i];
          checks.check(u.rating > 0 && u.kz >= 0 && u.kz <= 1 && u.kw >= 0 && u.kw <= 1, "invalid unit rating or participation");
          checks.check(u.online == 0 || u.online == 1, "online must be binary");
          z += u.online * u.rating * u.kz;
          w += u.online * u.rating * (QVCntrlMode_ ? 1 : u.kw);
        }
        checks.check(z > 0 && w > 0, "plant needs online P and Q participation");
        if (shunts_)
        {
          checks.check(Tdelay1_ >= 0 && Tdelay2_ >= 0 && Tmssbrk_ >= 0 && Tout_ >= 0, "negative shunt delay");
          checks.check(Qdn2_ < Qdn1_ && Qdn1_ < 0 && Qup1_ > 0 && Qup1_ < Qup2_, "invalid shunt thresholds");
        }

        return checks;
      }

      /// Validate the local equilibrium before publishing any outputs.
      template <typename scalar_type, typename index_type>
      int Repce<scalar_type, index_type>::initialize()
      {
        constexpr auto VLDC   = static_cast<size_t>(InternalVariablesT::VLDC);
        constexpr auto VMEAS  = static_cast<size_t>(InternalVariablesT::VMEAS);
        constexpr auto VDROOP = static_cast<size_t>(InternalVariablesT::VDROOP);
        constexpr auto PMEAS  = static_cast<size_t>(InternalVariablesT::PMEAS);
        constexpr auto QMEAS  = static_cast<size_t>(InternalVariablesT::QMEAS);
        constexpr auto FMEAS  = static_cast<size_t>(InternalVariablesT::FMEAS);
        constexpr auto PF1    = static_cast<size_t>(InternalVariablesT::PF1);
        constexpr auto PF2    = static_cast<size_t>(InternalVariablesT::PF2);
        constexpr auto PLIM   = static_cast<size_t>(InternalVariablesT::PLIM);
        constexpr auto QLIM   = static_cast<size_t>(InternalVariablesT::QLIM);
        constexpr auto XPIQV  = static_cast<size_t>(InternalVariablesT::XPIQV);
        constexpr auto QQV    = static_cast<size_t>(InternalVariablesT::QQV);
        constexpr auto XPIQ   = static_cast<size_t>(InternalVariablesT::XPIQ);
        constexpr auto XPIP   = static_cast<size_t>(InternalVariablesT::XPIP);
        constexpr auto XCMD   = static_cast<size_t>(InternalVariablesT::XCMD);
        constexpr auto PCMD   = static_cast<size_t>(InternalVariablesT::PCMD);
        constexpr auto VCTRL  = static_cast<size_t>(InternalVariablesT::VCTRL);
        constexpr auto PSET   = static_cast<size_t>(InternalVariablesT::PSET);
        constexpr auto QSET   = static_cast<size_t>(InternalVariablesT::QSET);
        constexpr auto EQV    = static_cast<size_t>(InternalVariablesT::EQV);
        constexpr auto EQ     = static_cast<size_t>(InternalVariablesT::EQ);
        constexpr auto EP     = static_cast<size_t>(InternalVariablesT::EP);
        constexpr auto ONLINE = static_cast<size_t>(ExternalVariablesT::ONLINE);

        if (!this->readyToInitialize("Repce"))
          return 1;
        const auto    bus                 = bus_ports_.template get<ModelDataT::Buses::bus>();
        const ScalarT wb[]                = {bus->initialVr(), bus->initialVi()};
        ScalarT       ws[signal_capacity] = {ScalarT{ir_}, ScalarT{ii_}, ScalarT{p_}, ScalarT{q_}, ScalarT{freq_}, ScalarT{freqref_}, ScalarT{vaux_}, ScalarT{paux_}, ScalarT{vref_}, ScalarT{qref_}, ScalarT{pfref_}, ScalarT{pref_}, ScalarT{qinv_}, ScalarT{online_}};
        ScalarT       y[capacity]{};
        const RealT   vr = static_cast<RealT>(wb[0]), vi = static_cast<RealT>(wb[1]);
        const RealT   v = std::hypot(vr, vi);
        if (v < Vfrz_ || v > Vfrzhigh_)
        {
          Log::error() << "Repce: initial voltage outside recovery band\n";
          return 1;
        }
        const RealT ir = this->toComponentBase(ir_), ii = this->toComponentBase(ii_);
        const RealT p = this->toComponentBase(p_), q = this->toComponentBase(q_);
        const RealT ldc  = std::hypot(vr - Rc_ * ir + Xc_ * ii, vi - Rc_ * ii - Xc_ * ir);
        const RealT ctrl = VcompFlag_ ? ldc : v + Kc_ * q;
        const RealT freq = Math::clamp(freq_, frmin_, frmax_);
        const RealT df   = freqref_ - freq;
        const RealT pf1  = frequencyResponse(df, fdbd1_, fdbd2_, dfmin_, dfmax_, Ddn_, Dup_);
        const RealT pf2  = frequencyResponse(df, fdbd3_, fdbd4_, dfmin1_, dfmax1_, Ddn1_, Dup1_);
        const RealT plim = this->toComponentBase(pref_);
        const RealT qlim = Math::clamp(this->toComponentBase(qref_), Qrefmin_, Qrefmax_);
        const RealT pset = Math::clamp(plim + this->toComponentBase(paux_) + Freqflag_ * pf1 + SFRflag_ * pf2, Prefmin_, Prefmax_);
        mode_            = RefFlag_ == 2 && std::abs(p) < 0.01 ? 0 : static_cast<int>(RefFlag_);
        if (mode_ == 2 && (pfref_ == 0 || std::abs(pfref_) > 1))
          return 1;
        qlower_          = PFlimFlag_ ? std::abs(p) * slope(pfmin_) : Qminpom_;
        qupper_          = PFlimFlag_ ? std::abs(p) * slope(pfmax_) : Qmaxpom_;
        const RealT vref = Math::clamp(vref_, Vrefmin_, Vrefmax_) + vaux_;
        const RealT eqv  = Math::clamp(vref - v, Eqvmin_, Eqvmax_);
        const RealT qqv  = mode_ != 4 ? 0 : Kiqv_ == 0 ? Math::clamp(Kpqv_ * eqv, qlower_, qupper_)
                                                       : q;
        const RealT qset = reactiveSetpoint(qlim, vref - v, pfref_, Pfdbk_Flag_ ? pset : p, qqv);
        const RealT eq   = reactiveError(vref - ctrl, qset - q);
        const RealT ep   = Math::clamp(pset - Pefd_flag_ * p, femin_, femax_);

        pcmd_ = xcmd_ = 0;
        for (size_t i = 0; i < units_; ++i)
        {
          const auto& u    = unit_[i];
          ws[ONLINE + i]   = u.online;
          y[unitQ(i)]      = u.qext;
          y[unitQ(i) + 1]  = u.pext;
          pcmd_           += u.online * u.pext;
          xcmd_           += u.online * u.qext;
        }
        pcmd_            = this->toComponentBase(pcmd_);
        xcmd_            = QVCntrlMode_ ? vtavg_ : this->toComponentBase(xcmd_);
        const RealT loss = pset * pset + qset * qset;
        RealT       input, control;
        if (mode_ == 4 && Kiqv_ != 0)
        {
          if (!Math::iclamp(qqv, qlower_, qupper_, input))
            return 1;
          y[XPIQV] = input - Kpqv_ * eqv;
        }
        if (ki_ != 0)
        {
          if (!Math::iclamp(xcmd_, xmin_, xmax_, control) || !Math::iclamp(control - Qffwrd_flag_ * qset - Xloss_ * loss, Qimin_, Qimax_, input))
            return 1;
          y[XPIQ] = input - kp_ * eq;
        }
        if (Kig_ != 0)
        {
          if (!Math::iclamp(pcmd_, Pmin_, Pmax_, control) || !Math::iclamp(control - Ffwrd_flag_ * pset - Rloss_ * loss, Pimin_, Pimax_, input))
            return 1;
          y[XPIP] = input - Kpg_ * ep;
        }
        y[VLDC]   = ldc;
        y[VMEAS]  = v;
        y[VDROOP] = Kc_ * q;
        y[PMEAS]  = p;
        y[QMEAS]  = q;
        y[FMEAS]  = freq;
        y[PF1]    = pf1;
        y[PF2]    = pf2;
        y[PLIM]   = plim;
        y[QLIM]   = qlim;
        y[QQV]    = qqv;
        y[XCMD]   = xcmd_;
        y[PCMD]   = pcmd_;
        y[VCTRL]  = ctrl;
        y[PSET]   = pset;
        y[QSET]   = qset;
        y[EQV]    = eqv;
        y[EQ]     = eq;
        y[EP]     = ep;
        frozen_   = false;
        thaw_ = operation_ = 0;
        stage_ = pending_ = 0;
        for (size_t i = 0; i < shunts_; ++i)
        {
          shunt_[i].closed    = closed_[i];
          shunt_[i].available = 0;
          y[shuntIndex(i)]    = static_cast<RealT>(closed_[i]);
        }
        if (shunts_)
        {
          const RealT mvar = qinv_ * va_system_base_ / 1e6;
          stage_           = mvar > Qup2_ ? 2 : mvar > Qup1_ ? 1
                                            : mvar < Qdn2_   ? -2
                                            : mvar < Qdn1_   ? -1
                                                             : 0;
          scheduleShunt();
        }

        return this->finishInitialization(*this, y, wb, ws, static_cast<size_t>(size_));
      }

      template <typename scalar_type, typename index_type>
      int Repce<scalar_type, index_type>::tagDifferentiable()
      {
        constexpr auto VLDC   = static_cast<size_t>(InternalVariablesT::VLDC);
        constexpr auto VMEAS  = static_cast<size_t>(InternalVariablesT::VMEAS);
        constexpr auto VDROOP = static_cast<size_t>(InternalVariablesT::VDROOP);
        constexpr auto PMEAS  = static_cast<size_t>(InternalVariablesT::PMEAS);
        constexpr auto QMEAS  = static_cast<size_t>(InternalVariablesT::QMEAS);
        constexpr auto FMEAS  = static_cast<size_t>(InternalVariablesT::FMEAS);
        constexpr auto PF1    = static_cast<size_t>(InternalVariablesT::PF1);
        constexpr auto PF2    = static_cast<size_t>(InternalVariablesT::PF2);
        constexpr auto PLIM   = static_cast<size_t>(InternalVariablesT::PLIM);
        constexpr auto QLIM   = static_cast<size_t>(InternalVariablesT::QLIM);
        constexpr auto XPIQV  = static_cast<size_t>(InternalVariablesT::XPIQV);
        constexpr auto QQV    = static_cast<size_t>(InternalVariablesT::QQV);
        constexpr auto XPIQ   = static_cast<size_t>(InternalVariablesT::XPIQ);
        constexpr auto XPIP   = static_cast<size_t>(InternalVariablesT::XPIP);
        constexpr auto XCMD   = static_cast<size_t>(InternalVariablesT::XCMD);
        constexpr auto PCMD   = static_cast<size_t>(InternalVariablesT::PCMD);
        constexpr auto QEXT   = static_cast<size_t>(InternalVariablesT::QEXT);
        constexpr auto PEXT   = static_cast<size_t>(InternalVariablesT::PEXT);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VLDC]   = true;
        tag_[VMEAS]  = true;
        tag_[VDROOP] = true;
        tag_[PMEAS]  = true;
        tag_[QMEAS]  = true;
        tag_[FMEAS]  = true;
        tag_[PF1]    = true;
        tag_[PF2]    = true;
        tag_[PLIM]   = true;
        tag_[QLIM]   = true;
        tag_[XPIQV]  = true;
        tag_[QQV]    = true;
        tag_[XPIQ]   = true;
        tag_[XPIP]   = true;
        tag_[XCMD]   = true;
        tag_[PCMD]   = true;
        tag_[QEXT]   = true;
        tag_[PEXT]   = true;
        for (size_t i = 1; i < units_; ++i)
        {
          tag_[unitQ(i)]     = true;
          tag_[unitQ(i) + 1] = true;
        }
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Repce<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Repce<scalar_type, index_type>::setSignalIndices()
      {
        constexpr auto IR      = static_cast<size_t>(ExternalVariablesT::IR);
        constexpr auto II      = static_cast<size_t>(ExternalVariablesT::II);
        constexpr auto P       = static_cast<size_t>(ExternalVariablesT::P);
        constexpr auto Q       = static_cast<size_t>(ExternalVariablesT::Q);
        constexpr auto FREQ    = static_cast<size_t>(ExternalVariablesT::FREQ);
        constexpr auto FREQREF = static_cast<size_t>(ExternalVariablesT::FREQREF);
        constexpr auto VAUX    = static_cast<size_t>(ExternalVariablesT::VAUX);
        constexpr auto PAUX    = static_cast<size_t>(ExternalVariablesT::PAUX);
        constexpr auto VREF    = static_cast<size_t>(ExternalVariablesT::VREF);
        constexpr auto QREF    = static_cast<size_t>(ExternalVariablesT::QREF);
        constexpr auto PFREF   = static_cast<size_t>(ExternalVariablesT::PFREF);
        constexpr auto PREF    = static_cast<size_t>(ExternalVariablesT::PREF);
        constexpr auto QINV    = static_cast<size_t>(ExternalVariablesT::QINV);
        constexpr auto ONLINE  = static_cast<size_t>(ExternalVariablesT::ONLINE);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<RepceSignalInputs::ir>())
          ws_indices_[IR] = port.signalVariableIndex();
        if (auto port = ports_.in.template get<RepceSignalInputs::ii>())
          ws_indices_[II] = port.signalVariableIndex();
        if (auto port = ports_.in.template get<RepceSignalInputs::p>())
          ws_indices_[P] = port.signalVariableIndex();
        if (auto port = ports_.in.template get<RepceSignalInputs::q>())
          ws_indices_[Q] = port.signalVariableIndex();
        if (auto port = ports_.in.template get<RepceSignalInputs::freq>())
          ws_indices_[FREQ] = port.signalVariableIndex();
        if (auto port = ports_.in.template get<RepceSignalInputs::freqref>())
          ws_indices_[FREQREF] = port.signalVariableIndex();
        if (auto port = ports_.in.template get<RepceSignalInputs::vaux>())
          ws_indices_[VAUX] = port.signalVariableIndex();
        if (auto port = ports_.in.template get<RepceSignalInputs::paux>())
          ws_indices_[PAUX] = port.signalVariableIndex();
        if (auto port = ports_.in.template get<RepceSignalInputs::vref>())
          ws_indices_[VREF] = port.signalVariableIndex();
        if (auto port = ports_.in.template get<RepceSignalInputs::qref>())
          ws_indices_[QREF] = port.signalVariableIndex();
        if (auto port = ports_.in.template get<RepceSignalInputs::pfref>())
          ws_indices_[PFREF] = port.signalVariableIndex();
        if (auto port = ports_.in.template get<RepceSignalInputs::pref>())
          ws_indices_[PREF] = port.signalVariableIndex();
        if (auto port = ports_.in.template get<RepceSignalInputs::qinv>())
          ws_indices_[QINV] = port.signalVariableIndex();
        if (auto port = ports_.in.template get<RepceSignalInputs::online>())
          ws_indices_[ONLINE] = port.signalVariableIndex();
        for (size_t i = 0; units_ > 1 && i < units_; ++i)
        {
          const auto& port = ports_.in[numbered(RepceSignalInputs::online1, i)];
          if (port)
            ws_indices_[ONLINE + i] = port.signalVariableIndex();
        }
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Repce<scalar_type, index_type>::evaluateResidual()
      {
        constexpr auto IR      = static_cast<size_t>(ExternalVariablesT::IR);
        constexpr auto II      = static_cast<size_t>(ExternalVariablesT::II);
        constexpr auto P       = static_cast<size_t>(ExternalVariablesT::P);
        constexpr auto Q       = static_cast<size_t>(ExternalVariablesT::Q);
        constexpr auto FREQ    = static_cast<size_t>(ExternalVariablesT::FREQ);
        constexpr auto FREQREF = static_cast<size_t>(ExternalVariablesT::FREQREF);
        constexpr auto VAUX    = static_cast<size_t>(ExternalVariablesT::VAUX);
        constexpr auto PAUX    = static_cast<size_t>(ExternalVariablesT::PAUX);
        constexpr auto VREF    = static_cast<size_t>(ExternalVariablesT::VREF);
        constexpr auto QREF    = static_cast<size_t>(ExternalVariablesT::QREF);
        constexpr auto PFREF   = static_cast<size_t>(ExternalVariablesT::PFREF);
        constexpr auto PREF    = static_cast<size_t>(ExternalVariablesT::PREF);
        constexpr auto QINV    = static_cast<size_t>(ExternalVariablesT::QINV);
        constexpr auto ONLINE  = static_cast<size_t>(ExternalVariablesT::ONLINE);

        auto* ws = ws_.getData();
        ws[IR]   = ir_;
        if (auto port = ports_.in.template get<RepceSignalInputs::ir>())
          ws[IR] = port.readSignal();
        ws[II] = ii_;
        if (auto port = ports_.in.template get<RepceSignalInputs::ii>())
          ws[II] = port.readSignal();
        ws[P] = p_;
        if (auto port = ports_.in.template get<RepceSignalInputs::p>())
          ws[P] = port.readSignal();
        ws[Q] = q_;
        if (auto port = ports_.in.template get<RepceSignalInputs::q>())
          ws[Q] = port.readSignal();
        ws[FREQ] = freq_;
        if (auto port = ports_.in.template get<RepceSignalInputs::freq>())
          ws[FREQ] = port.readSignal();
        ws[FREQREF] = freqref_;
        if (auto port = ports_.in.template get<RepceSignalInputs::freqref>())
          ws[FREQREF] = port.readSignal();
        ws[VAUX] = vaux_;
        if (auto port = ports_.in.template get<RepceSignalInputs::vaux>())
          ws[VAUX] = port.readSignal();
        ws[PAUX] = paux_;
        if (auto port = ports_.in.template get<RepceSignalInputs::paux>())
          ws[PAUX] = port.readSignal();
        ws[VREF] = vref_;
        if (auto port = ports_.in.template get<RepceSignalInputs::vref>())
          ws[VREF] = port.readSignal();
        ws[QREF] = qref_;
        if (auto port = ports_.in.template get<RepceSignalInputs::qref>())
          ws[QREF] = port.readSignal();
        ws[PFREF] = pfref_;
        if (auto port = ports_.in.template get<RepceSignalInputs::pfref>())
          ws[PFREF] = port.readSignal();
        ws[PREF] = pref_;
        if (auto port = ports_.in.template get<RepceSignalInputs::pref>())
          ws[PREF] = port.readSignal();
        ws[QINV] = qinv_;
        if (auto port = ports_.in.template get<RepceSignalInputs::qinv>())
          ws[QINV] = port.readSignal();
        ws[ONLINE] = online_;
        if (auto port = ports_.in.template get<RepceSignalInputs::online>())
          ws[ONLINE] = port.readSignal();
        auto*      wb  = wb_.getData();
        const auto bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        wb[0]          = bus->Vr();
        wb[1]          = bus->Vi();
        for (size_t i = 0; units_ > 1 && i < units_; ++i)
        {
          const auto& port = ports_.in[numbered(RepceSignalInputs::online1, i)];
          ws[ONLINE + i]   = port ? port.readSignal() : ScalarT{unit_[i].online};
        }
        evaluateInternalResidual(y_.getData(), yp_.getData(), wb, ws, f_.getData());
        f_.setDataUpdated();
        return 0;
      }

      /// Internal equations in model variable order.
      template <typename scalar_type, typename index_type>
      template <typename ValueT>
      [[gnu::always_inline]] inline int Repce<scalar_type, index_type>::evaluateInternalResidual(const ValueT* y, [[maybe_unused]] const ValueT* yp, [[maybe_unused]] const ValueT* wb, const ValueT* ws, ValueT* f)
      {
        constexpr auto VLDC    = static_cast<size_t>(InternalVariablesT::VLDC);
        constexpr auto VMEAS   = static_cast<size_t>(InternalVariablesT::VMEAS);
        constexpr auto VDROOP  = static_cast<size_t>(InternalVariablesT::VDROOP);
        constexpr auto PMEAS   = static_cast<size_t>(InternalVariablesT::PMEAS);
        constexpr auto QMEAS   = static_cast<size_t>(InternalVariablesT::QMEAS);
        constexpr auto FMEAS   = static_cast<size_t>(InternalVariablesT::FMEAS);
        constexpr auto PF1     = static_cast<size_t>(InternalVariablesT::PF1);
        constexpr auto PF2     = static_cast<size_t>(InternalVariablesT::PF2);
        constexpr auto PLIM    = static_cast<size_t>(InternalVariablesT::PLIM);
        constexpr auto QLIM    = static_cast<size_t>(InternalVariablesT::QLIM);
        constexpr auto XPIQV   = static_cast<size_t>(InternalVariablesT::XPIQV);
        constexpr auto QQV     = static_cast<size_t>(InternalVariablesT::QQV);
        constexpr auto XPIQ    = static_cast<size_t>(InternalVariablesT::XPIQ);
        constexpr auto XPIP    = static_cast<size_t>(InternalVariablesT::XPIP);
        constexpr auto XCMD    = static_cast<size_t>(InternalVariablesT::XCMD);
        constexpr auto PCMD    = static_cast<size_t>(InternalVariablesT::PCMD);
        constexpr auto VCTRL   = static_cast<size_t>(InternalVariablesT::VCTRL);
        constexpr auto PSET    = static_cast<size_t>(InternalVariablesT::PSET);
        constexpr auto QSET    = static_cast<size_t>(InternalVariablesT::QSET);
        constexpr auto EQV     = static_cast<size_t>(InternalVariablesT::EQV);
        constexpr auto EQ      = static_cast<size_t>(InternalVariablesT::EQ);
        constexpr auto EP      = static_cast<size_t>(InternalVariablesT::EP);
        constexpr auto SFRZ    = static_cast<size_t>(InternalVariablesT::SFRZ);
        constexpr auto IR      = static_cast<size_t>(ExternalVariablesT::IR);
        constexpr auto II      = static_cast<size_t>(ExternalVariablesT::II);
        constexpr auto P       = static_cast<size_t>(ExternalVariablesT::P);
        constexpr auto Q       = static_cast<size_t>(ExternalVariablesT::Q);
        constexpr auto FREQ    = static_cast<size_t>(ExternalVariablesT::FREQ);
        constexpr auto FREQREF = static_cast<size_t>(ExternalVariablesT::FREQREF);
        constexpr auto VAUX    = static_cast<size_t>(ExternalVariablesT::VAUX);
        constexpr auto PAUX    = static_cast<size_t>(ExternalVariablesT::PAUX);
        constexpr auto VREF    = static_cast<size_t>(ExternalVariablesT::VREF);
        constexpr auto QREF    = static_cast<size_t>(ExternalVariablesT::QREF);
        constexpr auto PFREF   = static_cast<size_t>(ExternalVariablesT::PFREF);
        constexpr auto PREF    = static_cast<size_t>(ExternalVariablesT::PREF);
        constexpr auto ONLINE  = static_cast<size_t>(ExternalVariablesT::ONLINE);

        const auto   ir = this->toComponentBase(ws[IR]), ii = this->toComponentBase(ws[II]);
        const auto   p = this->toComponentBase(ws[P]), q = this->toComponentBase(ws[Q]);
        const ValueT vr = wb[0] - Rc_ * ir + Xc_ * ii, vi = wb[1] - Rc_ * ii - Xc_ * ir;
        const ValueT v    = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);
        const ValueT ldc  = std::sqrt(vr * vr + vi * vi);
        const ValueT df   = ws[FREQREF] - y[FMEAS];
        const ValueT d1   = frequencyResponse(df, fdbd1_, fdbd2_, dfmin_, dfmax_, Ddn_, Dup_);
        const ValueT d2   = frequencyResponse(df, fdbd3_, fdbd4_, dfmin1_, dfmax1_, Ddn1_, Dup1_);
        const ValueT vref = Math::clamp(ws[VREF], Vrefmin_, Vrefmax_) + ws[VAUX];
        const ValueT loss = y[PSET] * y[PSET] + y[QSET] * y[QSET];
        const ValueT yqv  = Math::clamp(y[XPIQV] + Kpqv_ * y[EQV], qlower_, qupper_);
        const ValueT yq   = Math::clamp(y[XPIQ] + kp_ * y[EQ], Qimin_, Qimax_);
        const ValueT ypwr = Math::clamp(y[XPIP] + Kpg_ * y[EP], Pimin_, Pimax_);
        const ValueT uq   = Math::clamp(yq + static_cast<RealT>(Qffwrd_flag_) * y[QSET] + Xloss_ * loss, xmin_, xmax_);
        const ValueT up   = Math::clamp(ypwr + static_cast<RealT>(Ffwrd_flag_) * y[PSET] + Rloss_ * loss, Pmin_, Pmax_);
        const ValueT g    = ONE<RealT> - y[SFRZ];
        f[VLDC]           = -yp[VLDC] + (ldc - y[VLDC]) / Tfltr_;
        f[VMEAS]          = -yp[VMEAS] + (v - y[VMEAS]) / Tfltr_;
        f[VDROOP]         = -yp[VDROOP] + (Kc_ * q - y[VDROOP]) / Tc_;
        f[PMEAS]          = -yp[PMEAS] + (p - y[PMEAS]) / Tp_;
        f[QMEAS]          = -yp[QMEAS] + (q - y[QMEAS]) / Tq_;
        f[FMEAS]          = -yp[FMEAS] + (Math::clamp(ws[FREQ], frmin_, frmax_) - y[FMEAS]) / Tfrq_;
        f[PF1]            = -yp[PF1] + (d1 - y[PF1]) / Tpfr_;
        f[PF2]            = -yp[PF2] + (d2 - y[PF2]) / Tsfr_;
        f[PLIM]           = -yp[PLIM] + Math::aslew((this->toComponentBase(ws[PREF]) - y[PLIM]) / epsilon, dprmin_, dprmax_);
        f[QLIM]           = -yp[QLIM] + Math::aslew((Math::clamp(this->toComponentBase(ws[QREF]), Qrefmin_, Qrefmax_) - y[QLIM]) / epsilon, dqrefmin_, dqrefmax_);
        f[XPIQV]          = -yp[XPIQV] + (mode_ == 4 ? g * Math::antiwindup(y[XPIQV], Kiqv_ * y[EQV], qlower_, qupper_) : ValueT{0.0});
        f[QQV]            = -yp[QQV] + (mode_ == 4 ? g * (yqv - y[QQV]) / Tqv_ : ValueT{0.0});
        f[XPIQ]           = -yp[XPIQ] + g * Math::antiwindup(y[XPIQ], ki_ * y[EQ], Qimin_, Qimax_);
        f[XPIP]           = -yp[XPIP] + g * Math::antiwindup(y[XPIP], Kig_ * y[EP], Pimin_, Pimax_);
        f[XCMD]           = -yp[XCMD] + g * Math::aslew((uq - y[XCMD]) / Tfv_, xrmin_, xrmax_);
        f[PCMD]           = -yp[PCMD] + g * Math::aslew((up - y[PCMD]) / Tlag_, Prmin_, Prmax_);

        RealT z{}, w{};
        for (size_t i = 0; i < units_; ++i)
        {
          if (ws[ONLINE + i] > HALF<RealT>)
          {
            const auto& u  = unit_[i];
            z             += u.rating * u.kz;
            w             += u.rating * (QVCntrlMode_ ? 1 : u.kw);
          }
        }
        for (size_t i = 0; i < units_; ++i)
        {
          const auto&  u      = unit_[i];
          const auto   j      = unitQ(i);
          const bool   online = ws[ONLINE + i] > HALF<RealT>;
          const RealT  az     = z > 0 ? u.rating * u.kz / z : 0;
          const RealT  aw     = w > 0 ? u.rating * u.kw / w : 0;
          const ValueT dx     = y[XCMD] - xcmd_;
          const ValueT dq     = QVCntrlMode_ ? dx : aw * this->toSystemBase(dx);
          const ValueT dp     = az * this->toSystemBase(y[PCMD] - pcmd_);
          f[j]                = -yp[j] + static_cast<RealT>(online) * (u.qext + dq - y[j]) / u.tw;
          f[j + 1]            = -yp[j + 1] + static_cast<RealT>(online) * (u.pext + dp - y[j + 1]) / u.tz;
        }

        f[VCTRL] = -y[VCTRL] + (VcompFlag_ ? y[VLDC] : y[VMEAS] + y[VDROOP]);
        f[PSET]  = -y[PSET] + Math::clamp(y[PLIM] + this->toComponentBase(ws[PAUX]) + static_cast<RealT>(Freqflag_) * y[PF1] + static_cast<RealT>(SFRflag_) * y[PF2], Prefmin_, Prefmax_);
        f[QSET]  = -y[QSET] + reactiveSetpoint(y[QLIM], vref - y[VMEAS], ws[PFREF], Pfdbk_Flag_ ? y[PSET] : y[PMEAS], y[QQV]);
        f[EQV]   = -y[EQV] + Math::clamp(vref - y[VMEAS], Eqvmin_, Eqvmax_);
        f[EQ]    = -y[EQ] + reactiveError(vref - y[VCTRL], y[QSET] - y[QMEAS]);
        f[EP]    = -y[EP] + Math::clamp(y[PSET] - static_cast<RealT>(Pefd_flag_) * y[PMEAS], femin_, femax_);
        f[SFRZ]  = -y[SFRZ] + static_cast<RealT>(frozen_);
        for (size_t i = 0; i < shunts_; ++i)
        {
          const auto j = shuntIndex(i);
          f[j]         = -y[j] + static_cast<RealT>(shunt_[i].closed);
        }

        return 0;
      }

      template <typename scalar_type, typename index_type>
      void Repce<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;
        const Model::ParameterReader parameters(data, "Repce");
        mva_         = parameters.readReal(Params::mva).value_or(mva_);
        RefFlag_     = parameters.readReal(Params::RefFlag).value_or(RefFlag_);
        VcompFlag_   = parameters.readBool(Params::VcompFlag).value_or(VcompFlag_);
        QVCntrlMode_ = parameters.readBool(Params::QVCntrlMode).value_or(QVCntrlMode_);
        PFlimFlag_   = parameters.readBool(Params::PFlimFlag).value_or(PFlimFlag_);
        Qffwrd_flag_ = parameters.readBool(Params::Qffwrd_flag).value_or(Qffwrd_flag_);
        Pefd_flag_   = parameters.readBool(Params::Pefd_flag).value_or(Pefd_flag_);
        Ffwrd_flag_  = parameters.readBool(Params::Ffwrd_flag).value_or(Ffwrd_flag_);
        Pfdbk_Flag_  = parameters.readBool(Params::Pfdbk_Flag).value_or(Pfdbk_Flag_);
        Freqflag_    = parameters.readBool(Params::Freqflag).value_or(Freqflag_);
        SFRflag_     = parameters.readBool(Params::SFRflag).value_or(SFRflag_);
        Tfltr_       = parameters.readReal(Params::Tfltr).value_or(Tfltr_);
        Tq_          = parameters.readReal(Params::Tq).value_or(Tq_);
        Tp_          = parameters.readReal(Params::Tp).value_or(Tp_);
        Rc_          = parameters.readReal(Params::Rc).value_or(Rc_);
        Xc_          = parameters.readReal(Params::Xc).value_or(Xc_);
        Kc_          = parameters.readReal(Params::Kc).value_or(Kc_);
        Tc_          = parameters.readReal(Params::Tc).value_or(Tc_);
        Vfrz_        = parameters.requireReal(Params::Vfrz);
        Vfrzhigh_    = parameters.requireReal(Params::Vfrzhigh);
        Tfrz_        = parameters.readReal(Params::Tfrz).value_or(Tfrz_);
        Vrefmin_     = parameters.readReal(Params::Vrefmin).value_or(Vrefmin_);
        Vrefmax_     = parameters.readReal(Params::Vrefmax).value_or(Vrefmax_);
        Qrefmin_     = parameters.requireReal(Params::Qrefmin);
        Qrefmax_     = parameters.requireReal(Params::Qrefmax);
        dqrefmin_    = parameters.readReal(Params::dqrefmin).value_or(dqrefmin_);
        dqrefmax_    = parameters.readReal(Params::dqrefmax).value_or(dqrefmax_);
        pfmin_       = parameters.readReal(Params::pfmin).value_or(pfmin_);
        pfmax_       = parameters.readReal(Params::pfmax).value_or(pfmax_);
        Qminpom_     = parameters.readReal(Params::Qminpom).value_or(Qminpom_);
        Qmaxpom_     = parameters.readReal(Params::Qmaxpom).value_or(Qmaxpom_);
        Kdqdv_       = parameters.readReal(Params::Kdqdv).value_or(Kdqdv_);
        Dbdqv_       = parameters.readReal(Params::Dbdqv).value_or(Dbdqv_);
        Kpqv_        = RefFlag_ == 4 ? parameters.requireReal(Params::Kpqv) : parameters.readReal(Params::Kpqv).value_or(Kpqv_);
        Kiqv_        = RefFlag_ == 4 ? parameters.requireReal(Params::Kiqv) : parameters.readReal(Params::Kiqv).value_or(Kiqv_);
        Eqvmin_      = parameters.readReal(Params::Eqvmin).value_or(Eqvmin_);
        Eqvmax_      = parameters.readReal(Params::Eqvmax).value_or(Eqvmax_);
        Tqv_         = parameters.readReal(Params::Tqv).value_or(Tqv_);
        dbd1q_       = parameters.readReal(Params::dbd1q).value_or(dbd1q_);
        dbd2q_       = parameters.readReal(Params::dbd2q).value_or(dbd2q_);
        dbd1v_       = parameters.readReal(Params::dbd1v).value_or(dbd1v_);
        dbd2v_       = parameters.readReal(Params::dbd2v).value_or(dbd2v_);
        Qemin_       = parameters.readReal(Params::Qemin).value_or(Qemin_);
        Qemax_       = parameters.readReal(Params::Qemax).value_or(Qemax_);
        Vemin_       = parameters.readReal(Params::Vemin).value_or(Vemin_);
        Vemax_       = parameters.readReal(Params::Vemax).value_or(Vemax_);
        Kpq_         = parameters.requireReal(Params::Kpq);
        Kiq_         = parameters.requireReal(Params::Kiq);
        Kpv_         = parameters.requireReal(Params::Kpv);
        Kiv_         = parameters.requireReal(Params::Kiv);
        if (QVCntrlMode_ || RefFlag_ == 1 || Kiq_ == 0)
          Qffwrd_flag_ = false;
        Qimin_   = Qffwrd_flag_ ? parameters.requireReal(Params::Qimin) : parameters.readReal(Params::Qimin).value_or(Qimin_);
        Qimax_   = Qffwrd_flag_ ? parameters.requireReal(Params::Qimax) : parameters.readReal(Params::Qimax).value_or(Qimax_);
        Qmin_    = parameters.requireReal(Params::Qmin);
        Qmax_    = parameters.requireReal(Params::Qmax);
        Vmin_    = parameters.readReal(Params::Vmin).value_or(Vmin_);
        Vmax_    = parameters.readReal(Params::Vmax).value_or(Vmax_);
        Qrmin_   = parameters.readReal(Params::Qrmin).value_or(Qrmin_);
        Qrmax_   = parameters.readReal(Params::Qrmax).value_or(Qrmax_);
        Vrmin_   = parameters.readReal(Params::Vrmin).value_or(Vrmin_);
        Vrmax_   = parameters.readReal(Params::Vrmax).value_or(Vrmax_);
        Tfv_     = parameters.readReal(Params::Tfv).value_or(Tfv_);
        Tfrq_    = parameters.readReal(Params::Tfrq).value_or(Tfrq_);
        frmin_   = parameters.requireReal(Params::frmin);
        frmax_   = parameters.requireReal(Params::frmax);
        fdbd1_   = parameters.requireReal(Params::fdbd1);
        fdbd2_   = parameters.requireReal(Params::fdbd2);
        fdbd3_   = parameters.requireReal(Params::fdbd3);
        fdbd4_   = parameters.requireReal(Params::fdbd4);
        dfmin_   = parameters.requireReal(Params::dfmin);
        dfmax_   = parameters.requireReal(Params::dfmax);
        dfmin1_  = parameters.requireReal(Params::dfmin1);
        dfmax1_  = parameters.requireReal(Params::dfmax1);
        Ddn_     = parameters.requireReal(Params::Ddn);
        Dup_     = parameters.requireReal(Params::Dup);
        Ddn1_    = parameters.requireReal(Params::Ddn1);
        Dup1_    = parameters.requireReal(Params::Dup1);
        Tpfr_    = parameters.readReal(Params::Tpfr).value_or(Tpfr_);
        Tsfr_    = parameters.readReal(Params::Tsfr).value_or(Tsfr_);
        dprmin_  = parameters.readReal(Params::dprmin).value_or(dprmin_);
        dprmax_  = parameters.readReal(Params::dprmax).value_or(dprmax_);
        Prefmin_ = parameters.readReal(Params::Prefmin).value_or(Prefmin_);
        Prefmax_ = parameters.readReal(Params::Prefmax).value_or(Prefmax_);
        femin_   = parameters.readReal(Params::femin).value_or(femin_);
        femax_   = parameters.readReal(Params::femax).value_or(femax_);
        Kpg_     = parameters.requireReal(Params::Kpg);
        Kig_     = parameters.requireReal(Params::Kig);
        Pimin_   = Ffwrd_flag_ ? parameters.requireReal(Params::Pimin) : parameters.readReal(Params::Pimin).value_or(Pimin_);
        Pimax_   = Ffwrd_flag_ ? parameters.requireReal(Params::Pimax) : parameters.readReal(Params::Pimax).value_or(Pimax_);
        Pmin_    = parameters.readReal(Params::Pmin).value_or(Pmin_);
        Pmax_    = parameters.readReal(Params::Pmax).value_or(Pmax_);
        Prmin_   = parameters.readReal(Params::Prmin).value_or(Prmin_);
        Prmax_   = parameters.readReal(Params::Prmax).value_or(Prmax_);
        Tlag_    = parameters.readReal(Params::Tlag).value_or(Tlag_);
        Rloss_   = parameters.readReal(Params::Rloss).value_or(Rloss_);
        Xloss_   = parameters.readReal(Params::Xloss).value_or(Xloss_);
        shunts_  = shuntCount(data);
        Qdn1_    = shunts_ ? parameters.requireReal(Params::Qdn1) : 0;
        Qdn2_    = shunts_ ? parameters.requireReal(Params::Qdn2) : 0;
        Qup1_    = shunts_ ? parameters.requireReal(Params::Qup1) : 0;
        Qup2_    = shunts_ ? parameters.requireReal(Params::Qup2) : 0;
        Tdelay1_ = shunts_ ? parameters.requireReal(Params::Tdelay1) : 0;
        Tdelay2_ = shunts_ ? parameters.requireReal(Params::Tdelay2) : 0;
        Tmssbrk_ = parameters.readReal(Params::Tmssbrk).value_or(Tmssbrk_);
        Tout_    = parameters.readReal(Params::Tout).value_or(Tout_);
        units_   = unitCount(data);
        if (units_ == 0)
          throw std::invalid_argument("Repce: mva1 is required");
        for (size_t i = 0; i < REPCE_MAX_UNITS; ++i)
        {
          if (i < units_)
          {
            auto& u  = unit_[i];
            u.rating = parameters.requireReal(numbered(Params::mva1, i));
            u.kz     = parameters.readReal(numbered(Params::Kz1, i)).value_or(1);
            u.kw     = parameters.readReal(numbered(Params::Kw1, i)).value_or(1);
            u.tz     = parameters.readNonNegative(numbered(Params::Tz1, i)).value_or(0);
            u.tw     = parameters.readNonNegative(numbered(Params::Tw1, i)).value_or(0);
          }
          else
          {
            for (auto key : {Params::mva1, Params::Kz1, Params::Kw1, Params::Tz1, Params::Tw1})
              if (data.parameters.contains(numbered(key, i)))
                throw std::invalid_argument("Repce: unit parameters must be consecutive");
          }
          if (i < shunts_)
            shunt_[i].reactor = parameters.readBool(numbered(Params::reactor1, i)).value_or(false);
          else if (data.parameters.contains(numbered(Params::reactor1, i)))
            throw std::invalid_argument("Repce: undefined shunt");
        }

        if (!data.initial_values.empty())
        {
          using InitialValue = typename ModelDataT::InitialValues;
          const Model::InitialValueReader initial_values(data, "Repce");
          ir_      = initial_values.requireReal(InitialValue::ir);
          ii_      = initial_values.requireReal(InitialValue::ii);
          p_       = initial_values.requireReal(InitialValue::p);
          q_       = initial_values.requireReal(InitialValue::q);
          freq_    = initial_values.requireReal(InitialValue::freq);
          freqref_ = initial_values.requireReal(InitialValue::freqref);
          vaux_    = initial_values.requireReal(InitialValue::vaux);
          paux_    = initial_values.requireReal(InitialValue::paux);
          vref_    = initial_values.requireReal(InitialValue::vref);
          qref_    = initial_values.requireReal(InitialValue::qref);
          pfref_   = initial_values.requireReal(InitialValue::pfref);
          pref_    = initial_values.requireReal(InitialValue::pref);
          if (shunts_)
            qinv_ = initial_values.requireReal(InitialValue::qinv);
          if (units_ == 1)
            online_ = initial_values.requireReal(InitialValue::online);
          if (units_ == 1)
            pext_ = initial_values.requireReal(InitialValue::pext);
          if (units_ == 1)
            qext_ = initial_values.requireReal(InitialValue::qext);
          if (QVCntrlMode_)
            vtavg_ = initial_values.requireReal(InitialValue::vtavg);
          for (size_t i = 0; i < units_; ++i)
          {
            auto& u  = unit_[i];
            u.online = units_ == 1 ? online_ : initial_values.requireReal(numbered(InitialValue::online1, i));
            u.pext   = units_ == 1 ? pext_ : initial_values.requireReal(numbered(InitialValue::pext1, i));
            u.qext   = units_ == 1 ? qext_ : initial_values.requireReal(numbered(InitialValue::qext1, i));
          }
          for (size_t i = 0; i < shunts_; ++i)
          {
            const auto value = initial_values.requireReal(numbered(InitialValue::shunt1, i));
            if (value != 0 && value != 1)
              throw std::invalid_argument("Repce: shunt status must be binary");
            closed_[i] = value == 1;
          }

          this->has_initial_values_ = true;
        }
        setDerivedParameters();
      }

      template <typename scalar_type, typename index_type>
      void Repce<scalar_type, index_type>::setDerivedParameters()
      {
        RealT rating{};
        for (size_t i = 0; i < units_; ++i)
        {
          auto& u  = unit_[i];
          rating  += u.online * u.rating;
          u.tz     = std::max(u.tz, epsilon);
          u.tw     = std::max(u.tw, epsilon);
        }
        this->setComponentBase((mva_ == 0 ? rating : mva_) * static_cast<RealT>(1e6));
        for (auto* t : {&Tfltr_, &Tc_, &Tp_, &Tq_, &Tfrq_, &Tpfr_, &Tsfr_, &Tqv_, &Tfv_, &Tlag_})
          if (*t >= 0)
            *t = std::max(*t, epsilon);
        kp_    = RefFlag_ == 1 ? Kpv_ : Kpq_;
        ki_    = RefFlag_ == 1 ? Kiv_ : Kiq_;
        xmin_  = QVCntrlMode_ ? Vmin_ : Qmin_;
        xmax_  = QVCntrlMode_ ? Vmax_ : Qmax_;
        xrmin_ = QVCntrlMode_ ? Vrmin_ : Qrmin_;
        xrmax_ = QVCntrlMode_ ? Vrmax_ : Qrmax_;
        if (QVCntrlMode_ || RefFlag_ == 1 || ki_ == 0)
        {
          Xloss_ = Rloss_ = 0;
        }
        if (Kig_ == 0)
          Xloss_ = Rloss_ = 0;
        if (!Pefd_flag_ && Kig_ == 0)
          Pfdbk_Flag_ = false;
        if (!Qffwrd_flag_)
        {
          Qimin_ = xmin_;
          Qimax_ = xmax_;
        }
        if (!Ffwrd_flag_)
        {
          Pimin_ = Pmin_;
          Pimax_ = Pmax_;
        }
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Repce<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      void Repce<scalar_type, index_type>::initializeMonitor()
      {
        constexpr auto VMEAS = static_cast<size_t>(InternalVariablesT::VMEAS);
        constexpr auto PMEAS = static_cast<size_t>(InternalVariablesT::PMEAS);
        constexpr auto QMEAS = static_cast<size_t>(InternalVariablesT::QMEAS);
        constexpr auto QEXT  = static_cast<size_t>(InternalVariablesT::QEXT);
        constexpr auto PEXT  = static_cast<size_t>(InternalVariablesT::PEXT);
        constexpr auto SFRZ  = static_cast<size_t>(InternalVariablesT::SFRZ);

        using Variable = typename ModelDataT::MonitorableVariables;
        monitor_->set(Variable::pext, [this]
                      { return y_.getData()[PEXT]; });
        monitor_->set(Variable::qext, [this]
                      { return y_.getData()[QEXT]; });
        monitor_->set(Variable::vmeas, [this]
                      { return y_.getData()[VMEAS]; });
        monitor_->set(Variable::pmeas, [this]
                      { return y_.getData()[PMEAS]; });
        monitor_->set(Variable::qmeas, [this]
                      { return y_.getData()[QMEAS]; });
        monitor_->set(Variable::frz, [this]
                      { return y_.getData()[SFRZ]; });
        for (size_t i = 0; units_ > 1 && i < units_; ++i)
        {
          monitor_->set(numbered(Variable::pext1, i), [this, i]
                        { return y_.getData()[unitQ(i) + 1]; });
          monitor_->set(numbered(Variable::qext1, i), [this, i]
                        { return y_.getData()[unitQ(i)]; });
        }
      }

      template <typename scalar_type, typename index_type>
      void Repce<scalar_type, index_type>::evaluateRoots(RealT* roots) const
      {
        const auto v = static_cast<RealT>(y_.getData()[static_cast<size_t>(InternalVariablesT::VMEAS)]);
        roots[0]     = v - Vfrz_;
        roots[1]     = v - Vfrzhigh_;
        roots[2]     = thaw_ > 0 ? this->time_ - thaw_ : -1;
        if (!shunts_)
          return;
        const auto& port = ports_.in[RepceSignalInputs::qinv];
        const RealT q    = (port ? static_cast<RealT>(port.readSignal()) : qinv_) * va_system_base_ / 1e6;
        roots[3]         = q - Qdn2_;
        roots[4]         = q - Qdn1_;
        roots[5]         = q - Qup1_;
        roots[6]         = q - Qup2_;
        roots[7]         = operation_ > 0 ? this->time_ - operation_ : -1;
      }

      template <typename scalar_type, typename index_type>
      void Repce<scalar_type, index_type>::scheduleShunt()
      {
        operation_ = 0;
        if (!stage_)
          return;
        const bool up   = stage_ > 0;
        RealT      wait = std::numeric_limits<RealT>::max();
        for (size_t i = 0; i < shunts_; ++i)
        {
          const auto& s = shunt_[i];
          if (s.closed == (s.reactor == up))
            wait = std::min(wait, std::max(ZERO<RealT>, s.available - this->time_));
        }
        if (wait == std::numeric_limits<RealT>::max())
          return;
        const auto delay = std::abs(stage_) == 2 ? Tdelay2_ : Tdelay1_;
        operation_       = this->time_ + std::max({wait, delay, static_cast<RealT>(1e-10)});
      }

      template <typename scalar_type, typename index_type>
      void Repce<scalar_type, index_type>::handleRoots(const int* direction)
      {
        if (direction[2])
        {
          frozen_ = false;
          thaw_   = 0;
        }
        if (direction[0] < 0 || direction[1] > 0)
        {
          frozen_ = true;
          thaw_   = 0;
        }
        else if (direction[0] > 0 || direction[1] < 0)
        {
          if (Tfrz_ > 0)
            thaw_ = this->time_ + Tfrz_;
          else
            frozen_ = false;
        }
        if (!shunts_)
          return;
        for (int j = 3; j <= 6; ++j)
        {
          if (!direction[j])
            continue;
          stage_ = j - 5 + (direction[j] > 0 ? 1 : 0);
          if (!pending_)
            scheduleShunt();
        }
        if (!direction[7] || (!pending_ && (!stage_ || operation_ > this->time_)))
          return;
        if (!pending_)
        {
          // Open the opposite bank before closing a new shunt.
          for (bool open : {true, false})
          {
            for (size_t i = 0; i < shunts_; ++i)
            {
              const auto& s = shunt_[i];
              if (s.closed == open && s.reactor == (open == (stage_ > 0)) && s.available <= this->time_)
              {
                pending_ = static_cast<int>(i) + 1;
                break;
              }
            }
            if (pending_)
              break;
          }
          if (!pending_)
          {
            scheduleShunt();
            return;
          }
          if (Tmssbrk_ > 0)
          {
            operation_ = this->time_ + Tmssbrk_;
            return;
          }
        }
        auto& s  = shunt_[static_cast<size_t>(pending_ - 1)];
        s.closed = !s.closed;
        if (!s.closed && !s.reactor)
          s.available = this->time_ + Tout_;
        pending_ = 0;
        scheduleShunt();
      }

    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
