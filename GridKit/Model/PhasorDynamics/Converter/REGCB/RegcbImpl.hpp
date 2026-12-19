/**
 * @file RegcbImpl.hpp
 * @brief REGCB equations and initialization.
 */
#pragma once
#include <algorithm>
#include <cmath>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/REGCB/Regcb.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      using Log = ::GridKit::Utilities::Logger;

      template <typename scalar_type, typename index_type>
      Regcb<scalar_type, index_type>::Regcb(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<InternalVariablesT>());
      }

      template <typename scalar_type, typename index_type>
      Regcb<scalar_type, index_type>::~Regcb() = default;

      template <typename scalar_type, typename index_type>
      int Regcb<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Regcb<scalar_type, index_type>::allocate()
      {
        constexpr auto IR  = static_cast<size_t>(InternalVariablesT::IR);
        constexpr auto II  = static_cast<size_t>(InternalVariablesT::II);
        constexpr auto PBR = static_cast<size_t>(InternalVariablesT::PBR);
        constexpr auto QBR = static_cast<size_t>(InternalVariablesT::QBR);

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
        h_.resize(2);
        h_.setToZero();
        auto* y = y_.getData();
        if (auto port = ports_.out.template get<RegcbSignalOutputs::ir>())
        {
          port.link(&y[IR], &this->getVariableIndex(static_cast<IdxT>(IR)));
        }
        if (auto port = ports_.out.template get<RegcbSignalOutputs::ii>())
        {
          port.link(&y[II], &this->getVariableIndex(static_cast<IdxT>(II)));
        }
        if (auto port = ports_.out.template get<RegcbSignalOutputs::pbranch>())
        {
          port.link(&y[PBR], &this->getVariableIndex(static_cast<IdxT>(PBR)));
        }
        if (auto port = ports_.out.template get<RegcbSignalOutputs::qbranch>())
        {
          port.link(&y[QBR], &this->getVariableIndex(static_cast<IdxT>(QBR)));
        }
        allocated_ = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Regcb<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Regcb");
        bus_ports_.verify(checks);
        checks.check(std::isfinite(va_system_base_) && va_system_base_ > 0, "system power base must be positive");
        checks.check(std::isfinite(va_component_base_) && va_component_base_ > 0, "component power base must be positive");
        for (auto key : Utilities::enum_values<typename ModelDataT::SignalInputs>())
        {
          const auto& port = ports_.in[key];
          if (port.connected() && !port.linked())
            checks.fail(std::format("{} signal attached with no linked source", Utilities::enum_name(key)));
        }
        checks.check(Tg_ > 0 && TM_ >= 0 && Te_ >= 0, "invalid converter time constants");
        checks.check(Xe_ > 0 && Re_ >= 0, "Xe must be positive and Re nonnegative");
        checks.check(Imax_ > 0 && Rpmax_ >= 0 && Rqmin_ <= 0 && Rqmax_ >= 0, "invalid current or rate limits");

        return checks;
      }

      /// Retain the most recent defined angle across zero terminal voltage.
      template <typename scalar_type, typename index_type>
      void Regcb<scalar_type, index_type>::acceptStep()
      {
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        const auto  vr  = static_cast<RealT>(bus->Vr());
        const auto  vi  = static_cast<RealT>(bus->Vi());
        const auto  vt  = std::hypot(vr, vi);
        if (vt > 0)
        {
          cos_angle_ = vr / vt;
          sin_angle_ = vi / vt;
        }
      }

      /// Validate the local equilibrium before publishing any outputs.
      template <typename scalar_type, typename index_type>
      int Regcb<scalar_type, index_type>::initialize()
      {
        constexpr auto IQ  = static_cast<size_t>(InternalVariablesT::IQ);
        constexpr auto XP  = static_cast<size_t>(InternalVariablesT::XP);
        constexpr auto VM  = static_cast<size_t>(InternalVariablesT::VM);
        constexpr auto EQ  = static_cast<size_t>(InternalVariablesT::EQ);
        constexpr auto ED  = static_cast<size_t>(InternalVariablesT::ED);
        constexpr auto VT  = static_cast<size_t>(InternalVariablesT::VT);
        constexpr auto IP  = static_cast<size_t>(InternalVariablesT::IP);
        constexpr auto IR  = static_cast<size_t>(InternalVariablesT::IR);
        constexpr auto II  = static_cast<size_t>(InternalVariablesT::II);
        constexpr auto PBR = static_cast<size_t>(InternalVariablesT::PBR);
        constexpr auto QBR = static_cast<size_t>(InternalVariablesT::QBR);

        if (!this->readyToInitialize("Regcb"))
          return 1;
        const auto    bus  = bus_ports_.template get<ModelDataT::Buses::bus>();
        const ScalarT wb[] = {bus->initialVr(), bus->initialVi()};
        const ScalarT ws[] = {ScalarT{ipcmd_}, ScalarT{iqcmd_}, ScalarT{block_}};
        ScalarT       y[Utilities::enum_size<InternalVariablesT>()]{};
        const RealT   vr = static_cast<RealT>(wb[0]);
        const RealT   vi = static_cast<RealT>(wb[1]);
        const RealT   vt = std::hypot(vr, vi);
        if (block_ != 0 || vt <= 0 || this->toComponentBase(std::hypot(ir_, ii_)) > Imax_ + INITIAL_STATE_TOLERANCE<RealT>)
        {
          Log::error() << "Regcb: blocked, zero voltage or excessive terminal current\n";
          return 1;
        }
        cos_angle_     = vr / vt;
        sin_angle_     = vi / vt;
        const RealT ip = this->toComponentBase(ipcmd_);
        const RealT iq = this->toComponentBase(iqcmd_);
        const RealT a  = RateFlag_ ? Math::max(vt, static_cast<RealT>(0.01)) : ONE<RealT>;
        y[IQ]          = iq;
        y[XP]          = a * ip;
        y[VM]          = vt;
        y[EQ]          = Xe_ * ip - Re_ * iq;
        y[ED]          = vt + Re_ * ip + Xe_ * iq;
        y[VT]          = vt;
        y[IP]          = ip;
        y[IR]          = ir_;
        y[II]          = ii_;
        y[PBR]         = pbranch_;
        y[QBR]         = qbranch_;

        return this->finishInitialization(*this, y, wb, ws);
      }

      template <typename scalar_type, typename index_type>
      int Regcb<scalar_type, index_type>::tagDifferentiable()
      {
        constexpr auto IQ = static_cast<size_t>(InternalVariablesT::IQ);
        constexpr auto XP = static_cast<size_t>(InternalVariablesT::XP);
        constexpr auto VM = static_cast<size_t>(InternalVariablesT::VM);
        constexpr auto EQ = static_cast<size_t>(InternalVariablesT::EQ);
        constexpr auto ED = static_cast<size_t>(InternalVariablesT::ED);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[IQ] = true;
        tag_[XP] = true;
        tag_[VM] = true;
        tag_[EQ] = true;
        tag_[ED] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Regcb<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Regcb<scalar_type, index_type>::setSignalIndices()
      {
        constexpr auto IPCMD = static_cast<size_t>(ExternalVariablesT::IPCMD);
        constexpr auto IQCMD = static_cast<size_t>(ExternalVariablesT::IQCMD);
        constexpr auto SBLK  = static_cast<size_t>(ExternalVariablesT::SBLK);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<RegcbSignalInputs::ipcmd>())
          ws_indices_[IPCMD] = port.signalVariableIndex();
        if (auto port = ports_.in.template get<RegcbSignalInputs::iqcmd>())
          ws_indices_[IQCMD] = port.signalVariableIndex();
        if (auto port = ports_.in.template get<RegcbSignalInputs::block>())
          ws_indices_[SBLK] = port.signalVariableIndex();
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Regcb<scalar_type, index_type>::evaluateResidual()
      {
        constexpr auto IPCMD = static_cast<size_t>(ExternalVariablesT::IPCMD);
        constexpr auto IQCMD = static_cast<size_t>(ExternalVariablesT::IQCMD);
        constexpr auto SBLK  = static_cast<size_t>(ExternalVariablesT::SBLK);

        auto* ws  = ws_.getData();
        ws[IPCMD] = ipcmd_;
        if (auto port = ports_.in.template get<RegcbSignalInputs::ipcmd>())
          ws[IPCMD] = port.readSignal();
        ws[IQCMD] = iqcmd_;
        if (auto port = ports_.in.template get<RegcbSignalInputs::iqcmd>())
          ws[IQCMD] = port.readSignal();
        ws[SBLK] = block_;
        if (auto port = ports_.in.template get<RegcbSignalInputs::block>())
          ws[SBLK] = port.readSignal();
        auto*      wb  = wb_.getData();
        const auto bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        wb[0]          = bus->Vr();
        wb[1]          = bus->Vi();
        evaluateInternalResidual(y_.getData(), yp_.getData(), wb, ws, f_.getData());
        f_.setDataUpdated();
        auto* h = h_.getData();
        evaluateBusResidual(y_.getData(), yp_.getData(), wb, h);
        bus->Ir() += h[0];
        bus->Ii() += h[1];
        bus->getResidual().setDataUpdated();
        return 0;
      }

      /// Internal equations in model variable order.
      template <typename scalar_type, typename index_type>
      template <typename ValueT>
      [[gnu::always_inline]] inline int Regcb<scalar_type, index_type>::evaluateInternalResidual(const ValueT* y, [[maybe_unused]] const ValueT* yp, [[maybe_unused]] const ValueT* wb, const ValueT* ws, ValueT* f)
      {
        constexpr auto IQ    = static_cast<size_t>(InternalVariablesT::IQ);
        constexpr auto XP    = static_cast<size_t>(InternalVariablesT::XP);
        constexpr auto VM    = static_cast<size_t>(InternalVariablesT::VM);
        constexpr auto EQ    = static_cast<size_t>(InternalVariablesT::EQ);
        constexpr auto ED    = static_cast<size_t>(InternalVariablesT::ED);
        constexpr auto VT    = static_cast<size_t>(InternalVariablesT::VT);
        constexpr auto IP    = static_cast<size_t>(InternalVariablesT::IP);
        constexpr auto IR    = static_cast<size_t>(InternalVariablesT::IR);
        constexpr auto II    = static_cast<size_t>(InternalVariablesT::II);
        constexpr auto PBR   = static_cast<size_t>(InternalVariablesT::PBR);
        constexpr auto QBR   = static_cast<size_t>(InternalVariablesT::QBR);
        constexpr auto IPCMD = static_cast<size_t>(ExternalVariablesT::IPCMD);
        constexpr auto IQCMD = static_cast<size_t>(ExternalVariablesT::IQCMD);
        constexpr auto SBLK  = static_cast<size_t>(ExternalVariablesT::SBLK);

        const ValueT a    = RateFlag_ ? Math::max(y[VM], static_cast<RealT>(0.01)) : ValueT{1.0};
        const ValueT fp   = (a * this->toComponentBase(ws[IPCMD]) - y[XP]) / Tg_;
        const ValueT fq   = (this->toComponentBase(ws[IQCMD]) - y[IQ]) / Tg_;
        ValueT       rate = fq;
        if (qbranch_ > 0 && Rqmax_ > 0)
          rate = Math::min(fq, Rqmax_);
        if (qbranch_ < 0 && Rqmin_ < 0)
          rate = Math::max(fq, Rqmin_);
        f[IQ] = -yp[IQ] + rate;
        f[XP] = -yp[XP] + Math::rrpwr(y[XP], fp, Rpmax_);
        f[VM] = -yp[VM] + (y[VT] - y[VM]) / TM_;
        f[EQ] = -yp[EQ] + (Xe_ * y[IP] - Re_ * y[IQ] - y[EQ]) / Te_;
        f[ED] = -yp[ED] + (y[VT] + Re_ * y[IP] + Xe_ * y[IQ] - y[ED]) / Te_;

        // Limit the priority current first, then use the remaining circle radius.
        const ValueT id      = conductance_ * (y[ED] - y[VT]) - susceptance_ * y[EQ];
        const ValueT iq      = susceptance_ * (y[ED] - y[VT]) + conductance_ * y[EQ];
        const ValueT high    = Pqflag_ ? id : iq;
        const ValueT low     = Pqflag_ ? iq : id;
        const ValueT limited = HALF<RealT> * (std::abs(high + Imax_) - std::abs(high - Imax_));
        const ValueT margin  = (Imax_ - limited) * (Imax_ + limited);
        const ValueT radius  = margin > ZERO<RealT> ? std::sqrt(margin) : ValueT{0.0};
        const ValueT other   = HALF<RealT> * (std::abs(low + radius) - std::abs(low - radius));
        const ValueT d       = (ONE<RealT> - ws[SBLK]) * (Pqflag_ ? limited : other);
        const ValueT q       = (ONE<RealT> - ws[SBLK]) * (Pqflag_ ? other : limited);
        const ValueT c       = y[VT] > ZERO<RealT> ? wb[0] / y[VT] : ValueT{cos_angle_};
        const ValueT s       = y[VT] > ZERO<RealT> ? wb[1] / y[VT] : ValueT{sin_angle_};
        f[VT]                = -y[VT] * y[VT] + wb[0] * wb[0] + wb[1] * wb[1];
        f[IP]                = -a * y[IP] + y[XP];
        f[IR]                = -this->toComponentBase(y[IR]) + c * d - s * q;
        f[II]                = -this->toComponentBase(y[II]) + s * d + c * q;
        f[PBR]               = -y[PBR] + wb[0] * y[IR] + wb[1] * y[II];
        f[QBR]               = -y[QBR] + wb[1] * y[IR] - wb[0] * y[II];

        return 0;
      }

      template <typename scalar_type, typename index_type>
      [[gnu::always_inline]] inline int Regcb<scalar_type, index_type>::evaluateBusResidual(const ScalarT* y, [[maybe_unused]] const ScalarT* yp, [[maybe_unused]] const ScalarT* wb, ScalarT* h)
      {
        constexpr auto IR = static_cast<size_t>(InternalVariablesT::IR);
        constexpr auto II = static_cast<size_t>(InternalVariablesT::II);

        h[0] = y[IR];
        h[1] = y[II];
        return 0;
      }

      template <typename scalar_type, typename index_type>
      void Regcb<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;
        const Model::ParameterReader parameters(data, "Regcb");
        mva_      = parameters.requireReal(Params::mva);
        Tg_       = parameters.readReal(Params::Tg).value_or(Tg_);
        TM_       = parameters.readReal(Params::TM).value_or(TM_);
        Te_       = parameters.readReal(Params::Te).value_or(Te_);
        Rqmin_    = parameters.readReal(Params::Rqmin).value_or(Rqmin_);
        Rqmax_    = parameters.readReal(Params::Rqmax).value_or(Rqmax_);
        Rpmax_    = parameters.readReal(Params::Rpmax).value_or(Rpmax_);
        RateFlag_ = parameters.readBool(Params::RateFlag).value_or(RateFlag_);
        Re_       = parameters.readReal(Params::Re).value_or(Re_);
        Xe_       = parameters.readReal(Params::Xe).value_or(Xe_);
        Imax_     = parameters.readReal(Params::Imax).value_or(Imax_);
        Pqflag_   = parameters.readBool(Params::Pqflag).value_or(Pqflag_);
        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));
        if (!data.initial_values.empty())
        {
          using InitialValue = typename ModelDataT::InitialValues;
          const Model::InitialValueReader initial_values(data, "Regcb");
          ipcmd_                    = initial_values.requireReal(InitialValue::ipcmd);
          iqcmd_                    = initial_values.requireReal(InitialValue::iqcmd);
          block_                    = initial_values.requireReal(InitialValue::block);
          ir_                       = initial_values.requireReal(InitialValue::ir);
          ii_                       = initial_values.requireReal(InitialValue::ii);
          pbranch_                  = initial_values.requireReal(InitialValue::pbranch);
          qbranch_                  = initial_values.requireReal(InitialValue::qbranch);
          this->has_initial_values_ = true;
        }
        setDerivedParameters();
      }

      template <typename scalar_type, typename index_type>
      void Regcb<scalar_type, index_type>::setDerivedParameters()
      {
        const RealT impedance = Re_ * Re_ + Xe_ * Xe_;
        if (impedance > 0)
        {
          conductance_ = Re_ / impedance;
          susceptance_ = -Xe_ / impedance;
        }
        for (auto* t : {&Tg_, &TM_, &Te_})
          if (*t >= 0 && (t != &Tg_ || *t > 0))
            *t = std::max(*t, static_cast<RealT>(1e-3));
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Regcb<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      void Regcb<scalar_type, index_type>::initializeMonitor()
      {
        constexpr auto EQ  = static_cast<size_t>(InternalVariablesT::EQ);
        constexpr auto ED  = static_cast<size_t>(InternalVariablesT::ED);
        constexpr auto IR  = static_cast<size_t>(InternalVariablesT::IR);
        constexpr auto II  = static_cast<size_t>(InternalVariablesT::II);
        constexpr auto PBR = static_cast<size_t>(InternalVariablesT::PBR);
        constexpr auto QBR = static_cast<size_t>(InternalVariablesT::QBR);

        using Variable = typename ModelDataT::MonitorableVariables;
        monitor_->set(Variable::ir, [this]
                      { return y_.getData()[IR]; });
        monitor_->set(Variable::ii, [this]
                      { return y_.getData()[II]; });
        monitor_->set(Variable::pbranch, [this]
                      { return y_.getData()[PBR]; });
        monitor_->set(Variable::qbranch, [this]
                      { return y_.getData()[QBR]; });
        monitor_->set(Variable::ed, [this]
                      { return y_.getData()[ED]; });
        monitor_->set(Variable::eq, [this]
                      { return y_.getData()[EQ]; });
      }
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
