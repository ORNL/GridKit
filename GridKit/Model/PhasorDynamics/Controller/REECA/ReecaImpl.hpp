/**
 * @file ReecaImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the REECA electrical control model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REECA/Reeca.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REECA/ReecaData.hpp>
#include <GridKit/Model/PhasorDynamics/ModelMath.hpp>
#include <GridKit/Model/PhasorDynamics/TimeConstants.hpp>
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
       * @brief Construct a REECA electrical control from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Reeca<scalar_type, index_type>::Reeca(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<ReecaInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<ReecaExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<ReecaCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Reeca<scalar_type, index_type>::~Reeca() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Reeca<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<ReecaSignalOutputs::iqcmd>())
        {
          port.link(&y[IQCMD], &indices[IQCMD]);
        }
        if (auto port = ports_.out.template get<ReecaSignalOutputs::ipcmd>())
        {
          port.link(&y[IPCMD], &indices[IPCMD]);
        }
        return 0;
      }

      /**
       * @brief Validate the REECA configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Reeca<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Reeca");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "MVABase must be positive");
        checks.check(Vdip_ < Vup_, "Vdip must be less than Vup");
        checks.check(dbd1_ <= ZERO<RealT> && dbd2_ >= ZERO<RealT>, "dbd1 must be nonpositive and dbd2 nonnegative");
        checks.check(Iql1_ <= Iqh1_, "Iql1 must not exceed Iqh1");
        checks.check(Thld_ == ZERO<RealT> && Thld2_ == ZERO<RealT>, "Thld and Thld2 must be 0; timed actions after a voltage dip are not modeled");
        checks.check(Qmin_ < Qmax_, "Qmin must be less than Qmax");
        checks.check(Vmin_ < Vmax_, "Vmin must be less than Vmax");
        checks.check(dPmin_ < ZERO<RealT> && dPmax_ > ZERO<RealT>, "dPmin must be negative and dPmax positive");
        checks.check(Pmin_ < Pmax_, "Pmin must be less than Pmax");
        checks.check(Imax_ > ZERO<RealT>, "Imax must be positive");
        checks.check(vq1_ < vq2_ && vq2_ < vq3_ && vq3_ < vq4_, "vq1 to vq4 must be strictly increasing");
        checks.check(vp1_ < vp2_ && vp2_ < vp3_ && vp3_ < vp4_, "vp1 to vp4 must be strictly increasing");
        checks.check(lq1_ >= ZERO<RealT> && lq2_ >= ZERO<RealT> && lq3_ >= ZERO<RealT> && lq4_ >= ZERO<RealT>, "lq1 to lq4 must be nonnegative");
        checks.check(lp1_ >= ZERO<RealT> && lp2_ >= ZERO<RealT> && lp3_ >= ZERO<RealT> && lp4_ >= ZERO<RealT>, "lp1 to lp4 must be nonnegative");
        checks.check(!Pflag_ || ports_.in.template get<ReecaSignalInputs::speed>().connected(), "Pflag needs the speed input signal");
        checks.check(ports_.out.template get<ReecaSignalOutputs::iqcmd>().connected(), "iqcmd output signal must be assigned");
        checks.check(ports_.out.template get<ReecaSignalOutputs::ipcmd>().connected(), "ipcmd output signal must be assigned");
        checks.check(ports_.in.template get<ReecaSignalInputs::pe>().connected(), "pe input signal must be assigned");
        checks.check(ports_.in.template get<ReecaSignalInputs::qgen>().connected(), "qgen input signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Reeca<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Reeca: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto*       y   = y_.getData();
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();

        const ScalarT ec = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);
        const ScalarT iqcmd{iqcmd_};
        const ScalarT ipcmd{ipcmd_};
        const ScalarT pe{this->toComponentBase(pe_)};
        const ScalarT qgen{this->toComponentBase(qgen_)};
        const ScalarT qext{qext_};
        const ScalarT pfaref{pfaref_};

        Vref_ = Vref0_;
        if (Vref0_ == ZERO<RealT>)
        {
          Vref_ = static_cast<RealT>(ec);
        }

        const ScalarT iqv   = Math::clamp(kqv_ * Math::deadband2(Vref_ - ec, dbd1_, dbd2_), Iql1_, Iqh1_);
        const ScalarT sdip  = Math::outside(ec, Vdip_, Vup_);
        const ScalarT iqinj = sdip * iqv;
        const ScalarT ih    = this->toComponentBase(pq_on_ * ipcmd + (ONE<RealT> - pq_on_) * iqcmd);
        const ScalarT icirc = sqrtramp((Imax_ - ih) * (Imax_ + ih));
        const ScalarT iqtab = lq1_ + Math::linseg(ec, vq1_, vq2_, lq2_ - lq1_) + Math::linseg(ec, vq2_, vq3_, lq3_ - lq2_) + Math::linseg(ec, vq3_, vq4_, lq4_ - lq3_);
        const ScalarT iptab = lp1_ + Math::linseg(ec, vp1_, vp2_, lp2_ - lp1_) + Math::linseg(ec, vp2_, vp3_, lp3_ - lp2_) + Math::linseg(ec, vp3_, vp4_, lp4_ - lp3_);
        const ScalarT iqmax = Math::min(pq_on_ * icirc + (ONE<RealT> - pq_on_) * Imax_, iqtab);
        const ScalarT qsel  = pf_on_ * pe * std::tan(pfaref) + (ONE<RealT> - pf_on_) * (direct_on_ * qext + (ONE<RealT> - direct_on_) * this->toComponentBase(qext));
        const ScalarT iq    = this->toComponentBase(iqcmd);
        const ScalarT ip    = this->toComponentBase(ipcmd);
        const ScalarT vsafe = Math::max(ec, Vdiv_);
        const ScalarT iqctl = iq - iqinj;

        ScalarT selected  = vsafe * iqctl;
        ScalarT integralq = Math::clamp(ec, Vmin_, Vmax_);
        ScalarT integralv{ZERO<RealT>};
        if (direct_on_ > ZERO<RealT>)
        {
          selected = ec - Vref1_;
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

        const ScalarT eq   = pi_on_ * (Math::clamp(qsel, Qmin_, Qmax_) - qgen);
        const ScalarT uq   = Kqp_ * eq + integralq;
        const ScalarT vpiq = Math::clamp(uq, Vmin_, Vmax_);
        const ScalarT ev   = pi_on_ * vpiq + direct_on_ * Math::clamp(qsel + Vref1_, Vmin_, Vmax_) - q_on_ * ec;
        const ScalarT uv   = Kvp_ * ev + integralv;

        y[VM]     = ec;
        y[PM]     = pe;
        y[XPIQ]   = integralq;
        y[XPIV]   = integralv;
        y[QV]     = (ONE<RealT> - q_on_) * iqctl;
        y[PORD]   = vsafe * ip;
        y[IQINJ]  = iqinj;
        y[IQV]    = iqv;
        y[QSEL]   = qsel;
        y[VPIQ]   = vpiq;
        y[IQTAB]  = iqtab;
        y[IPTAB]  = iptab;
        y[ICIRC]  = icirc;
        y[IQMAX]  = iqmax;
        y[IPMAX]  = Math::min(pq_on_ * Imax_ + (ONE<RealT> - pq_on_) * icirc, iptab);
        y[IQBASE] = Math::clamp(uv, -iqmax, iqmax);
        y[IQRAW]  = iq;
        y[IQCMD]  = iqcmd_;
        y[IPCMD]  = ipcmd_;

        w[OMEGA]  = ScalarT{speed_};
        w[PE]     = ScalarT{pe_};
        w[QGEN]   = ScalarT{qgen_};
        w[QEXT]   = ScalarT{qext_};
        w[PFAREF] = ScalarT{pfaref_};
        w[PREF]   = ScalarT{pref_};

        w_.setDataUpdated();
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
      int Reeca<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VM]    = true;
        tag_[PM]    = true;
        tag_[XPIQ]  = true;
        tag_[XPIV]  = true;
        tag_[QV]    = true;
        tag_[PORD]  = true;
        tag_[IQINJ] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Reeca<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VR]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Reeca<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Reeca<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Reeca<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Reeca<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT vm     = y[VM];
        const ScalarT pm     = y[PM];
        const ScalarT xpiq   = y[XPIQ];
        const ScalarT xpiv   = y[XPIV];
        const ScalarT qv     = y[QV];
        const ScalarT pord   = y[PORD];
        const ScalarT iqinj  = y[IQINJ];
        const ScalarT iqv    = y[IQV];
        const ScalarT qsel   = y[QSEL];
        const ScalarT vpiq   = y[VPIQ];
        const ScalarT iqtab  = y[IQTAB];
        const ScalarT iptab  = y[IPTAB];
        const ScalarT icirc  = y[ICIRC];
        const ScalarT iqmax  = y[IQMAX];
        const ScalarT ipmax  = y[IPMAX];
        const ScalarT iqbase = y[IQBASE];
        const ScalarT iqraw  = y[IQRAW];
        const ScalarT iqcmd  = y[IQCMD];
        const ScalarT ipcmd  = y[IPCMD];

        const ScalarT vm_dot    = yp[VM];
        const ScalarT pm_dot    = yp[PM];
        const ScalarT xpiq_dot  = yp[XPIQ];
        const ScalarT xpiv_dot  = yp[XPIV];
        const ScalarT qv_dot    = yp[QV];
        const ScalarT pord_dot  = yp[PORD];
        const ScalarT iqinj_dot = yp[IQINJ];

        const ScalarT omega  = w[OMEGA];
        const ScalarT pe     = this->toComponentBase(w[PE]);
        const ScalarT qgen   = this->toComponentBase(w[QGEN]);
        const ScalarT qext   = w[QEXT];
        const ScalarT pfaref = w[PFAREF];
        const ScalarT pref   = this->toComponentBase(w[PREF]);

        const ScalarT ec = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);

        const ScalarT sdip   = Math::outside(ec, Vdip_, Vup_);
        const ScalarT active = ONE<RealT> - sdip;
        const ScalarT vsafe  = Math::max(vm, Vdiv_);
        const ScalarT eq     = pi_on_ * (Math::clamp(qsel, Qmin_, Qmax_) - qgen);
        const ScalarT uq     = Kqp_ * eq + xpiq;
        const ScalarT ev     = pi_on_ * vpiq + direct_on_ * Math::clamp(qsel + Vref1_, Vmin_, Vmax_) - q_on_ * vm;
        const ScalarT uv     = Kvp_ * ev + xpiv;
        const ScalarT ih     = this->toComponentBase(pq_on_ * ipcmd + (ONE<RealT> - pq_on_) * iqcmd);
        const ScalarT porder = pref + speed_on_ * omega * pref;

        f[VM]     = -vm_dot + (ec - vm) / Trv_;
        f[PM]     = -pm_dot + (pe - pm) / Tp_;
        f[XPIQ]   = -xpiq_dot + Kqi_ * active * Math::antiwindup(uq, eq, Vmin_, Vmax_);
        f[XPIV]   = -xpiv_dot + active * awmoving<ScalarT>(uv, Kvi_ * ev, -iqmax, iqmax);
        f[QV]     = -qv_dot + (ONE<RealT> - q_on_) * active * (qsel / vsafe - qv) / Tiq_;
        f[PORD]   = -pord_dot + active * Math::antiwindup(pord, Math::clamp((porder - pord) / Tpord_, dPmin_, dPmax_), Pmin_, Pmax_);
        f[IQINJ]  = -iqinj_dot + (sdip * iqv - iqinj) / TIME_CONSTANT_MINIMUM<RealT>;
        f[IQV]    = -iqv + Math::clamp(kqv_ * Math::deadband2(Vref_ - vm, dbd1_, dbd2_), Iql1_, Iqh1_);
        f[QSEL]   = -qsel + pf_on_ * pm * std::tan(pfaref) + (ONE<RealT> - pf_on_) * (direct_on_ * qext + (ONE<RealT> - direct_on_) * this->toComponentBase(qext));
        f[VPIQ]   = -vpiq + Math::clamp(uq, Vmin_, Vmax_);
        f[IQTAB]  = -iqtab + lq1_ + Math::linseg(vm, vq1_, vq2_, lq2_ - lq1_) + Math::linseg(vm, vq2_, vq3_, lq3_ - lq2_) + Math::linseg(vm, vq3_, vq4_, lq4_ - lq3_);
        f[IPTAB]  = -iptab + lp1_ + Math::linseg(vm, vp1_, vp2_, lp2_ - lp1_) + Math::linseg(vm, vp2_, vp3_, lp3_ - lp2_) + Math::linseg(vm, vp3_, vp4_, lp4_ - lp3_);
        f[ICIRC]  = -icirc + sqrtramp((Imax_ - ih) * (Imax_ + ih));
        f[IQMAX]  = -iqmax + Math::min(pq_on_ * icirc + (ONE<RealT> - pq_on_) * Imax_, iqtab);
        f[IPMAX]  = -ipmax + Math::min(pq_on_ * Imax_ + (ONE<RealT> - pq_on_) * icirc, iptab);
        f[IQBASE] = -iqbase + Math::clamp(uv, -iqmax, iqmax);
        f[IQRAW]  = -iqraw + q_on_ * iqbase + (ONE<RealT> - q_on_) * qv + iqinj;
        f[IQCMD]  = -this->toComponentBase(iqcmd) + Math::clamp(iqraw, -iqmax, iqmax);
        f[IPCMD]  = -this->toComponentBase(ipcmd) + Math::clamp(pord / vsafe, static_cast<ScalarT>(ZERO<RealT>), ipmax);

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. The operating point supplies the required values.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Reeca<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Reeca");
        const Model::ParameterReader    reader(data, "Reeca");

        iqcmd_  = initial_values.requireReal(InitialValue::iqcmd);
        ipcmd_  = initial_values.requireReal(InitialValue::ipcmd);
        speed_  = initial_values.readReal(InitialValue::speed).value_or(speed_);
        pe_     = initial_values.readReal(InitialValue::pe).value_or(pe_);
        qgen_   = initial_values.readReal(InitialValue::qgen).value_or(qgen_);
        qext_   = initial_values.readReal(InitialValue::qext).value_or(qext_);
        pfaref_ = initial_values.readReal(InitialValue::pfaref).value_or(pfaref_);
        pref_   = initial_values.readReal(InitialValue::pref).value_or(pref_);

        PfFlag_  = reader.readBool(Params::PfFlag).value_or(PfFlag_);
        VFlag_   = reader.readBool(Params::VFlag).value_or(VFlag_);
        QFlag_   = reader.readBool(Params::QFlag).value_or(QFlag_);
        Pqflag_  = reader.readBool(Params::Pqflag).value_or(Pqflag_);
        Pflag_   = reader.readBool(Params::Pflag).value_or(Pflag_);
        Vdip_    = reader.readNonNegative(Params::Vdip).value_or(Vdip_);
        Vup_     = reader.readReal(Params::Vup).value_or(Vup_);
        Trv_     = reader.readNonNegative(Params::Trv).value_or(Trv_);
        dbd1_    = reader.readReal(Params::dbd1).value_or(dbd1_);
        dbd2_    = reader.readReal(Params::dbd2).value_or(dbd2_);
        kqv_     = reader.readNonNegative(Params::kqv).value_or(kqv_);
        Iqh1_    = reader.readReal(Params::Iqh1).value_or(Iqh1_);
        Iql1_    = reader.readReal(Params::Iql1).value_or(Iql1_);
        Vref0_   = reader.readNonNegative(Params::Vref0).value_or(Vref0_);
        Iqfrz_   = reader.readReal(Params::Iqfrz).value_or(Iqfrz_);
        Thld_    = reader.readReal(Params::Thld).value_or(Thld_);
        Thld2_   = reader.readReal(Params::Thld2).value_or(Thld2_);
        Tp_      = reader.readNonNegative(Params::Tp).value_or(Tp_);
        Qmax_    = reader.readReal(Params::Qmax).value_or(Qmax_);
        Qmin_    = reader.readReal(Params::Qmin).value_or(Qmin_);
        Vmax_    = reader.readReal(Params::Vmax).value_or(Vmax_);
        Vmin_    = reader.readReal(Params::Vmin).value_or(Vmin_);
        Kqp_     = reader.readNonNegative(Params::Kqp).value_or(Kqp_);
        Kqi_     = reader.readNonNegative(Params::Kqi).value_or(Kqi_);
        Kvp_     = reader.readNonNegative(Params::Kvp).value_or(Kvp_);
        Kvi_     = reader.readNonNegative(Params::Kvi).value_or(Kvi_);
        Vref1_   = reader.readReal(Params::Vref1).value_or(Vref1_);
        Tiq_     = reader.readNonNegative(Params::Tiq).value_or(Tiq_);
        dPmax_   = reader.readReal(Params::dPmax).value_or(dPmax_);
        dPmin_   = reader.readReal(Params::dPmin).value_or(dPmin_);
        Pmax_    = reader.readReal(Params::Pmax).value_or(Pmax_);
        Pmin_    = reader.readReal(Params::Pmin).value_or(Pmin_);
        Tpord_   = reader.readNonNegative(Params::Tpord).value_or(Tpord_);
        Imax_    = reader.readReal(Params::Imax).value_or(Imax_);
        vq1_     = reader.readReal(Params::vq1).value_or(vq1_);
        lq1_     = reader.readReal(Params::lq1).value_or(lq1_);
        vq2_     = reader.readReal(Params::vq2).value_or(vq2_);
        lq2_     = reader.readReal(Params::lq2).value_or(lq2_);
        vq3_     = reader.readReal(Params::vq3).value_or(vq3_);
        lq3_     = reader.readReal(Params::lq3).value_or(lq3_);
        vq4_     = reader.readReal(Params::vq4).value_or(vq4_);
        lq4_     = reader.readReal(Params::lq4).value_or(lq4_);
        vp1_     = reader.readReal(Params::vp1).value_or(vp1_);
        lp1_     = reader.readReal(Params::lp1).value_or(lp1_);
        vp2_     = reader.readReal(Params::vp2).value_or(vp2_);
        lp2_     = reader.readReal(Params::lp2).value_or(lp2_);
        vp3_     = reader.readReal(Params::vp3).value_or(vp3_);
        lp3_     = reader.readReal(Params::lp3).value_or(lp3_);
        vp4_     = reader.readReal(Params::vp4).value_or(vp4_);
        lp4_     = reader.readReal(Params::lp4).value_or(lp4_);
        MVABase_ = reader.readReal(Params::MVABase).value_or(MVABase_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Reeca<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::iqcmd, [this]
                      { return y_.getData()[IQCMD]; });
        monitor_->set(Variable::ipcmd, [this]
                      { return y_.getData()[IPCMD]; });
        monitor_->set(Variable::vmeas, [this]
                      { return y_.getData()[VM]; });
        monitor_->set(Variable::pmeas, [this]
                      { return y_.getData()[PM]; });
        monitor_->set(Variable::piq, [this]
                      { return y_.getData()[XPIQ]; });
        monitor_->set(Variable::piv, [this]
                      { return y_.getData()[XPIV]; });
        monitor_->set(Variable::qv, [this]
                      { return y_.getData()[QV]; });
        monitor_->set(Variable::pord, [this]
                      { return y_.getData()[PORD]; });
        monitor_->set(Variable::qref, [this]
                      { return y_.getData()[QSEL]; });
        monitor_->set(Variable::sdip, [this]
                      { return Math::outside(std::sqrt(w_.getData()[VR] * w_.getData()[VR] + w_.getData()[VI] * w_.getData()[VI]), Vdip_, Vup_); });
        monitor_->set(Variable::iqmax, [this]
                      { return y_.getData()[IQMAX]; });
        monitor_->set(Variable::ipmax, [this]
                      { return y_.getData()[IPMAX]; });
        monitor_->set(Variable::iqv, [this]
                      { return y_.getData()[IQV]; });
        monitor_->set(Variable::vqctrl, [this]
                      { return y_.getData()[VPIQ]; });
        monitor_->set(Variable::iqbase, [this]
                      { return y_.getData()[IQBASE]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Reeca<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<REECA_MANIFEST>({&Trv_, &Tp_, &Tiq_, &Tpord_});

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
        if (Pflag_)
        {
          speed_on_ = ONE<RealT>;
        }
        Vdiv_ = static_cast<RealT>(0.01);
        // Unused points continue the table at its last current
        {
          RealT* const voltage[] = {&vq1_, &vq2_, &vq3_, &vq4_};
          RealT* const current[] = {&lq1_, &lq2_, &lq3_, &lq4_};
          if (vq1_ == ZERO<RealT> && lq1_ == ZERO<RealT> && vq2_ == ZERO<RealT> && lq2_ == ZERO<RealT>)
          {
            lq1_ = Imax_ + ONE<RealT>;
          }
          for (size_t k = 1; k < 4; ++k)
          {
            if (*voltage[k] == ZERO<RealT> && *current[k] == ZERO<RealT>)
            {
              *voltage[k] = *voltage[k - 1] + static_cast<RealT>(100.0);
              *current[k] = *current[k - 1];
            }
          }
        }
        {
          RealT* const voltage[] = {&vp1_, &vp2_, &vp3_, &vp4_};
          RealT* const current[] = {&lp1_, &lp2_, &lp3_, &lp4_};
          if (vp1_ == ZERO<RealT> && lp1_ == ZERO<RealT> && vp2_ == ZERO<RealT> && lp2_ == ZERO<RealT>)
          {
            lp1_ = Imax_ + ONE<RealT>;
          }
          for (size_t k = 1; k < 4; ++k)
          {
            if (*voltage[k] == ZERO<RealT> && *current[k] == ZERO<RealT>)
            {
              *voltage[k] = *voltage[k - 1] + static_cast<RealT>(100.0);
              *current[k] = *current[k - 1];
            }
          }
        }
      }

    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
