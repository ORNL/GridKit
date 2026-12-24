/**
 * @file ReeceImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the REECE electrical control model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REECE/Reece.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REECE/ReeceData.hpp>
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
       * @brief Construct a REECE electrical control from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Reece<scalar_type, index_type>::Reece(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<ReeceInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<ReeceExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<ReeceCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Reece<scalar_type, index_type>::~Reece() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Reece<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<ReeceSignalOutputs::iqcmd>())
        {
          port.link(&y[IQCMD], &indices[IQCMD]);
        }
        if (auto port = ports_.out.template get<ReeceSignalOutputs::ipcmd>())
        {
          port.link(&y[IPCMD], &indices[IPCMD]);
        }
        return 0;
      }

      /**
       * @brief Validate the REECE configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Reece<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Reece");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "MVABase must be positive");
        checks.check(QFlag_ == 0 || QFlag_ == 1 || QFlag_ == 2, "QFlag must be 0, 1 or 2");
        checks.check(Vdip_ < Vup_, "Vdip must be less than Vup");
        checks.check(dbd1_ <= ZERO<RealT> && dbd2_ >= ZERO<RealT>, "dbd1 must be nonpositive and dbd2 nonnegative");
        checks.check(Iql1_ <= Iqh1_, "Iql1 must not exceed Iqh1");
        checks.check(Vmin_ < Vmax_, "Vmin must be less than Vmax");
        checks.check(dPmin_ < ZERO<RealT> && dPmax_ > ZERO<RealT>, "dPmin must be negative and dPmax positive");
        checks.check(Pmin_ < Pmax_, "Pmin must be less than Pmax");
        checks.check(Imax_ > ZERO<RealT>, "Imax must be positive");
        checks.check(Thld_ == ZERO<RealT> && Thld2_ == ZERO<RealT> && Tblkdelay_ == ZERO<RealT>, "Thld, Thld2 and Tblkdelay must be 0; timed actions after a voltage dip or a block are not modeled");
        checks.check(QVmin_ < QVmax_, "QVmin must be less than QVmax");
        checks.check(Ke_ <= ONE<RealT>, "Ke must not exceed 1");
        checks.check(Vlow_ < Vblkh_, "Vblkl must be less than Vblkh");
        checks.check(Vq1_ < Vq2_ && Vq2_ < Vq3_ && Vq3_ < Vq4_ && Vq4_ < Vq5_ && Vq5_ < Vq6_ && Vq6_ < Vq7_ && Vq7_ < Vq8_ && Vq8_ < Vq9_ && Vq9_ < Vq10_, "Vq1 to Vq10 must be strictly increasing");
        checks.check(Vp1_ < Vp2_ && Vp2_ < Vp3_ && Vp3_ < Vp4_ && Vp4_ < Vp5_ && Vp5_ < Vp6_ && Vp6_ < Vp7_ && Vp7_ < Vp8_ && Vp8_ < Vp9_ && Vp9_ < Vp10_, "Vp1 to Vp10 must be strictly increasing");
        checks.check(Ip1_ >= ZERO<RealT> && Ip2_ >= ZERO<RealT> && Ip3_ >= ZERO<RealT> && Ip4_ >= ZERO<RealT> && Ip5_ >= ZERO<RealT> && Ip6_ >= ZERO<RealT> && Ip7_ >= ZERO<RealT> && Ip8_ >= ZERO<RealT> && Ip9_ >= ZERO<RealT> && Ip10_ >= ZERO<RealT>, "Ip1 to Ip10 must be nonnegative");
        checks.check(!Pflag_ || ports_.in.template get<ReeceSignalInputs::speed>().connected(), "Pflag needs the speed input signal");
        checks.check(!Vcmpflag_ || (Rc_ == ZERO<RealT> && Xc_ == ZERO<RealT>) || (ports_.in.template get<ReeceSignalInputs::ir>().connected() && ports_.in.template get<ReeceSignalInputs::ii>().connected()), "current compensation needs the ir and ii input signals");
        checks.check(ports_.out.template get<ReeceSignalOutputs::iqcmd>().connected(), "iqcmd output signal must be assigned");
        checks.check(ports_.out.template get<ReeceSignalOutputs::ipcmd>().connected(), "ipcmd output signal must be assigned");
        checks.check(ports_.in.template get<ReeceSignalInputs::pe>().connected(), "pe input signal must be assigned");
        checks.check(ports_.in.template get<ReeceSignalInputs::qgen>().connected(), "qgen input signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Reece<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Reece: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto*       y   = y_.getData();
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();

        const ScalarT vtr = w[VR];
        const ScalarT vti = w[VI];
        const ScalarT ec  = std::sqrt(vtr * vtr + vti * vti);
        const ScalarT iqcmd{iqcmd_};
        const ScalarT ipcmd{ipcmd_};
        const ScalarT pe{this->toComponentBase(pe_)};
        const ScalarT qgen{this->toComponentBase(qgen_)};
        const ScalarT ir{this->toComponentBase(ir_)};
        const ScalarT ii{this->toComponentBase(ii_)};
        const ScalarT paux{this->toComponentBase(paux_)};
        const ScalarT qext{qext_};
        const ScalarT pref{this->toComponentBase(pref_)};

        const ScalarT vci   = vti - Rc_ * ii - Xc_ * ir;
        const ScalarT vcr   = vtr - Rc_ * ir + Xc_ * ii;
        const ScalarT vldc  = std::sqrt(vcr * vcr + vci * vci);
        const ScalarT vcomp = vcmp_on_ * vldc + (ONE<RealT> - vcmp_on_) * (ec + Kc_ * qgen);

        Vref_ = Vref0_;
        if (Vref0_ == ZERO<RealT>)
        {
          Vref_ = static_cast<RealT>(ec);
        }

        const ScalarT iqinj = Math::clamp(kqv_ * Math::deadband2(Vref_ - ec, dbd1_, dbd2_), Iql1_, Iqh1_);
        const ScalarT sdip  = Math::outside(ec, Vdip_, Vup_);
        const ScalarT pq    = pq_on_ + sdip * (frt_on_ - pq_on_);
        const ScalarT ih    = this->toComponentBase(pq * ipcmd + (ONE<RealT> - pq) * iqcmd);
        const ScalarT icirc = sqrtramp((Imax_ - ih) * (Imax_ + ih));
        const ScalarT iqtab = Iq1_ + Math::linseg(ec, Vq1_, Vq2_, Iq2_ - Iq1_) + Math::linseg(ec, Vq2_, Vq3_, Iq3_ - Iq2_) + Math::linseg(ec, Vq3_, Vq4_, Iq4_ - Iq3_) + Math::linseg(ec, Vq4_, Vq5_, Iq5_ - Iq4_) + Math::linseg(ec, Vq5_, Vq6_, Iq6_ - Iq5_) + Math::linseg(ec, Vq6_, Vq7_, Iq7_ - Iq6_) + Math::linseg(ec, Vq7_, Vq8_, Iq8_ - Iq7_) + Math::linseg(ec, Vq8_, Vq9_, Iq9_ - Iq8_) + Math::linseg(ec, Vq9_, Vq10_, Iq10_ - Iq9_);
        const ScalarT iptab = Ip1_ + Math::linseg(ec, Vp1_, Vp2_, Ip2_ - Ip1_) + Math::linseg(ec, Vp2_, Vp3_, Ip3_ - Ip2_) + Math::linseg(ec, Vp3_, Vp4_, Ip4_ - Ip3_) + Math::linseg(ec, Vp4_, Vp5_, Ip5_ - Ip4_) + Math::linseg(ec, Vp5_, Vp6_, Ip6_ - Ip5_) + Math::linseg(ec, Vp6_, Vp7_, Ip7_ - Ip6_) + Math::linseg(ec, Vp7_, Vp8_, Ip8_ - Ip7_) + Math::linseg(ec, Vp8_, Vp9_, Ip9_ - Ip8_) + Math::linseg(ec, Vp9_, Vp10_, Ip10_ - Ip9_);
        const ScalarT awake = Math::inside(ec, Vlow_, Vblkh_);
        const ScalarT iqmax = awake * Math::min(pq * icirc + (ONE<RealT> - pq) * Imax_, iqtab);
        const ScalarT qsel  = Math::clamp((pf_on_ * pe + (ONE<RealT> - pf_on_) * direct_on_) * qext + (ONE<RealT> - pf_on_) * (ONE<RealT> - direct_on_) * this->toComponentBase(qext), QVmin_, QVmax_);
        const ScalarT iq    = this->toComponentBase(iqcmd);
        const ScalarT ip    = this->toComponentBase(ipcmd);
        const ScalarT vsafe = Math::max(ec, Vdiv_);
        const ScalarT pord  = vsafe * ip - paux;
        const ScalarT iqctl = iq - iqinj;

        ScalarT selected  = vsafe * iqctl;
        ScalarT integralq = Math::clamp(vcomp, Vmin_, Vmax_);
        ScalarT integralv{ZERO<RealT>};
        if (direct_on_ > ZERO<RealT>)
        {
          selected = vcomp - Vref1_;
        }
        if (pi_on_ > ZERO<RealT>)
        {
          selected = qgen;
        }
        if (q_on_ * pi_on_ > ZERO<RealT>)
        {
          integralq = vcomp;
        }
        if (q_on_ > ZERO<RealT>)
        {
          integralv = iqctl;
        }
        if (q2_on_ > ZERO<RealT>)
        {
          integralq = iqctl;
        }

        const ScalarT qhi   = Vmax_ + q2_on_ * (iqmax - Vmax_);
        const ScalarT iqmin = -std::sqrt(iqmax * iqmax + Ieps_ * Ieps_);
        const ScalarT qlo   = Vmin_ + q2_on_ * (iqmin - Vmin_);
        const ScalarT eq    = pi_on_ * (qsel - qgen);
        const ScalarT uq    = Kqp_ * eq + integralq;
        const ScalarT vpiq  = Math::clamp(uq, qlo, qhi);
        const ScalarT ev    = q_on_ * pi_on_ * vpiq + direct_on_ * Math::clamp(qsel + Vref1_, Vmin_, Vmax_) - q_on_ * vcomp;
        const ScalarT uv    = Kvp_ * ev + integralv;

        ScalarT ratio{ZERO<RealT>};
        if (pe != ZERO<RealT>)
        {
          ratio = qsel / pe;
        }
        ScalarT reference = this->toSystemBase(qsel);
        if (direct_on_ > ZERO<RealT>)
        {
          reference = qsel;
        }
        if (pf_on_ > ZERO<RealT>)
        {
          reference = ratio;
        }
        ScalarT integralp = Math::clamp(pord, Pmin_, Pmax_);
        ScalarT ordered   = pord;
        if (pe_on_ > ZERO<RealT>)
        {
          integralp = pord;
          ordered   = pe;
        }

        y[VM]     = ec;
        y[PM]     = pe;
        y[XPIQ]   = integralq;
        y[XPIV]   = integralv;
        y[QV]     = lag_on_ * iqctl;
        y[PORD]   = pord;
        y[VCOMP]  = vcomp;
        y[XPIP]   = integralp;
        y[PRL]    = pref;
        y[IQINJ]  = iqinj;
        y[QSEL]   = qsel;
        y[VPIQ]   = vpiq;
        y[IQTAB]  = iqtab;
        y[IPTAB]  = iptab;
        y[ICIRC]  = icirc;
        y[IQMAX]  = iqmax;
        y[IPMAX]  = awake * Math::min(pq * Imax_ + (ONE<RealT> - pq) * icirc, iptab);
        y[IQBASE] = Math::clamp(uv, iqmin, iqmax);
        y[IQRAW]  = iq;
        y[IQCMD]  = iqcmd_;
        y[IPCMD]  = ipcmd_;

        w[OMEGA] = ScalarT{speed_};
        w[PE]    = ScalarT{pe_};
        w[QGEN]  = ScalarT{qgen_};
        w[IR]    = ScalarT{ir_};
        w[II]    = ScalarT{ii_};
        w[PAUX]  = ScalarT{paux_};
        w[QEXT]  = ScalarT{qext_};
        w[PREF]  = ScalarT{pref_};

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
      int Reece<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VM]    = true;
        tag_[PM]    = true;
        tag_[XPIQ]  = true;
        tag_[XPIV]  = true;
        tag_[QV]    = true;
        tag_[PORD]  = true;
        tag_[VCOMP] = true;
        tag_[XPIP]  = true;
        tag_[PRL]   = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Reece<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VR]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Reece<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Reece<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Reece<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Reece<scalar_type, index_type>::evaluateInternalResidual(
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
        const ScalarT vcomp  = y[VCOMP];
        const ScalarT xpip   = y[XPIP];
        const ScalarT prl    = y[PRL];
        const ScalarT iqinj  = y[IQINJ];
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
        const ScalarT vcomp_dot = yp[VCOMP];
        const ScalarT xpip_dot  = yp[XPIP];
        const ScalarT prl_dot   = yp[PRL];

        const ScalarT omega = w[OMEGA];
        const ScalarT pe    = this->toComponentBase(w[PE]);
        const ScalarT qgen  = this->toComponentBase(w[QGEN]);
        const ScalarT ir    = this->toComponentBase(w[IR]);
        const ScalarT ii    = this->toComponentBase(w[II]);
        const ScalarT paux  = this->toComponentBase(w[PAUX]);
        const ScalarT qext  = w[QEXT];
        const ScalarT pref  = this->toComponentBase(w[PREF]);

        const ScalarT ec  = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);
        const ScalarT vtr = w[VR];
        const ScalarT vti = w[VI];

        const ScalarT sdip   = Math::outside(vm, Vdip_, Vup_);
        const ScalarT active = ONE<RealT> - sdip;
        const ScalarT awake  = Math::inside(vm, Vlow_, Vblkh_);
        const ScalarT vsafe  = Math::max(vm, Vdiv_);
        const ScalarT vcr    = vtr - Rc_ * ir + Xc_ * ii;
        const ScalarT vci    = vti - Rc_ * ii - Xc_ * ir;
        const ScalarT vldc   = std::sqrt(vcr * vcr + vci * vci);
        const ScalarT pq     = pq_on_ + sdip * (frt_on_ - pq_on_);
        const ScalarT iqmin  = -std::sqrt(iqmax * iqmax + Ieps_ * Ieps_);
        const ScalarT qlo    = Vmin_ + q2_on_ * (iqmin - Vmin_);
        const ScalarT qhi    = Vmax_ + q2_on_ * (iqmax - Vmax_);
        const ScalarT eq     = pi_on_ * (qsel - qgen);
        const ScalarT uq     = Kqp_ * eq + xpiq;
        const ScalarT ev     = q_on_ * pi_on_ * vpiq + direct_on_ * Math::clamp(qsel + Vref1_, Vmin_, Vmax_) - q_on_ * vcomp;
        const ScalarT uv     = Kvp_ * ev + xpiv;
        const ScalarT ih     = this->toComponentBase(pq * ipcmd + (ONE<RealT> - pq) * iqcmd);
        const ScalarT porder = prl + speed_on_ * omega * prl;
        const ScalarT ep     = pe_on_ * (porder - pm);
        const ScalarT up     = Kpp_ * ep + xpip;
        const ScalarT pin    = pe_on_ * Math::clamp(up, Pmin_, Pmax_) + (ONE<RealT> - pe_on_) * porder;

        f[VM]     = -vm_dot + (ec - vm) / Trv_;
        f[PM]     = -pm_dot + (pe - pm) / Tp_;
        f[XPIQ]   = -xpiq_dot + active * awmoving<ScalarT>(uq, Kqi_ * eq, qlo, qhi);
        f[XPIV]   = -xpiv_dot + active * awmoving<ScalarT>(uv, Kvi_ * ev, iqmin, iqmax);
        f[QV]     = -qv_dot + lag_on_ * active * (qsel / vsafe - qv) / Tiq_;
        f[PORD]   = -pord_dot + active * Math::antiwindup(pord, (pin - pord) / Tpord_, Pmin_, Pmax_);
        f[VCOMP]  = -vcomp_dot + (vcmp_on_ * vldc + (ONE<RealT> - vcmp_on_) * (ec + Kc_ * qgen) - vcomp) / Tr1_;
        f[XPIP]   = -xpip_dot + Kpi_ * Math::antiwindup(up, ep, Pmin_, Pmax_);
        f[PRL]    = -prl_dot + Math::clamp((pref - prl) / Trl_, dPmin_, dPmax_);
        f[IQINJ]  = -iqinj + Math::clamp(kqv_ * Math::deadband2(Vref_ - vm, dbd1_, dbd2_), Iql1_, Iqh1_);
        f[QSEL]   = -qsel + Math::clamp((pf_on_ * pm + (ONE<RealT> - pf_on_) * direct_on_) * qext + (ONE<RealT> - pf_on_) * (ONE<RealT> - direct_on_) * this->toComponentBase(qext), QVmin_, QVmax_);
        f[VPIQ]   = -vpiq + Math::clamp(uq, qlo, qhi);
        f[IQTAB]  = -iqtab + Iq1_ + Math::linseg(vm, Vq1_, Vq2_, Iq2_ - Iq1_) + Math::linseg(vm, Vq2_, Vq3_, Iq3_ - Iq2_) + Math::linseg(vm, Vq3_, Vq4_, Iq4_ - Iq3_) + Math::linseg(vm, Vq4_, Vq5_, Iq5_ - Iq4_) + Math::linseg(vm, Vq5_, Vq6_, Iq6_ - Iq5_) + Math::linseg(vm, Vq6_, Vq7_, Iq7_ - Iq6_) + Math::linseg(vm, Vq7_, Vq8_, Iq8_ - Iq7_) + Math::linseg(vm, Vq8_, Vq9_, Iq9_ - Iq8_) + Math::linseg(vm, Vq9_, Vq10_, Iq10_ - Iq9_);
        f[IPTAB]  = -iptab + Ip1_ + Math::linseg(vm, Vp1_, Vp2_, Ip2_ - Ip1_) + Math::linseg(vm, Vp2_, Vp3_, Ip3_ - Ip2_) + Math::linseg(vm, Vp3_, Vp4_, Ip4_ - Ip3_) + Math::linseg(vm, Vp4_, Vp5_, Ip5_ - Ip4_) + Math::linseg(vm, Vp5_, Vp6_, Ip6_ - Ip5_) + Math::linseg(vm, Vp6_, Vp7_, Ip7_ - Ip6_) + Math::linseg(vm, Vp7_, Vp8_, Ip8_ - Ip7_) + Math::linseg(vm, Vp8_, Vp9_, Ip9_ - Ip8_) + Math::linseg(vm, Vp9_, Vp10_, Ip10_ - Ip9_);
        f[ICIRC]  = -icirc + sqrtramp((Imax_ - ih) * (Imax_ + ih));
        f[IQMAX]  = -iqmax + awake * Math::min(pq * icirc + (ONE<RealT> - pq) * Imax_, iqtab);
        f[IPMAX]  = -ipmax + awake * Math::min(pq * Imax_ + (ONE<RealT> - pq) * icirc, iptab);
        f[IQBASE] = -iqbase + Math::clamp(uv, iqmin, iqmax);
        f[IQRAW]  = -iqraw + q_on_ * iqbase + q2_on_ * vpiq + lag_on_ * qv + iqinj;
        f[IQCMD]  = -this->toComponentBase(iqcmd) + Math::clamp(iqraw, iqmin, iqmax);
        f[IPCMD]  = -this->toComponentBase(ipcmd) + Math::clamp((pord + paux) / vsafe, -Ke_ * ipmax, ipmax);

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
      void Reece<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Reece");
        const Model::ParameterReader    reader(data, "Reece");

        iqcmd_ = initial_values.requireReal(InitialValue::iqcmd);
        ipcmd_ = initial_values.requireReal(InitialValue::ipcmd);
        speed_ = initial_values.readReal(InitialValue::speed).value_or(speed_);
        pe_    = initial_values.readReal(InitialValue::pe).value_or(pe_);
        qgen_  = initial_values.readReal(InitialValue::qgen).value_or(qgen_);
        ir_    = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_    = initial_values.readReal(InitialValue::ii).value_or(ii_);
        paux_  = initial_values.readReal(InitialValue::paux).value_or(paux_);
        qext_  = initial_values.readReal(InitialValue::qext).value_or(qext_);
        pref_  = initial_values.readReal(InitialValue::pref).value_or(pref_);

        Vcmpflag_  = reader.readBool(Params::Vcmpflag).value_or(Vcmpflag_);
        PfFlag_    = reader.readBool(Params::PfFlag).value_or(PfFlag_);
        VFlag_     = reader.readBool(Params::VFlag).value_or(VFlag_);
        QFlag_     = reader.readInteger(Params::QFlag).value_or(QFlag_);
        PEflag_    = reader.readBool(Params::PEflag).value_or(PEflag_);
        Pflag_     = reader.readBool(Params::Pflag).value_or(Pflag_);
        Pqflag_    = reader.readBool(Params::Pqflag).value_or(Pqflag_);
        PqflagFRT_ = reader.readBool(Params::PqflagFRT).value_or(PqflagFRT_);
        MVABase_   = reader.readReal(Params::MVABase).value_or(MVABase_);
        Vdip_      = reader.readNonNegative(Params::Vdip).value_or(Vdip_);
        Vup_       = reader.readReal(Params::Vup).value_or(Vup_);
        Trv_       = reader.readNonNegative(Params::Trv).value_or(Trv_);
        dbd1_      = reader.readReal(Params::dbd1).value_or(dbd1_);
        dbd2_      = reader.readReal(Params::dbd2).value_or(dbd2_);
        kqv_       = reader.readNonNegative(Params::kqv).value_or(kqv_);
        Iqh1_      = reader.readReal(Params::Iqh1).value_or(Iqh1_);
        Iql1_      = reader.readReal(Params::Iql1).value_or(Iql1_);
        Vref0_     = reader.readNonNegative(Params::Vref0).value_or(Vref0_);
        Iqfrz_     = reader.readReal(Params::Iqfrz).value_or(Iqfrz_);
        Thld_      = reader.readReal(Params::Thld).value_or(Thld_);
        Thld2_     = reader.readReal(Params::Thld2).value_or(Thld2_);
        Tp_        = reader.readNonNegative(Params::Tp).value_or(Tp_);
        QVmax_     = reader.readReal(Params::QVmax).value_or(QVmax_);
        QVmin_     = reader.readReal(Params::QVmin).value_or(QVmin_);
        Vmax_      = reader.readReal(Params::Vmax).value_or(Vmax_);
        Vmin_      = reader.readReal(Params::Vmin).value_or(Vmin_);
        Kqp_       = reader.readNonNegative(Params::Kqp).value_or(Kqp_);
        Kqi_       = reader.readNonNegative(Params::Kqi).value_or(Kqi_);
        Kpp_       = reader.readNonNegative(Params::Kpp).value_or(Kpp_);
        Kpi_       = reader.readNonNegative(Params::Kpi).value_or(Kpi_);
        Kvp_       = reader.readNonNegative(Params::Kvp).value_or(Kvp_);
        Kvi_       = reader.readNonNegative(Params::Kvi).value_or(Kvi_);
        Vref1_     = reader.readReal(Params::Vref1).value_or(Vref1_);
        Tiq_       = reader.readNonNegative(Params::Tiq).value_or(Tiq_);
        dPmax_     = reader.readReal(Params::dPmax).value_or(dPmax_);
        dPmin_     = reader.readReal(Params::dPmin).value_or(dPmin_);
        Pmax_      = reader.readReal(Params::Pmax).value_or(Pmax_);
        Pmin_      = reader.readReal(Params::Pmin).value_or(Pmin_);
        Imax_      = reader.readReal(Params::Imax).value_or(Imax_);
        Tpord_     = reader.readNonNegative(Params::Tpord).value_or(Tpord_);
        Rc_        = reader.readReal(Params::Rc).value_or(Rc_);
        Xc_        = reader.readReal(Params::Xc).value_or(Xc_);
        Tr1_       = reader.readNonNegative(Params::Tr1).value_or(Tr1_);
        Kc_        = reader.readReal(Params::Kc).value_or(Kc_);
        Ke_        = reader.readNonNegative(Params::Ke).value_or(Ke_);
        Vblkh_     = reader.readReal(Params::Vblkh).value_or(Vblkh_);
        Vblkl_     = reader.readNonNegative(Params::Vblkl).value_or(Vblkl_);
        Tblkdelay_ = reader.readReal(Params::Tblkdelay).value_or(Tblkdelay_);
        Vq1_       = reader.readReal(Params::Vq1).value_or(Vq1_);
        Iq1_       = reader.readReal(Params::Iq1).value_or(Iq1_);
        Vq2_       = reader.readReal(Params::Vq2).value_or(Vq2_);
        Iq2_       = reader.readReal(Params::Iq2).value_or(Iq2_);
        Vq3_       = reader.readReal(Params::Vq3).value_or(Vq3_);
        Iq3_       = reader.readReal(Params::Iq3).value_or(Iq3_);
        Vq4_       = reader.readReal(Params::Vq4).value_or(Vq4_);
        Iq4_       = reader.readReal(Params::Iq4).value_or(Iq4_);
        Vq5_       = reader.readReal(Params::Vq5).value_or(Vq5_);
        Iq5_       = reader.readReal(Params::Iq5).value_or(Iq5_);
        Vq6_       = reader.readReal(Params::Vq6).value_or(Vq6_);
        Iq6_       = reader.readReal(Params::Iq6).value_or(Iq6_);
        Vq7_       = reader.readReal(Params::Vq7).value_or(Vq7_);
        Iq7_       = reader.readReal(Params::Iq7).value_or(Iq7_);
        Vq8_       = reader.readReal(Params::Vq8).value_or(Vq8_);
        Iq8_       = reader.readReal(Params::Iq8).value_or(Iq8_);
        Vq9_       = reader.readReal(Params::Vq9).value_or(Vq9_);
        Iq9_       = reader.readReal(Params::Iq9).value_or(Iq9_);
        Vq10_      = reader.readReal(Params::Vq10).value_or(Vq10_);
        Iq10_      = reader.readReal(Params::Iq10).value_or(Iq10_);
        Vp1_       = reader.readReal(Params::Vp1).value_or(Vp1_);
        Ip1_       = reader.readReal(Params::Ip1).value_or(Ip1_);
        Vp2_       = reader.readReal(Params::Vp2).value_or(Vp2_);
        Ip2_       = reader.readReal(Params::Ip2).value_or(Ip2_);
        Vp3_       = reader.readReal(Params::Vp3).value_or(Vp3_);
        Ip3_       = reader.readReal(Params::Ip3).value_or(Ip3_);
        Vp4_       = reader.readReal(Params::Vp4).value_or(Vp4_);
        Ip4_       = reader.readReal(Params::Ip4).value_or(Ip4_);
        Vp5_       = reader.readReal(Params::Vp5).value_or(Vp5_);
        Ip5_       = reader.readReal(Params::Ip5).value_or(Ip5_);
        Vp6_       = reader.readReal(Params::Vp6).value_or(Vp6_);
        Ip6_       = reader.readReal(Params::Ip6).value_or(Ip6_);
        Vp7_       = reader.readReal(Params::Vp7).value_or(Vp7_);
        Ip7_       = reader.readReal(Params::Ip7).value_or(Ip7_);
        Vp8_       = reader.readReal(Params::Vp8).value_or(Vp8_);
        Ip8_       = reader.readReal(Params::Ip8).value_or(Ip8_);
        Vp9_       = reader.readReal(Params::Vp9).value_or(Vp9_);
        Ip9_       = reader.readReal(Params::Ip9).value_or(Ip9_);
        Vp10_      = reader.readReal(Params::Vp10).value_or(Vp10_);
        Ip10_      = reader.readReal(Params::Ip10).value_or(Ip10_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Reece<scalar_type, index_type>::initializeMonitor()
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
        monitor_->set(Variable::vcomp, [this]
                      { return y_.getData()[VCOMP]; });
        monitor_->set(Variable::pord, [this]
                      { return y_.getData()[PORD]; });
        monitor_->set(Variable::qref, [this]
                      { return y_.getData()[QSEL]; });
        monitor_->set(Variable::sdip, [this]
                      { return Math::outside(y_.getData()[VM], Vdip_, Vup_); });
        monitor_->set(Variable::iqmax, [this]
                      { return y_.getData()[IQMAX]; });
        monitor_->set(Variable::ipmax, [this]
                      { return y_.getData()[IPMAX]; });
        monitor_->set(Variable::iqv, [this]
                      { return y_.getData()[IQINJ]; });
        monitor_->set(Variable::vqctrl, [this]
                      { return y_.getData()[VPIQ]; });
        monitor_->set(Variable::iqbase, [this]
                      { return y_.getData()[IQBASE]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Reece<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<REECE_MANIFEST>({&Trv_, &Tp_, &Tiq_, &Tpord_, &Tr1_});

        this->setComponentBase(MVABase_ * static_cast<RealT>(1.0e6));

        if (Vcmpflag_)
        {
          vcmp_on_ = ONE<RealT>;
        }
        if (QFlag_ == 1)
        {
          q_on_ = ONE<RealT>;
        }
        if (QFlag_ == 2)
        {
          q2_on_ = ONE<RealT>;
        }
        lag_on_ = ONE<RealT> - q_on_ - q2_on_;
        if (QFlag_ == 2 || (QFlag_ == 1 && VFlag_))
        {
          pi_on_ = ONE<RealT>;
        }
        if (QFlag_ == 1 && !VFlag_)
        {
          direct_on_ = ONE<RealT>;
        }
        if (PEflag_)
        {
          pe_on_ = ONE<RealT>;
        }
        if (PqflagFRT_)
        {
          frt_on_ = ONE<RealT>;
        }
        if (PfFlag_)
        {
          pf_on_ = ONE<RealT>;
        }
        if (Pqflag_)
        {
          pq_on_ = ONE<RealT>;
        }
        if (Pflag_)
        {
          speed_on_ = ONE<RealT>;
        }
        Vlow_ = Vblkl_;
        if (Vblkl_ == ZERO<RealT>)
        {
          Vlow_ = -ONE<RealT>;
        }
        Ieps_ = static_cast<RealT>(1.0e-6);
        Vdiv_ = static_cast<RealT>(0.01);
        // Unused points continue the table at its last current
        {
          RealT* const voltage[] = {&Vq1_, &Vq2_, &Vq3_, &Vq4_, &Vq5_, &Vq6_, &Vq7_, &Vq8_, &Vq9_, &Vq10_};
          RealT* const current[] = {&Iq1_, &Iq2_, &Iq3_, &Iq4_, &Iq5_, &Iq6_, &Iq7_, &Iq8_, &Iq9_, &Iq10_};
          if (Vq1_ == ZERO<RealT> && Iq1_ == ZERO<RealT> && Vq2_ == ZERO<RealT> && Iq2_ == ZERO<RealT>)
          {
            Iq1_ = Imax_ + ONE<RealT>;
          }
          for (size_t k = 1; k < 10; ++k)
          {
            if (*voltage[k] == ZERO<RealT> && *current[k] == ZERO<RealT>)
            {
              *voltage[k] = *voltage[k - 1] + static_cast<RealT>(100.0);
              *current[k] = *current[k - 1];
            }
          }
        }
        {
          RealT* const voltage[] = {&Vp1_, &Vp2_, &Vp3_, &Vp4_, &Vp5_, &Vp6_, &Vp7_, &Vp8_, &Vp9_, &Vp10_};
          RealT* const current[] = {&Ip1_, &Ip2_, &Ip3_, &Ip4_, &Ip5_, &Ip6_, &Ip7_, &Ip8_, &Ip9_, &Ip10_};
          if (Vp1_ == ZERO<RealT> && Ip1_ == ZERO<RealT> && Vp2_ == ZERO<RealT> && Ip2_ == ZERO<RealT>)
          {
            Ip1_ = Imax_ + ONE<RealT>;
          }
          for (size_t k = 1; k < 10; ++k)
          {
            if (*voltage[k] == ZERO<RealT> && *current[k] == ZERO<RealT>)
            {
              *voltage[k] = *voltage[k - 1] + static_cast<RealT>(100.0);
              *current[k] = *current[k - 1];
            }
          }
        }
        Trl_ = static_cast<RealT>(0.01);
      }

    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
