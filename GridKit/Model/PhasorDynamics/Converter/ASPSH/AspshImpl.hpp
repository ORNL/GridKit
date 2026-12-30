/**
 * @file AspshImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the ASPSH converter model.
 */

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/ASPSH/Aspsh.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/ASPSH/AspshData.hpp>
#include <GridKit/Model/PhasorDynamics/ModelMath.hpp>
#include <GridKit/Model/PhasorDynamics/TimeConstants.hpp>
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
       * @brief Construct an ASPSH converter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Aspsh<scalar_type, index_type>::Aspsh(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<AspshInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<AspshExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<AspshCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Aspsh<scalar_type, index_type>::~Aspsh() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Aspsh<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y         = y_.getData();
        auto* y_indices = y_indices_.getData();
        auto* h         = h_.getData();
        auto* h_indices = h_indices_.getData();

        if (auto port = ports_.out.template get<AspshSignalOutputs::ir>())
        {
          port.link(&h[IR], &h_indices[IR]);
        }
        if (auto port = ports_.out.template get<AspshSignalOutputs::ii>())
        {
          port.link(&h[II], &h_indices[II]);
        }
        if (auto port = ports_.out.template get<AspshSignalOutputs::pbranch>())
        {
          port.link(&h[PBRANCH], &h_indices[PBRANCH]);
        }
        if (auto port = ports_.out.template get<AspshSignalOutputs::qbranch>())
        {
          port.link(&h[QBRANCH], &h_indices[QBRANCH]);
        }
        if (auto port = ports_.out.template get<AspshSignalOutputs::speed>())
        {
          port.link(&y[OMEGA], &y_indices[OMEGA]);
        }
        if (auto port = ports_.out.template get<AspshSignalOutputs::head>())
        {
          port.link(&y[HEAD], &y_indices[HEAD]);
        }
        return 0;
      }

      /**
       * @brief Validate the ASPSH configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Aspsh<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Aspsh");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(IMODE_ == 0 || IMODE_ == 1, "IMODE must be 0 or 1");
        checks.check(rr_ > ZERO<RealT>, "rr must be positive");
        checks.check(H_ > ZERO<RealT>, "H must be positive");
        checks.check(Kg1_ > ZERO<RealT> && Kp1_ > ZERO<RealT>, "Kg1 and Kp1 must be positive");
        checks.check(At_ > ZERO<RealT> && Trate_ > ZERO<RealT>, "At and Trate must be positive");
        checks.check(H0_ > ZERO<RealT> && Tw_ > ZERO<RealT>, "H0 and Tw must be positive");
        checks.check(Xeq_ > ZERO<RealT> && RIP_LVPL_ > ZERO<RealT>, "Xeq and RIP_LVPL must be positive");
        checks.check(dPsetmin_ < ZERO<RealT> && dPsetmax_ > ZERO<RealT>, "dPsetmin must be negative and dPsetmax positive");
        checks.check(wPBmin_ < ZERO<RealT> && wPBmax_ > ZERO<RealT>, "wPBmin must be negative and wPBmax positive");
        checks.check(ZERO<RealT> <= Gmin1_ && Gmin1_ < Gmax1_ && Gmax1_ <= ONE<RealT>, "Gmin1 must be less than Gmax1, both between 0 and 1");
        checks.check(Gmin2_ < Gmax2_, "Gmin2 must be less than Gmax2");
        checks.check(VCL1_ < ZERO<RealT> && VOP1_ > ZERO<RealT>, "VCL1 must be negative and VOP1 positive");
        checks.check(mode_sign_ * qnl_ >= ZERO<RealT>, "qnl must not be negative when generating or positive when pumping");
        checks.check(mode_on_ > ZERO<RealT> || H0_ == ONE<RealT>, "H0 must be 1 when pumping");
        checks.check(Kpsp_ == ZERO<RealT> && Kisp_ == ZERO<RealT>, "Kpsp and Kisp must be 0; the pump speed control is not modeled");
        checks.check(Tw11_ > ZERO<RealT> && Tw22_ > ZERO<RealT> && Tw33_ > ZERO<RealT> && Tw44_ > ZERO<RealT>, "Tw11, Tw22, Tw33 and Tw44 must be positive");
        checks.check(Eqmin_ < Eqmax_, "Eqmin must be less than Eqmax");
        checks.check(Pmin_ < Pmax_, "Pmin must be less than Pmax");
        checks.check(dPmin_ < ZERO<RealT> && dPmax_ > ZERO<RealT>, "dPmin must be negative and dPmax positive");
        checks.check(IPmin_ < IPmax_, "IPmin must be less than IPmax");
        checks.check(VLVPL1_ < VLVPL2_, "VLVPL1 must be less than VLVPL2");
        checks.check(VHVRCR_ > VA1, "VHVRCR must be greater than 0.8");

        const PenstockT t = penstock();
        RealT           determinant{ZERO<RealT>};
        for (size_t j = 0; j < UNITS; ++j)
        {
          determinant += t[j][0] * cofactor(t, j);
        }
        checks.check(determinant > ZERO<RealT>, "The penstock time constants must have a positive determinant");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Aspsh<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Aspsh: cannot initialize with invalid configuration\n";
          return 1;
        }
        if (!in_service_)
        {
          return this->initializeOutOfService();
        }

        auto* y = y_.getData();
        auto* w = w_.getData();
        auto* h = h_.getData();

        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();

        w[FREQ]    = ScalarT{freq_};
        w[FREQREF] = ScalarT{freqref_};
        w[PREF]    = ScalarT{pref_};
        w[VREF]    = ScalarT{vref_};
        w[VREG]    = ScalarT{vreg_};
        w[HEAD2]   = ScalarT{head2_};
        w[HEAD3]   = ScalarT{head3_};
        w[HEAD4]   = ScalarT{head4_};
        w_.setDataUpdated();

        const PenstockT t = penstock();
        RealT           determinant{ZERO<RealT>};
        for (size_t j = 0; j < UNITS; ++j)
        {
          determinant += t[j][0] * cofactor(t, j);
        }
        for (size_t j = 0; j < UNITS; ++j)
        {
          head_gain_[j] = cofactor(t, j) / determinant;
        }
        vreg_on_ = static_cast<RealT>(ports_.in.template get<AspshSignalInputs::vreg>().connected());

        const ScalarT ec = terminalVoltage(w[VR], w[VI]);
        const ScalarT pe = this->toComponentBase(ScalarT{pbranch_});
        const ScalarT iqx{CurHVRCR_ * static_cast<RealT>(ec > VHVRCR_)};
        const ScalarT ip   = pe / (ec * Math::linseg(ec, VA0, VA1, ONE<RealT>));
        const ScalarT eq   = ec + Xeq_ * (this->toComponentBase(ScalarT{qbranch_}) / ec + iqx);
        const ScalarT vf   = ec + vreg_on_ * (w[VREG] - ec);
        const ScalarT pd   = -Dv_ * deadband(w[FREQ] - w[FREQREF]);
        const ScalarT pset = pe - pullBack(ScalarT{speed_});
        const ScalarT xgf  = Kg1_ * gateReference(pset);
        const ScalarT q    = pe / (Trate_ * powerGain(pset) * head_) + qnl_;
        if (!(ZERO<RealT> < gate_ && ONE<RealT> > gate_))
        {
          Log::error() << "Aspsh: gate must be between 0 and 1\n";
          return 1;
        }
        if (!(ZERO<RealT> < head_))
        {
          Log::error() << "Aspsh: head must be positive\n";
          return 1;
        }
        if (!(mode_on_ == ZERO<RealT> || ZERO<RealT> < q))
        {
          Log::error() << "Aspsh: the flow must be positive when generating\n";
          return 1;
        }

        const RealT below = Math::linseg(gate_, ZERO<RealT>, gate_, ONE<RealT>);
        const RealT above = Math::linseg(gate_, gate_, ONE<RealT>, ONE<RealT>);
        const RealT pg    = mode_on_ * static_cast<RealT>(q) / std::sqrt(head_) + (ONE<RealT> - mode_on_) * gate_;
        pgate_            = (pg - above) / (below - above);

        y[XBF]   = w[FREQ];
        y[XN]    = deadband(w[FREQ] - ONE<RealT>);
        y[XFF]   = ZERO<RealT>;
        y[XI]    = pset - this->toComponentBase(w[PREF]) - pd;
        y[PD]    = pd;
        y[PSET]  = pset;
        y[XGF]   = xgf;
        y[XGI]   = mode_on_ * (gate_ - xgf);
        y[XGD]   = speedError(pset, ScalarT{speed_}, ScalarT{gate_});
        y[V]     = ZERO<RealT>;
        y[G]     = gate_;
        y[Q]     = q;
        y[OMEGA] = speed_;
        y[VF]    = vf;
        y[XV]    = eq - Kpv_ * (w[VREF] - vf);
        y[EQCMD] = eq;
        y[PF]    = pe;
        y[XP]    = ec * ip;
        y[PORD]  = ec * ip;
        y[EQ]    = eq;
        y[IP]    = ip;
        y[VM]    = ec;
        y[HEAD]  = head_;
        y[EHV]   = iqx + KHV * (ec - VHVRCR_);
        y_.setDataUpdated();
        yp_.setToConst(static_cast<ScalarT>(ZERO<RealT>));

        h[IR]      = ScalarT{ir_};
        h[II]      = ScalarT{ii_};
        h[PBRANCH] = ScalarT{pbranch_};
        h[QBRANCH] = ScalarT{qbranch_};
        h_.setDataUpdated();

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
      int Aspsh<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XBF]   = in_service_;
        tag_[XN]    = in_service_;
        tag_[XFF]   = in_service_;
        tag_[XI]    = in_service_;
        tag_[PD]    = in_service_;
        tag_[PSET]  = in_service_;
        tag_[XGF]   = in_service_;
        tag_[XGI]   = in_service_;
        tag_[XGD]   = in_service_;
        tag_[V]     = in_service_;
        tag_[G]     = in_service_;
        tag_[Q]     = in_service_;
        tag_[OMEGA] = in_service_;
        tag_[VF]    = in_service_;
        tag_[XV]    = in_service_;
        tag_[EQCMD] = in_service_;
        tag_[PF]    = in_service_;
        tag_[XP]    = in_service_;
        tag_[PORD]  = in_service_;
        tag_[EQ]    = in_service_;
        tag_[IP]    = in_service_;
        tag_[VM]    = in_service_;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Aspsh<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VR]);
        this->setPublishedCurrentIndices(bus, IR, ports_.out[AspshSignalOutputs::ir], ports_.out[AspshSignalOutputs::ii]);
        h_indices_.setDataUpdated();
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Aspsh<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Aspsh<scalar_type, index_type>::scatter()
      {
        const auto* h   = h_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        if (bus.canScatter())
        {
          bus->Ir() += h[IR];
          bus->Ii() += h[II];
        }
      }

      template <typename scalar_type, typename index_type>
      int Aspsh<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Aspsh<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Aspsh<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT xbf   = y[XBF];
        const ScalarT xn    = y[XN];
        const ScalarT xff   = y[XFF];
        const ScalarT xi    = y[XI];
        const ScalarT pd    = y[PD];
        const ScalarT pset  = y[PSET];
        const ScalarT xgf   = y[XGF];
        const ScalarT xgi   = y[XGI];
        const ScalarT xgd   = y[XGD];
        const ScalarT v     = y[V];
        const ScalarT g     = y[G];
        const ScalarT q     = y[Q];
        const ScalarT omega = y[OMEGA];
        const ScalarT vf    = y[VF];
        const ScalarT xv    = y[XV];
        const ScalarT eqcmd = y[EQCMD];
        const ScalarT pf    = y[PF];
        const ScalarT xp    = y[XP];
        const ScalarT pord  = y[PORD];
        const ScalarT eq    = y[EQ];
        const ScalarT ip    = y[IP];
        const ScalarT vm    = y[VM];
        const ScalarT head  = y[HEAD];
        const ScalarT ehv   = y[EHV];

        const ScalarT xbf_dot   = yp[XBF];
        const ScalarT xn_dot    = yp[XN];
        const ScalarT xff_dot   = yp[XFF];
        const ScalarT xi_dot    = yp[XI];
        const ScalarT pd_dot    = yp[PD];
        const ScalarT pset_dot  = yp[PSET];
        const ScalarT xgf_dot   = yp[XGF];
        const ScalarT xgi_dot   = yp[XGI];
        const ScalarT xgd_dot   = yp[XGD];
        const ScalarT v_dot     = yp[V];
        const ScalarT g_dot     = yp[G];
        const ScalarT q_dot     = yp[Q];
        const ScalarT omega_dot = yp[OMEGA];
        const ScalarT vf_dot    = yp[VF];
        const ScalarT xv_dot    = yp[XV];
        const ScalarT eqcmd_dot = yp[EQCMD];
        const ScalarT pf_dot    = yp[PF];
        const ScalarT xp_dot    = yp[XP];
        const ScalarT pord_dot  = yp[PORD];
        const ScalarT eq_dot    = yp[EQ];
        const ScalarT ip_dot    = yp[IP];
        const ScalarT vm_dot    = yp[VM];

        const ScalarT freq    = w[FREQ];
        const ScalarT freqref = w[FREQREF];
        const ScalarT pref    = this->toComponentBase(w[PREF]);
        const ScalarT vref    = w[VREF];
        const ScalarT vreg    = w[VREG];
        const ScalarT head2   = w[HEAD2];
        const ScalarT head3   = w[HEAD3];
        const ScalarT head4   = w[HEAD4];
        const ScalarT vr      = w[VR];
        const ScalarT vi      = w[VI];

        const ScalarT ec = terminalVoltage(vr, vi);
        const ScalarT pe = ec * activeCurrent(ip, ec);

        const ScalarT fdb      = deadband(xbf - ONE<RealT>);
        const ScalarT dp       = xff / rr_ + xi;
        const ScalarT ef       = freqref - ONE<RealT> - Math::leadlag(fdb, xn, Tn_, Tnp_) - R_ * dp;
        const ScalarT pinertia = -TWO<RealT> * Hv_ / Tbf_ * (freq - xbf);

        const ScalarT eg    = speedError(pset, omega, g);
        const ScalarT ug    = Kpgov_ * eg + xgi + Kdgov_ / Tdgov_ * (eg - xgd);
        const ScalarT pg    = Math::linseg(g, ZERO<RealT>, gate_, pgate_) + Math::linseg(g, gate_, ONE<RealT>, ONE<RealT> - pgate_);
        const ScalarT ratio = q * (ONE<RealT> / pg);
        const ScalarT speed = ONE<RealT> + omega;
        const ScalarT pm    = mechanicalPower(pset, head, q, g, omega);

        const ScalarT ev     = vref - vf;
        const ScalarT ep     = pset + pullBack(omega) + pinertia - pf;
        const ScalarT up     = Kptrq_ * ep + xp;
        const ScalarT porder = Math::clamp((Math::clamp(up, Pmin_, Pmax_) - pord) / Tpo_, dPmin_, dPmax_);

        const ScalarT il      = Math::linseg(vm, VLVPL1_, VLVPL2_, GLVPL_) + KL * Math::ramp(vm - VLVPL2_);
        const ScalarT ip_rate = rrpwr<ScalarT>(ip, (activeCommand(pord, ec) - ip) / Tipcmd_, RIP_LVPL_);

        f[XBF]   = -xbf_dot + (freq - xbf) / Tbf_;
        f[XN]    = -xn_dot + (fdb - xn) / Tnp_;
        f[XFF]   = -xff_dot + (ef - xff) / Tff_;
        f[XI]    = -xi_dot + xff / Tr_;
        f[PD]    = -pd_dot + (-Dv_ * deadband(xbf - freqref) - pd) / TD_;
        f[PSET]  = -pset_dot + Math::clamp((pref + dp + pd - pset) / TIME_CONSTANT_MINIMUM<RealT>, dPsetmin_, dPsetmax_);
        f[XGF]   = -xgf_dot + (Kg1_ * gateReference(pset) - xgf) / Tg1_;
        f[XGI]   = -xgi_dot + Math::antiwindup(xgi, Kigov_ * eg, Gmin2_, Gmax2_);
        f[XGD]   = -xgd_dot + (eg - xgd) / Tdgov_;
        f[V]     = -v_dot + Math::antiwindup(v, (Kp1_ * (xgf - g + ug) - v) / Tp1_, VCL1_, VOP1_);
        f[G]     = -g_dot + Math::antiwindup(g, v, Gmin1_, Gmax1_);
        f[Q]     = -q_dot + head_gain_[0] * (H0_ - head) + head_gain_[1] * (H0_ - head2) + head_gain_[2] * (H0_ - head3) + head_gain_[3] * (H0_ - head4);
        f[OMEGA] = -omega_dot + (pm - pe) * (ONE<RealT> / speed) / (TWO<RealT> * H_);
        f[VF]    = -vf_dot + (ec + vreg_on_ * (vreg - ec) - vf) / Tv_;
        f[XV]    = -xv_dot + Kiv_ * ev;
        f[EQCMD] = -eqcmd_dot + Math::antiwindup(eqcmd, (Kpv_ * ev + xv - eqcmd) / Te_, Eqmin_, Eqmax_);
        f[PF]    = -pf_dot + (pe - pf) / Tp_;
        f[XP]    = -xp_dot + Math::antiwindup(up, Kitrq_ * ep, Pmin_, Pmax_);
        f[PORD]  = -pord_dot + Math::antiwindup(pord, porder, Pmin_, Pmax_);
        f[EQ]    = -eq_dot + (eqcmd - eq) / Tiqcmd_;
        f[IP]    = -ip_dot + ip_rate + lvpl_on_ * (Math::min(ip_rate, (il - ip) / TIME_CONSTANT_MINIMUM<RealT>) - ip_rate);
        f[VM]    = -vm_dot + (ec - vm) / T_LVPL_;
        f[HEAD]  = -head + mode_on_ * (ratio * ratio) + (ONE<RealT> - mode_on_) * (speed * speed) * (A0_ + B0_ * q + C0_ * q * q);
        f[EHV]   = -ehv + highVoltageCurrent(ehv) + KHV * (ec - VHVRCR_);

        return 0;
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Aspsh<scalar_type, index_type>::evaluateCouplingResidual(
          const ScalarT*                  y,
          [[maybe_unused]] const ScalarT* yp,
          const ScalarT*                  w,
          ScalarT*                        h)
      {
        const ScalarT vr      = w[VR];
        const ScalarT vi      = w[VI];
        const ScalarT ec      = terminalVoltage(vr, vi);
        const ScalarT ipnet   = this->toSystemBase(activeCurrent(y[IP], ec));
        const ScalarT iqnet   = this->toSystemBase((y[EQ] - ec) / Xeq_ - highVoltageCurrent(y[EHV]));
        const ScalarT inverse = ONE<RealT> / ec;
        const ScalarT ur      = vr * inverse;
        const ScalarT ui      = vi * inverse;

        h[IR]      = ur * ipnet + ui * iqnet;
        h[II]      = ui * ipnet - ur * iqnet;
        h[PBRANCH] = ec * ipnet;
        h[QBRANCH] = ec * iqnet;

        return 0;
      }

      //
      //  Private methods
      //

      /// Water time constants of the attached units
      template <typename scalar_type, typename index_type>
      typename Aspsh<scalar_type, index_type>::PenstockT Aspsh<scalar_type, index_type>::penstock() const
      {
        const auto& in = ports_.in;

        const RealT s2     = static_cast<RealT>(in.template get<AspshSignalInputs::head2>().connected());
        const RealT s3     = static_cast<RealT>(in.template get<AspshSignalInputs::head3>().connected());
        const RealT s4     = static_cast<RealT>(in.template get<AspshSignalInputs::head4>().connected());
        const RealT shared = static_cast<RealT>(s2 + s3 + s4 > ZERO<RealT>);

        return {{{shared * Tw11_ + (ONE<RealT> - shared) * Tw_, s2 * Tw12_, s3 * Tw13_, s4 * Tw14_},
                 {s2 * Tw21_, Tw22_, s2 * s3 * Tw23_, s2 * s4 * Tw24_},
                 {s3 * Tw31_, s3 * s2 * Tw32_, Tw33_, s3 * s4 * Tw34_},
                 {s4 * Tw41_, s4 * s2 * Tw42_, s4 * s3 * Tw43_, Tw44_}}};
      }

      /// Cofactor of row `j` and the first column
      template <typename scalar_type, typename index_type>
      typename Aspsh<scalar_type, index_type>::RealT Aspsh<scalar_type, index_type>::cofactor(const PenstockT& t, size_t j) const
      {
        const auto& a = t[(j + 1) % UNITS];
        const auto& b = t[(j + 2) % UNITS];
        const auto& c = t[(j + 3) % UNITS];

        const RealT sign = ONE<RealT> - TWO<RealT> * static_cast<RealT>(j % 2);

        return sign * (a[1] * (b[2] * c[3] - b[3] * c[2]) - a[2] * (b[1] * c[3] - b[3] * c[1]) + a[3] * (b[1] * c[2] - b[2] * c[1]));
      }

      /// Terminal voltage magnitude
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Aspsh<scalar_type, index_type>::terminalVoltage(ScalarT vr, ScalarT vi) const
      {
        return std::sqrt(vr * vr + vi * vi + std::numeric_limits<RealT>::min());
      }

      /// Frequency error beyond the deadband
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Aspsh<scalar_type, index_type>::deadband(ScalarT error) const
      {
        const RealT band = freq_system_base_ * DB_;

        return Math::deadband2(freq_system_base_ * error, -band, band) / freq_system_base_;
      }

      /// Power of the rotor-speed pull-back
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Aspsh<scalar_type, index_type>::pullBack(ScalarT omega) const
      {
        return Klim_ * Math::deadband2(omega, wPBmin_, wPBmax_);
      }

      /// Optimal gate position
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Aspsh<scalar_type, index_type>::gateReference(ScalarT pset) const
      {
        const ScalarT pa   = mode_sign_ * pset;
        const ScalarT pump = GATE[0] + Math::linseg(pa, PGATE[0], PGATE[1], GATE[1] - GATE[0]) + Math::linseg(pa, PGATE[1], PGATE[2], GATE[2] - GATE[1]);

        return mode_on_ * (pa + gopt_) + (ONE<RealT> - mode_on_) * pump;
      }

      /// Speed error of the turbine governor
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Aspsh<scalar_type, index_type>::speedError(ScalarT pset, ScalarT omega, ScalarT g) const
      {
        return mode_on_ * (KW * mode_sign_ * pset + wopt_ - omega - rgate_ * g);
      }

      /// Mechanical power per unit of head and flow
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Aspsh<scalar_type, index_type>::powerGain(ScalarT pset) const
      {
        const ScalarT pa = mode_sign_ * pset;

        ScalarT efficiency{EFF[0]};
#pragma GCC unroll 7
        for (size_t k = 0; k + 1 < PEFF.size(); ++k)
        {
          efficiency += Math::linseg(pa, PEFF[k], PEFF[k + 1], EFF[k + 1] - EFF[k]);
        }
        return mode_on_ * At_ + (ONE<RealT> - mode_on_) / efficiency;
      }

      /// Mechanical power of the pump-turbine
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Aspsh<scalar_type, index_type>::mechanicalPower(ScalarT pset, ScalarT head, ScalarT q, ScalarT g, ScalarT omega) const
      {
        return Trate_ * (powerGain(pset) * (head * (q - qnl_)) - Dturb_ * g * (omega - speed_));
      }

      /// Active-current command
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Aspsh<scalar_type, index_type>::activeCommand(ScalarT pord, ScalarT ec) const
      {
        return Math::clamp(pord / Math::max(ec, VDIV), IPmin_, IPmax_);
      }

      /// Active current after the low-voltage logic
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Aspsh<scalar_type, index_type>::activeCurrent(ScalarT ip, ScalarT ec) const
      {
        return ip * Math::linseg(ec, VA0, VA1, ONE<RealT>);
      }

      /// Reactive current absorbed by the high-voltage logic
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Aspsh<scalar_type, index_type>::highVoltageCurrent(ScalarT ehv) const
      {
        return Math::clamp(ehv, ZERO<RealT>, CurHVRCR_);
      }

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. The operating point supplies the required values.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Aspsh<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Aspsh");
        const Model::ParameterReader    reader(data, "Aspsh");

        in_service_ = initial_values.readBool(InitialValue::in_service).value_or(true);
        if (in_service_)
        {
          ir_ = initial_values.requireReal(InitialValue::ir);
          ii_ = initial_values.requireReal(InitialValue::ii);
        }
        pbranch_ = initial_values.requireReal(InitialValue::pbranch);
        qbranch_ = initial_values.requireReal(InitialValue::qbranch);
        speed_   = initial_values.requireReal(InitialValue::speed);
        head_    = initial_values.requireReal(InitialValue::head);
        freq_    = initial_values.readReal(InitialValue::freq).value_or(freq_);
        freqref_ = initial_values.readReal(InitialValue::freqref).value_or(freqref_);
        pref_    = initial_values.readReal(InitialValue::pref).value_or(pref_);
        vref_    = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vreg_    = initial_values.readReal(InitialValue::vreg).value_or(vreg_);
        head2_   = initial_values.readReal(InitialValue::head2).value_or(head2_);
        head3_   = initial_values.readReal(InitialValue::head3).value_or(head3_);
        head4_   = initial_values.readReal(InitialValue::head4).value_or(head4_);
        gate_    = initial_values.requireReal(InitialValue::gate);

        mva_      = reader.readReal(Params::mva).value_or(mva_);
        IMODE_    = reader.readInteger(Params::IMODE).value_or(IMODE_);
        Tbf_      = reader.readNonNegative(Params::Tbf).value_or(Tbf_);
        DB_       = reader.readNonNegative(Params::DB).value_or(DB_);
        Tn_       = reader.readNonNegative(Params::Tn).value_or(Tn_);
        Tnp_      = reader.readNonNegative(Params::Tnp).value_or(Tnp_);
        Tff_      = reader.readNonNegative(Params::Tff).value_or(Tff_);
        rr_       = reader.readReal(Params::rr).value_or(rr_);
        Tr_       = reader.readNonNegative(Params::Tr).value_or(Tr_);
        R_        = reader.readNonNegative(Params::R).value_or(R_);
        Hv_       = reader.readNonNegative(Params::Hv).value_or(Hv_);
        Dv_       = reader.readNonNegative(Params::Dv).value_or(Dv_);
        TD_       = reader.readNonNegative(Params::TD).value_or(TD_);
        dPsetmin_ = reader.readReal(Params::dPsetmin).value_or(dPsetmin_);
        dPsetmax_ = reader.readReal(Params::dPsetmax).value_or(dPsetmax_);
        H_        = reader.readNonNegative(Params::H).value_or(H_);
        wPBmin_   = reader.readReal(Params::wPBmin).value_or(wPBmin_);
        wPBmax_   = reader.readReal(Params::wPBmax).value_or(wPBmax_);
        Klim_     = reader.readNonNegative(Params::Klim).value_or(Klim_);
        Kg1_      = reader.readReal(Params::Kg1).value_or(Kg1_);
        Tg1_      = reader.readNonNegative(Params::Tg1).value_or(Tg1_);
        Kp1_      = reader.readReal(Params::Kp1).value_or(Kp1_);
        Tp1_      = reader.readNonNegative(Params::Tp1).value_or(Tp1_);
        Kpgov_    = reader.readNonNegative(Params::Kpgov).value_or(Kpgov_);
        Kigov_    = reader.readNonNegative(Params::Kigov).value_or(Kigov_);
        Kdgov_    = reader.readNonNegative(Params::Kdgov).value_or(Kdgov_);
        Tdgov_    = reader.readNonNegative(Params::Tdgov).value_or(Tdgov_);
        Gmin1_    = reader.readReal(Params::Gmin1).value_or(Gmin1_);
        Gmax1_    = reader.readReal(Params::Gmax1).value_or(Gmax1_);
        Gmin2_    = reader.readReal(Params::Gmin2).value_or(Gmin2_);
        Gmax2_    = reader.readReal(Params::Gmax2).value_or(Gmax2_);
        rgate_    = reader.readNonNegative(Params::rgate).value_or(rgate_);
        Dturb_    = reader.readNonNegative(Params::Dturb).value_or(Dturb_);
        At_       = reader.readReal(Params::At).value_or(At_);
        Trate_    = reader.readReal(Params::Trate).value_or(Trate_);
        H0_       = reader.readReal(Params::H0).value_or(H0_);
        Kpsp_     = reader.readReal(Params::Kpsp).value_or(Kpsp_);
        Kisp_     = reader.readReal(Params::Kisp).value_or(Kisp_);
        qnl_      = reader.readReal(Params::qnl).value_or(qnl_);
        VOP1_     = reader.readReal(Params::VOP1).value_or(VOP1_);
        VCL1_     = reader.readReal(Params::VCL1).value_or(VCL1_);
        Tw_       = reader.readNonNegative(Params::Tw).value_or(Tw_);
        A0_       = reader.readReal(Params::A0).value_or(A0_);
        B0_       = reader.readReal(Params::B0).value_or(B0_);
        C0_       = reader.readReal(Params::C0).value_or(C0_);
        Tw11_     = reader.readNonNegative(Params::Tw11).value_or(Tw11_);
        Tw12_     = reader.readNonNegative(Params::Tw12).value_or(Tw12_);
        Tw13_     = reader.readNonNegative(Params::Tw13).value_or(Tw13_);
        Tw14_     = reader.readNonNegative(Params::Tw14).value_or(Tw14_);
        Tw21_     = reader.readNonNegative(Params::Tw21).value_or(Tw21_);
        Tw22_     = reader.readNonNegative(Params::Tw22).value_or(Tw22_);
        Tw23_     = reader.readNonNegative(Params::Tw23).value_or(Tw23_);
        Tw24_     = reader.readNonNegative(Params::Tw24).value_or(Tw24_);
        Tw31_     = reader.readNonNegative(Params::Tw31).value_or(Tw31_);
        Tw32_     = reader.readNonNegative(Params::Tw32).value_or(Tw32_);
        Tw33_     = reader.readNonNegative(Params::Tw33).value_or(Tw33_);
        Tw34_     = reader.readNonNegative(Params::Tw34).value_or(Tw34_);
        Tw41_     = reader.readNonNegative(Params::Tw41).value_or(Tw41_);
        Tw42_     = reader.readNonNegative(Params::Tw42).value_or(Tw42_);
        Tw43_     = reader.readNonNegative(Params::Tw43).value_or(Tw43_);
        Tw44_     = reader.readNonNegative(Params::Tw44).value_or(Tw44_);
        Tv_       = reader.readNonNegative(Params::Tv).value_or(Tv_);
        Kpv_      = reader.readNonNegative(Params::Kpv).value_or(Kpv_);
        Kiv_      = reader.readNonNegative(Params::Kiv).value_or(Kiv_);
        Te_       = reader.readNonNegative(Params::Te).value_or(Te_);
        Eqmin_    = reader.readReal(Params::Eqmin).value_or(Eqmin_);
        Eqmax_    = reader.readReal(Params::Eqmax).value_or(Eqmax_);
        Tp_       = reader.readNonNegative(Params::Tp).value_or(Tp_);
        Kptrq_    = reader.readNonNegative(Params::Kptrq).value_or(Kptrq_);
        Kitrq_    = reader.readNonNegative(Params::Kitrq).value_or(Kitrq_);
        Tpo_      = reader.readNonNegative(Params::Tpo).value_or(Tpo_);
        Pmin_     = reader.readReal(Params::Pmin).value_or(Pmin_);
        Pmax_     = reader.readReal(Params::Pmax).value_or(Pmax_);
        dPmin_    = reader.readReal(Params::dPmin).value_or(dPmin_);
        dPmax_    = reader.readReal(Params::dPmax).value_or(dPmax_);
        IPmin_    = reader.readReal(Params::IPmin).value_or(IPmin_);
        IPmax_    = reader.readReal(Params::IPmax).value_or(IPmax_);
        Tiqcmd_   = reader.readNonNegative(Params::Tiqcmd).value_or(Tiqcmd_);
        Tipcmd_   = reader.readNonNegative(Params::Tipcmd).value_or(Tipcmd_);
        VLVPL1_   = reader.readNonNegative(Params::VLVPL1).value_or(VLVPL1_);
        VLVPL2_   = reader.readReal(Params::VLVPL2).value_or(VLVPL2_);
        GLVPL_    = reader.readReal(Params::GLVPL).value_or(GLVPL_);
        VHVRCR_   = reader.readReal(Params::VHVRCR).value_or(VHVRCR_);
        CurHVRCR_ = reader.readNonNegative(Params::CurHVRCR).value_or(CurHVRCR_);
        RIP_LVPL_ = reader.readReal(Params::RIP_LVPL).value_or(RIP_LVPL_);
        T_LVPL_   = reader.readNonNegative(Params::T_LVPL).value_or(T_LVPL_);
        Xeq_      = reader.readReal(Params::Xeq).value_or(Xeq_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Aspsh<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::ir, [this]
                      { return h_.getData()[IR]; });
        monitor_->set(Variable::ii, [this]
                      { return h_.getData()[II]; });
        monitor_->set(Variable::p, [this]
                      { return h_.getData()[PBRANCH]; });
        monitor_->set(Variable::q, [this]
                      { return h_.getData()[QBRANCH]; });
        monitor_->set(Variable::speed, [this]
                      { return y_.getData()[OMEGA]; });
        monitor_->set(
            Variable::pmech,
            [this]
            {
              const auto* y = y_.getData();
              return mechanicalPower(y[PSET], y[HEAD], y[Q], y[G], y[OMEGA]);
            });
        monitor_->set(Variable::pset, [this]
                      { return y_.getData()[PSET]; });
        monitor_->set(Variable::gate, [this]
                      { return y_.getData()[G]; });
        monitor_->set(Variable::flow, [this]
                      { return y_.getData()[Q]; });
        monitor_->set(Variable::head, [this]
                      { return y_.getData()[HEAD]; });
        monitor_->set(Variable::eqcmd, [this]
                      { return y_.getData()[EQCMD]; });
        monitor_->set(Variable::ipcmd, [this]
                      { return activeCommand(y_.getData()[PORD], terminalVoltage(w_.getData()[VR], w_.getData()[VI])); });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Aspsh<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<ASPSH_MANIFEST>({&Tbf_, &Tnp_, &Tff_, &Tr_, &TD_, &Tg1_, &Tp1_, &Tdgov_, &Tv_, &Te_, &Tp_, &Tpo_, &Tiqcmd_, &Tipcmd_, &T_LVPL_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        wopt_      = static_cast<RealT>(-0.85) - QUARTER<RealT> * H0_;
        gopt_      = static_cast<RealT>(0.8) - H0_;
        mode_on_   = static_cast<RealT>(IMODE_ == 1);
        mode_sign_ = TWO<RealT> * mode_on_ - ONE<RealT>;
        lvpl_on_   = static_cast<RealT>(GLVPL_ > ZERO<RealT>);
      }
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
