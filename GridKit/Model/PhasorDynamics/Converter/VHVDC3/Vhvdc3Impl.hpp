/**
 * @file Vhvdc3Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the VHVDC3 converter model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/VHVDC3/Vhvdc3.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/VHVDC3/Vhvdc3Data.hpp>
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
       * @brief Construct a VHVDC3 converter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Vhvdc3<scalar_type, index_type>::Vhvdc3(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Vhvdc3InternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Vhvdc3ExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Vhvdc3CouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Vhvdc3<scalar_type, index_type>::~Vhvdc3() = default;

      /**
       * @brief Allocate the model vectors
       */
      template <typename scalar_type, typename index_type>
      int Vhvdc3<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        return 0;
      }

      /**
       * @brief Validate the VHVDC3 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Vhvdc3<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Vhvdc3");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT> && Vdcrated_ > ZERO<RealT>, "MWRate and Vdcrated must be positive");
        checks.check(Ldc_ > ZERO<RealT> && Cdc_ > ZERO<RealT>, "Ldc and Cdc must be positive");
        checks.check(ECHmax_ > ZERO<RealT>, "ECHmax must be positive");
        checks.check(d_ > ZERO<RealT>, "d must be positive");
        checks.check(Imax_ > ZERO<RealT> && Xfilt_ > ZERO<RealT>, "Imax and Xfilt must be positive");
        checks.check(RefFlag_ == 0 || RefFlag_ == 1 || RefFlag_ == 2, "RefFlag must be 0, 1, or 2");
        checks.check(ZERO<RealT> < Effrec_ && Effrec_ <= ONE<RealT>, "Effrec must be positive and at most 1");
        checks.check(ZERO<RealT> < Effinv_ && Effinv_ <= ONE<RealT>, "Effinv must be positive and at most 1");
        checks.check(ONE<RealT> < Vchopon_ && Vchopoff_ < Vchopon_, "Vchopon must be greater than 1 and Vchopoff");
        checks.check(Idmin_ < ZERO<RealT> && ZERO<RealT> < Idmax_, "Idmin must be negative and Idmax positive");
        checks.check(Iqmin_ < ZERO<RealT> && ZERO<RealT> < Iqmax_, "Iqmin must be negative and Iqmax positive");
        checks.check(Pmin_ <= ZERO<RealT> && ZERO<RealT> < Pmax_, "Pmin must not be positive and Pmax must be positive");
        checks.check((dPmin_ == ZERO<RealT> && dPmax_ == ZERO<RealT>) || (dPmin_ < ZERO<RealT> && dPmax_ > ZERO<RealT>), "dPmin must be negative and dPmax positive unless both are 0");
        checks.check((dQmin_ == ZERO<RealT> && dQmax_ == ZERO<RealT>) || (dQmin_ < ZERO<RealT> && dQmax_ > ZERO<RealT>), "dQmin must be negative and dQmax positive unless both are 0");
        checks.check(V1_ > ZERO<RealT> && V1_ < V2_ && V2_ < V3_ && V3_ < V4_ && V4_ <= V5_ && V5_ < V6_, "V1 to V6 must be positive and increasing");
        checks.check(Ipmax3_ < Ipmax2_ && Ipmax2_ < Ipmax1_ && Ipmax1_ <= Imax_, "Ipmax3, Ipmax2, and Ipmax1 must be increasing up to Imax");
        checks.check(Iqmin2_ <= ZERO<RealT> && Iqmin3_ <= ZERO<RealT>, "Iqmin2 and Iqmin3 must not be positive");
        checks.check(Vblkf_ < Vunblk_ && Vblkt_ < Vunblk_ && Vunblk_ < ONE<RealT>, "Vunblk must be less than 1 and greater than Vblkf and Vblkt");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Vhvdc3<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Vhvdc3: cannot initialize with invalid configuration\n";
          return 1;
        }
        if (!in_service_)
        {
          return this->initializeOutOfService();
        }

        auto* y = y_.getData();
        auto* w = w_.getData();
        auto* h = h_.getData();

        const auto& bus1 = bus_ports_.template get<ModelDataT::Buses::bus1>();
        w[VR1]           = bus1->Vr();
        w[VI1]           = bus1->Vi();
        const auto& bus2 = bus_ports_.template get<ModelDataT::Buses::bus2>();
        w[VR2]           = bus2->Vr();
        w[VI2]           = bus2->Vi();

        w[PREF]   = ScalarT{pref_};
        w[UDCREF] = ScalarT{udcref_};
        w[VQREF1] = ScalarT{vqref1_};
        w[VQREF2] = ScalarT{vqref2_};
        w[QREF1]  = ScalarT{qref1_};
        w[VAUX1]  = ScalarT{vaux1_};
        w[VAUX2]  = ScalarT{vaux2_};
        w[FREQ1]  = ScalarT{freq1_};
        w_.setDataUpdated();

        const ScalarT vr1 = w[VR1];
        const ScalarT vi1 = w[VI1];
        const ScalarT vt1 = voltage(vr1, vi1);
        const ScalarT vr2 = w[VR2];
        const ScalarT vi2 = w[VI2];
        const ScalarT vt2 = voltage(vr2, vi2);

        const ScalarT ir1{this->toComponentBase(ir1_)};
        const ScalarT ii1{this->toComponentBase(ii1_)};
        const ScalarT p1  = vr1 * ir1 + vi1 * ii1;
        const ScalarT q1  = vi1 * ir1 - vr1 * ii1;
        const ScalarT id1 = p1 / vt1;
        const ScalarT iq1 = q1 / vt1;
        const ScalarT ir2{this->toComponentBase(ir2_)};
        const ScalarT ii2{this->toComponentBase(ii2_)};
        const ScalarT p2  = vr2 * ir2 + vi2 * ii2;
        const ScalarT q2  = vi2 * ir2 - vr2 * ii2;
        const ScalarT id2 = p2 / vt2;
        const ScalarT iq2 = q2 / vt2;

        const ScalarT u2{udcref_ / Vdcrated_};
        const ScalarT il = dcPower(p2) / u2;
        const ScalarT wm{freq1_ - ONE<RealT>};
        const ScalarT pref{this->toComponentBase(pref_)};
        const ScalarT vo1 = s_form_ + s_follow_ * vt1;

        y[U1]    = u2 + rline_ * il;
        y[U2]    = u2;
        y[IL]    = il;
        y[SCH]   = ZERO<RealT>;
        y[ECH]   = ZERO<RealT>;
        y[S]     = ZERO<RealT>;
        y[VM1]   = vt1;
        y[VM2]   = vt2;
        y[PM1]   = p1;
        y[PM2]   = p2;
        y[QM1]   = q1;
        y[QM2]   = q2;
        y[XV1]   = (s_form_ + s_follow_ * s_volt_) * q1;
        y[XV2]   = s_volt_ * q2;
        y[XQ1]   = vo1 * iq1;
        y[XQ2]   = vt2 * iq2;
        y[QR1]   = vo1 * iq1;
        y[QR2]   = vt2 * iq2;
        y[PF]    = p1;
        y[WM]    = wm;
        y[PR]    = pref + frequencyResponse(wm);
        y[XD]    = vo1 * id1;
        y[XU]    = id2;
        y[XW]    = s_omega_ * (p1 - pref + kpw_ * wm);
        y[OMEGA] = ZERO<RealT>;
        y[XL]    = ZERO<RealT>;
        y[DELTA] = std::atan2(vi1, vr1);
        y[IG]    = iq1;
        y[ID1]   = id1;
        y[ID2]   = id2;
        y[ED1]   = vt1 + Rfilt_ * id1 + Xfilt_ * iq1;
        y[ED2]   = vt2 + Rfilt_ * id2 + Xfilt_ * iq2;
        y[EQ1]   = Xfilt_ * id1 - Rfilt_ * iq1;
        y[EQ2]   = Xfilt_ * id2 - Rfilt_ * iq2;
        y[SB1]   = ZERO<RealT>;
        y[SB2]   = ZERO<RealT>;
        y_.setDataUpdated();
        yp_.setToConst(static_cast<ScalarT>(ZERO<RealT>));

        h[IR1] = ScalarT{ir1_};
        h[II1] = ScalarT{ii1_};
        h[IR2] = ScalarT{ir2_};
        h[II2] = ScalarT{ii2_};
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
      int Vhvdc3<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[U1]    = in_service_;
        tag_[U2]    = in_service_;
        tag_[IL]    = in_service_;
        tag_[SCH]   = in_service_;
        tag_[ECH]   = in_service_;
        tag_[S]     = in_service_;
        tag_[VM1]   = in_service_;
        tag_[VM2]   = in_service_;
        tag_[PM1]   = in_service_;
        tag_[PM2]   = in_service_;
        tag_[QM1]   = in_service_;
        tag_[QM2]   = in_service_;
        tag_[XV1]   = in_service_;
        tag_[XV2]   = in_service_;
        tag_[XQ1]   = in_service_;
        tag_[XQ2]   = in_service_;
        tag_[QR1]   = in_service_;
        tag_[QR2]   = in_service_;
        tag_[PF]    = in_service_;
        tag_[WM]    = in_service_;
        tag_[PR]    = in_service_;
        tag_[XD]    = in_service_;
        tag_[XU]    = in_service_;
        tag_[XW]    = in_service_;
        tag_[OMEGA] = in_service_;
        tag_[XL]    = in_service_;
        tag_[DELTA] = in_service_;
        tag_[IG]    = in_service_;
        tag_[ID1]   = in_service_;
        tag_[ID2]   = in_service_;
        tag_[ED1]   = in_service_;
        tag_[ED2]   = in_service_;
        tag_[EQ1]   = in_service_;
        tag_[EQ2]   = in_service_;
        tag_[SB1]   = in_service_;
        tag_[SB2]   = in_service_;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Vhvdc3<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        auto*       h_indices = h_indices_.getData();
        const auto& bus1      = bus_ports_.template get<ModelDataT::Buses::bus1>();
        bus1.setVoltageIndices(&w_indices[VR1]);
        bus1.setCurrentIndices(&h_indices[IR1], &h_.getData()[IR1]);
        const auto& bus2 = bus_ports_.template get<ModelDataT::Buses::bus2>();
        bus2.setVoltageIndices(&w_indices[VR2]);
        bus2.setCurrentIndices(&h_indices[IR2], &h_.getData()[IR2]);
        h_indices_.setDataUpdated();
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Vhvdc3<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w    = w_.getData();
        const auto& bus1 = bus_ports_.template get<ModelDataT::Buses::bus1>();
        w[VR1]           = bus1->Vr();
        w[VI1]           = bus1->Vi();
        const auto& bus2 = bus_ports_.template get<ModelDataT::Buses::bus2>();
        w[VR2]           = bus2->Vr();
        w[VI2]           = bus2->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Vhvdc3<scalar_type, index_type>::scatter()
      {
        const auto* h    = h_.getData();
        const auto& bus1 = bus_ports_.template get<ModelDataT::Buses::bus1>();
        if (bus1.canScatter())
        {
          bus1->Ir() += h[IR1];
          bus1->Ii() += h[II1];
        }
        const auto& bus2 = bus_ports_.template get<ModelDataT::Buses::bus2>();
        if (bus2.canScatter())
        {
          bus2->Ir() += h[IR2];
          bus2->Ii() += h[II2];
        }
      }

      template <typename scalar_type, typename index_type>
      int Vhvdc3<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Vhvdc3<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Vhvdc3<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT u1    = y[U1];
        const ScalarT u2    = y[U2];
        const ScalarT il    = y[IL];
        const ScalarT sch   = y[SCH];
        const ScalarT ech   = y[ECH];
        const ScalarT s     = y[S];
        const ScalarT vm1   = y[VM1];
        const ScalarT vm2   = y[VM2];
        const ScalarT pm1   = y[PM1];
        const ScalarT pm2   = y[PM2];
        const ScalarT qm1   = y[QM1];
        const ScalarT qm2   = y[QM2];
        const ScalarT xv1   = y[XV1];
        const ScalarT xv2   = y[XV2];
        const ScalarT xq1   = y[XQ1];
        const ScalarT xq2   = y[XQ2];
        const ScalarT qr1   = y[QR1];
        const ScalarT qr2   = y[QR2];
        const ScalarT pf    = y[PF];
        const ScalarT wm    = y[WM];
        const ScalarT pr    = y[PR];
        const ScalarT xd    = y[XD];
        const ScalarT xu    = y[XU];
        const ScalarT xw    = y[XW];
        const ScalarT omega = y[OMEGA];
        const ScalarT xl    = y[XL];
        const ScalarT delta = y[DELTA];
        const ScalarT ig    = y[IG];
        const ScalarT id1   = y[ID1];
        const ScalarT id2   = y[ID2];
        const ScalarT ed1   = y[ED1];
        const ScalarT ed2   = y[ED2];
        const ScalarT eq1   = y[EQ1];
        const ScalarT eq2   = y[EQ2];
        const ScalarT sb1   = y[SB1];
        const ScalarT sb2   = y[SB2];

        const ScalarT u1_dot    = yp[U1];
        const ScalarT u2_dot    = yp[U2];
        const ScalarT il_dot    = yp[IL];
        const ScalarT sch_dot   = yp[SCH];
        const ScalarT ech_dot   = yp[ECH];
        const ScalarT s_dot     = yp[S];
        const ScalarT vm1_dot   = yp[VM1];
        const ScalarT vm2_dot   = yp[VM2];
        const ScalarT pm1_dot   = yp[PM1];
        const ScalarT pm2_dot   = yp[PM2];
        const ScalarT qm1_dot   = yp[QM1];
        const ScalarT qm2_dot   = yp[QM2];
        const ScalarT xv1_dot   = yp[XV1];
        const ScalarT xv2_dot   = yp[XV2];
        const ScalarT xq1_dot   = yp[XQ1];
        const ScalarT xq2_dot   = yp[XQ2];
        const ScalarT qr1_dot   = yp[QR1];
        const ScalarT qr2_dot   = yp[QR2];
        const ScalarT pf_dot    = yp[PF];
        const ScalarT wm_dot    = yp[WM];
        const ScalarT pr_dot    = yp[PR];
        const ScalarT xd_dot    = yp[XD];
        const ScalarT xu_dot    = yp[XU];
        const ScalarT xw_dot    = yp[XW];
        const ScalarT omega_dot = yp[OMEGA];
        const ScalarT xl_dot    = yp[XL];
        const ScalarT delta_dot = yp[DELTA];
        const ScalarT ig_dot    = yp[IG];
        const ScalarT id1_dot   = yp[ID1];
        const ScalarT id2_dot   = yp[ID2];
        const ScalarT ed1_dot   = yp[ED1];
        const ScalarT ed2_dot   = yp[ED2];
        const ScalarT eq1_dot   = yp[EQ1];
        const ScalarT eq2_dot   = yp[EQ2];
        const ScalarT sb1_dot   = yp[SB1];
        const ScalarT sb2_dot   = yp[SB2];

        const ScalarT pref   = this->toComponentBase(w[PREF]);
        const ScalarT udcref = w[UDCREF];
        const ScalarT vqref1 = w[VQREF1];
        const ScalarT vqref2 = w[VQREF2];
        const ScalarT qref1  = this->toComponentBase(w[QREF1]);
        const ScalarT vaux1  = w[VAUX1];
        const ScalarT vaux2  = w[VAUX2];
        const ScalarT freq1  = w[FREQ1];
        const ScalarT vr1    = w[VR1];
        const ScalarT vi1    = w[VI1];
        const ScalarT vr2    = w[VR2];
        const ScalarT vi2    = w[VI2];

        const ScalarT vt1  = voltage(vr1, vi1);
        const ScalarT vt2  = voltage(vr2, vi2);
        const ScalarT cd   = std::cos(delta);
        const ScalarT sd   = std::sin(delta);
        const ScalarT c1   = axis(vr1, vt1, cd);
        const ScalarT n1   = axis(vi1, vt1, sd);
        const ScalarT c2   = vr2 / vt2;
        const ScalarT n2   = vi2 / vt2;
        const ScalarT der1 = ed1 * c1 - eq1 * n1 - vr1;
        const ScalarT dei1 = ed1 * n1 + eq1 * c1 - vi1;
        const ScalarT ir1  = realCurrent(der1, dei1);
        const ScalarT ii1  = imaginaryCurrent(der1, dei1);
        const ScalarT p1   = vr1 * ir1 + vi1 * ii1;
        const ScalarT q1   = vi1 * ir1 - vr1 * ii1;
        const ScalarT der2 = ed2 * c2 - eq2 * n2 - vr2;
        const ScalarT dei2 = ed2 * n2 + eq2 * c2 - vi2;
        const ScalarT ir2  = realCurrent(der2, dei2);
        const ScalarT ii2  = imaginaryCurrent(der2, dei2);
        const ScalarT p2   = vr2 * ir2 + vi2 * ii2;
        const ScalarT q2   = vi2 * ir2 - vr2 * ii2;
        const ScalarT vq1  = s_form_ * (vi1 * cd - vr1 * sd);

        const ScalarT idc1 = converterCurrent(p1, u1);
        const ScalarT idc2 = converterCurrent(p2, u2);
        const ScalarT ich  = chopperCurrent(sch, u2);

        const ScalarT on1 = Math::sigmoid(HALF<RealT> - sb1 - s);
        const ScalarT on2 = Math::sigmoid(HALF<RealT> - sb2 - s);
        const ScalarT on  = on1 * on2;

        const ScalarT pgref = on * pref;
        const ScalarT plim  = powerLimit(vm1, vm2);
        const ScalarT pcmd  = pgref + frequencyResponse(wm);
        const ScalarT ps    = s_form_ * (pgref - kpw_ * wm + xw) + s_follow_ * pr;
        const ScalarT ep    = limit(ps, Pmin_, plim) - pf;
        const ScalarT eu    = u2 - udcref / Vdcrated_;
        const ScalarT iu    = limit(kpp_i_ * eu + xu, Idmin_, Idmax_);

        const ScalarT ev     = vqref1 - Qdrp_ * (qm1 - qref1) - vm1;
        const ScalarT ia1    = std::sqrt(id1 * id1 + CURRENT_KNEE);
        const ScalarT drop1  = circleDrop(ia1);
        const ScalarT iqmax1 = capability(ia1, iq3max_, kq2max_, kq1max_) - drop1;
        const ScalarT iqmin1 = capability(ia1, iq3min_, kq2min_, kq1min_) + drop1;
        const ScalarT qmax1  = vm1 * iqmax1;
        const ScalarT qmin1  = vm1 * iqmin1;
        const ScalarT ux1    = reactiveReference(vqref1, vaux1, vm1, pm1, qm1);
        const ScalarT qsel1  = limit(kxp1_ * ux1 + xv1, qmin1, qmax1);
        const ScalarT erq1   = reactiveError(qsel1, qm1);
        const ScalarT qpi1   = Kpq_ * erq1 + xq1;

        const ScalarT ia2    = std::sqrt(id2 * id2 + CURRENT_KNEE);
        const ScalarT drop2  = circleDrop(ia2);
        const ScalarT iqmax2 = capability(ia2, iq3max_, kq2max_, kq1max_) - drop2;
        const ScalarT iqmin2 = capability(ia2, iq3min_, kq2min_, kq1min_) + drop2;
        const ScalarT qmax2  = vm2 * iqmax2;
        const ScalarT qmin2  = vm2 * iqmin2;
        const ScalarT ux2    = reactiveReference(vqref2, vaux2, vm2, pm2, qm2);
        const ScalarT qsel2  = limit(kxp2_ * ux2 + xv2, qmin2, qmax2);
        const ScalarT erq2   = reactiveError(qsel2, qm2);
        const ScalarT qpi2   = Kpq_ * erq2 + xq2;

        const ScalarT pord   = limit(kpp_ir_ * ep + xd, Pmin_, plim);
        const ScalarT idpi   = s_form_ * xd - K_pv_ * vq1 + s_follow_ * pord / vm1;
        const ScalarT idr    = limit(idpi, Idmin_, Idmax_);
        const ScalarT iqr    = limit(K_pv_ * ev + xq1, Iqmin_, Iqmax_);
        const ScalarT excess = s_form_ * hinge(idr * idr + iqr * iqr - Imax_ * Imax_);
        const ScalarT lambda = Imax_ / std::sqrt(Imax_ * Imax_ + excess);
        const ScalarT idcmd1 = on * lambda * idr;
        const ScalarT idcmd2 = on * iu;

        const ScalarT edi = kpower_ * ep - K_iv_ * vq1;
        const ScalarT dhi = s_form_ * Idmax_ + s_follow_ * plim;
        const ScalarT eqi = kreactive_ * erq1 + kvoltage_ * ev;
        const ScalarT qlo = s_form_ * Iqmin_ + s_follow_ * qmin1;
        const ScalarT qhi = s_form_ * Iqmax_ + s_follow_ * qmax1;
        const ScalarT iq1 = s_form_ * ig + s_follow_ * on1 * limit(qr1 / vt1, iqmin1, iqmax1);
        const ScalarT iq2 = on2 * limit(qr2 / vt2, iqmin2, iqmax2);

        f[U1]    = -u1_dot + wc_ * (idc1 - il);
        f[U2]    = -u2_dot + wc_ * (idc2 + il - ich);
        f[IL]    = -il_dot + wl_ * (u1 - u2 - rline_ * il);
        f[SCH]   = -sch_dot + (Math::sigmoid(kch_ * (u2 - Vchopon_) + sch) - sch) / LATCH_TIME<RealT>;
        f[ECH]   = -ech_dot + MWRate_ * u2 * ich - ech / Tdiss_;
        f[S]     = -s_dot + Math::sigmoid(ech / ECHmax_ - ONE<RealT>) * (ONE<RealT> - s) / LATCH_TIME<RealT>;
        f[VM1]   = -vm1_dot + (vt1 - vm1) / Tr_;
        f[VM2]   = -vm2_dot + (vt2 - vm2) / Tr_;
        f[PM1]   = -pm1_dot + (p1 - pm1) / Tp_;
        f[PM2]   = -pm2_dot + (p2 - pm2) / Tp_;
        f[QM1]   = -qm1_dot + (q1 - qm1) / tq1_;
        f[QM2]   = -qm2_dot + (q2 - qm2) / Tq_;
        f[XV1]   = -xv1_dot + on1 * integrator(kxi1_ * ux1, xv1, qmin1, qmax1);
        f[XV2]   = -xv2_dot + on2 * integrator(kxi2_ * ux2, xv2, qmin2, qmax2);
        f[XQ1]   = -xq1_dot + on1 * integrator(eqi, xq1, qlo, qhi);
        f[XQ2]   = -xq2_dot + on2 * integrator(Kiq_ * erq2, xq2, qmin2, qmax2);
        f[QR1]   = -qr1_dot + limit((qpi1 - qr1) / RATE_TIME, rqmin_, rqmax_);
        f[QR2]   = -qr2_dot + limit((qpi2 - qr2) / RATE_TIME, rqmin_, rqmax_);
        f[PF]    = -pf_dot + (p1 - pf) / Tr_;
        f[WM]    = -wm_dot + (freq1 - ONE<RealT> - wm) / Tr_;
        f[PR]    = -pr_dot + limit((pcmd - pr) / RATE_TIME, rpmin_, rpmax_);
        f[XD]    = -xd_dot + integrator(edi, xd, dlo_, dhi);
        f[XU]    = -xu_dot + integrator(kip_i_ * eu, xu, Idmin_, Idmax_);
        f[XW]    = -xw_dot - s_form_ * kiw_ * wm;
        f[OMEGA] = -omega_dot + komega_ * (kdroop_ * ep - omega);
        f[XL]    = -xl_dot + kwind_ * limit(-klim_ * xl, Pmin_ - pf, plim - pf);
        f[DELTA] = -delta_dot + kdelta_ * (omega + limiterFrequency(pf, xl, plim));
        f[IG]    = -ig_dot + s_form_ * (on1 * lambda * iqr - ig) / Tg_r_;
        f[ID1]   = -id1_dot + (idcmd1 - id1) / td1_;
        f[ID2]   = -id2_dot + (idcmd2 - id2) / Tg_;
        f[ED1]   = -ed1_dot + (s_follow_ * vt1 + s_form_ * (vr1 * cd + vi1 * sd) + Rfilt_ * id1 + Xfilt_ * iq1 - ed1) / Te_;
        f[ED2]   = -ed2_dot + (vt2 + Rfilt_ * id2 + Xfilt_ * iq2 - ed2) / Te_;
        f[EQ1]   = -eq1_dot + (vq1 + Xfilt_ * id1 - Rfilt_ * iq1 - eq1) / Te_;
        f[EQ2]   = -eq2_dot + (Xfilt_ * id2 - Rfilt_ * iq2 - eq2) / Te_;
        f[SB1]   = -sb1_dot + blocking(vt1, sb1, s_b1_, Vblkf_);
        f[SB2]   = -sb2_dot + blocking(vt2, sb2, s_b2_, Vblkt_);

        return 0;
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Vhvdc3<scalar_type, index_type>::evaluateCouplingResidual(
          const ScalarT*                  y,
          [[maybe_unused]] const ScalarT* yp,
          const ScalarT*                  w,
          ScalarT*                        h)
      {
        const ScalarT delta = y[DELTA];
        const ScalarT ed1   = y[ED1];
        const ScalarT eq1   = y[EQ1];
        const ScalarT ed2   = y[ED2];
        const ScalarT eq2   = y[EQ2];

        const ScalarT vr1 = w[VR1];
        const ScalarT vi1 = w[VI1];
        const ScalarT vr2 = w[VR2];
        const ScalarT vi2 = w[VI2];

        const ScalarT vt1  = voltage(vr1, vi1);
        const ScalarT vt2  = voltage(vr2, vi2);
        const ScalarT c1   = axis(vr1, vt1, std::cos(delta));
        const ScalarT n1   = axis(vi1, vt1, std::sin(delta));
        const ScalarT c2   = vr2 / vt2;
        const ScalarT n2   = vi2 / vt2;
        const ScalarT der1 = ed1 * c1 - eq1 * n1 - vr1;
        const ScalarT dei1 = ed1 * n1 + eq1 * c1 - vi1;
        const ScalarT der2 = ed2 * c2 - eq2 * n2 - vr2;
        const ScalarT dei2 = ed2 * n2 + eq2 * c2 - vi2;

        h[IR1] = this->toSystemBase(realCurrent(der1, dei1));
        h[II1] = this->toSystemBase(imaginaryCurrent(der1, dei1));
        h[IR2] = this->toSystemBase(realCurrent(der2, dei2));
        h[II2] = this->toSystemBase(imaginaryCurrent(der2, dei2));

        return 0;
      }

      //
      //  Private methods
      //

      /// Voltage magnitude of a bus with a lower limit
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Vhvdc3<scalar_type, index_type>::voltage(ScalarT vr, ScalarT vi) const
      {
        const ScalarT vsq = vr * vr + vi * vi;

        return std::sqrt(std::sqrt(vsq * vsq + VOLTAGE_FLOOR4));
      }

      /// Component of the direct axis of converter 1
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Vhvdc3<scalar_type, index_type>::axis(ScalarT v, ScalarT vt, ScalarT forming) const
      {
        return s_follow_ * v / vt + s_form_ * forming;
      }

      /// Real current through the filter on component base
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Vhvdc3<scalar_type, index_type>::realCurrent(ScalarT der, ScalarT dei) const
      {
        return g_ * der - b_ * dei;
      }

      /// Imaginary current through the filter on component base
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Vhvdc3<scalar_type, index_type>::imaginaryCurrent(ScalarT der, ScalarT dei) const
      {
        return b_ * der + g_ * dei;
      }

      /// DC power of a converter with the active power `p` into its bus
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Vhvdc3<scalar_type, index_type>::dcPower(ScalarT p) const
      {
        return Effrec_ * p + kloss_ * Math::ramp(p);
      }

      /// DC current out of a converter, zero at zero voltage
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Vhvdc3<scalar_type, index_type>::converterCurrent(ScalarT p, ScalarT u) const
      {
        const ScalarT usq = u * u;

        return -dcPower(p) * (u * usq / (usq * usq + VOLTAGE_FLOOR4));
      }

      /// Chopper current
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Vhvdc3<scalar_type, index_type>::chopperCurrent(ScalarT sch, ScalarT u) const
      {
        return gch_ * sch * u;
      }

      /// Upper power limit at the lower one of the filtered voltages
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Vhvdc3<scalar_type, index_type>::powerLimit(ScalarT vm1, ScalarT vm2) const
      {
        const ScalarT vlo  = vm2 - hinge(vm2 - vm1);
        const ScalarT rise = slope1_ * vlo + (slope2_ - slope1_) * Math::ramp(vlo - V1_) + (slope3_ - slope2_) * Math::ramp(vlo - V2_) + (slope4_ - slope3_) * Math::ramp(vlo - V3_);
        const ScalarT fall = slope4_ * Math::ramp(vlo - V4_) + slope5_ * (Math::ramp(vlo - V5_) - Math::ramp(vlo - V6_));

        return Pmax_ - hinge(Pmax_ - rise + fall);
      }

      /// Power order of the frequency droop
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Vhvdc3<scalar_type, index_type>::frequencyResponse(ScalarT wm) const
      {
        return (Drpup_ * Math::ramp(-omega0_ * (wm + dbdup_)) - Drpdn_ * Math::ramp(omega0_ * (wm - dbddn_))) / omega0_;
      }

      /// Frequency deviation of the active power limiter
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Vhvdc3<scalar_type, index_type>::limiterFrequency(ScalarT pf, ScalarT xl, ScalarT plim) const
      {
        const ScalarT lower = (kplim_ * (Pmin_ - pf) + xl) / slim_;
        const ScalarT upper = (kplim_ * (plim - pf) + xl) / slim_;

        return slim_ * limit(ScalarT{ZERO<RealT>}, lower, upper);
      }

      /// Reactive current of the capability curve at the active current `ia`
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Vhvdc3<scalar_type, index_type>::capability(ScalarT ia, RealT iq3, RealT kq2, RealT kq1) const
      {
        return iq3 + kq2 * Math::ramp(ia - Ipmax3_) + (kq1 - kq2) * Math::ramp(ia - Ipmax2_) - kq1 * Math::ramp(ia - Ipmax1_);
      }

      /// Reactive current that the curve loses beyond its last point
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Vhvdc3<scalar_type, index_type>::circleDrop(ScalarT ia) const
      {
        const ScalarT ip = Ipmax1_ + Math::ramp(ia - Ipmax1_);

        return iq1max_ - sqrtramp((Imax_ - ip) * (Imax_ + ip));
      }

      /// Input of the voltage control or reactive power reference
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Vhvdc3<scalar_type, index_type>::reactiveReference(ScalarT xref, ScalarT vaux, ScalarT vm, ScalarT pm, ScalarT qm) const
      {
        const ScalarT ev = Math::deadband2(xref + vaux - vm - Kc_ * qm, -dbd1_, dbd1_);

        return s_volt_ * ev + this->toComponentBase(s_q_ * xref) + pm * std::tan(s_pf_ * xref);
      }

      /// Reactive power error after the deadband
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Vhvdc3<scalar_type, index_type>::reactiveError(ScalarT qsel, ScalarT qm) const
      {
        return Math::deadband2(qsel - qm, -dbd2_, dbd2_);
      }

      /// Positive part of `x` in the half-angle form of its square root
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Vhvdc3<scalar_type, index_type>::hinge(ScalarT x) const
      {
        return HALF<RealT> * HINGE_KNEE / std::tan(HALF<RealT> * std::atan2(ScalarT{HINGE_KNEE}, x));
      }

      /// Limit a value between two bounds
      template <typename scalar_type, typename index_type>
      template <typename LowerT, typename UpperT>
      __attribute__((always_inline)) inline scalar_type Vhvdc3<scalar_type, index_type>::limit(ScalarT x, LowerT lower, UpperT upper) const
      {
        return upper - hinge(upper - lower - hinge(x - lower));
      }

      /// Derivative of a limited integrator
      template <typename scalar_type, typename index_type>
      template <typename LowerT, typename UpperT>
      __attribute__((always_inline)) inline scalar_type Vhvdc3<scalar_type, index_type>::integrator(ScalarT rate, ScalarT x, LowerT lower, UpperT upper) const
      {
        const RealT kwind = ONE<RealT> / TIME_CONSTANT_MINIMUM<RealT>;

        return limit(rate, kwind * (lower - x), kwind * (upper - x));
      }

      /// Derivative of the blocking of a converter
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Vhvdc3<scalar_type, index_type>::blocking(ScalarT vt, ScalarT sb, RealT mask, RealT vblk) const
      {
        const ScalarT low     = mask * Math::sigmoid((vblk - vt) / (ONE<RealT> - vblk));
        const ScalarT restart = Math::sigmoid((vt - Vunblk_) / (ONE<RealT> - Vunblk_));

        return low * (ONE<RealT> - sb) / LATCH_TIME<RealT> - kblk_ * restart * sb;
      }

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. The operating point supplies the required values.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Vhvdc3<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Vhvdc3");
        const Model::ParameterReader    reader(data, "Vhvdc3");

        in_service_ = initial_values.readBool(InitialValue::in_service).value_or(true);
        if (in_service_)
        {
          ir1_    = initial_values.requireReal(InitialValue::ir1);
          ii1_    = initial_values.requireReal(InitialValue::ii1);
          ir2_    = initial_values.requireReal(InitialValue::ir2);
          ii2_    = initial_values.requireReal(InitialValue::ii2);
          udcref_ = initial_values.requireReal(InitialValue::udcref);
        }
        pref_   = initial_values.readReal(InitialValue::pref).value_or(pref_);
        vqref1_ = initial_values.readReal(InitialValue::vqref1).value_or(vqref1_);
        vqref2_ = initial_values.readReal(InitialValue::vqref2).value_or(vqref2_);
        qref1_  = initial_values.readReal(InitialValue::qref1).value_or(qref1_);
        vaux1_  = initial_values.readReal(InitialValue::vaux1).value_or(vaux1_);
        vaux2_  = initial_values.readReal(InitialValue::vaux2).value_or(vaux2_);
        freq1_  = initial_values.readReal(InitialValue::freq1).value_or(freq1_);

        MWRate_   = reader.readReal(Params::MWRate).value_or(MWRate_);
        GFMflag_  = reader.readBool(Params::GFMflag).value_or(GFMflag_);
        Vdcrated_ = reader.readReal(Params::Vdcrated).value_or(Vdcrated_);
        Rdc_      = reader.readNonNegative(Params::Rdc).value_or(Rdc_);
        Ldc_      = reader.readReal(Params::Ldc).value_or(Ldc_);
        Cdc_      = reader.readReal(Params::Cdc).value_or(Cdc_);
        Effrec_   = reader.readReal(Params::Effrec).value_or(Effrec_);
        Effinv_   = reader.readReal(Params::Effinv).value_or(Effinv_);
        Rchop_    = reader.readNonNegative(Params::Rchop).value_or(Rchop_);
        Vchopon_  = reader.readReal(Params::Vchopon).value_or(Vchopon_);
        Vchopoff_ = reader.readReal(Params::Vchopoff).value_or(Vchopoff_);
        Tdiss_    = reader.readNonNegative(Params::Tdiss).value_or(Tdiss_);
        ECHmax_   = reader.readReal(Params::ECHmax).value_or(ECHmax_);
        Tr_       = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Qdrp_     = reader.readNonNegative(Params::Qdrp).value_or(Qdrp_);
        K_pv_     = reader.readNonNegative(Params::K_pv).value_or(K_pv_);
        K_iv_     = reader.readNonNegative(Params::K_iv).value_or(K_iv_);
        Idmax_    = reader.readReal(Params::Idmax).value_or(Idmax_);
        Idmin_    = reader.readReal(Params::Idmin).value_or(Idmin_);
        Iqmax_    = reader.readReal(Params::Iqmax).value_or(Iqmax_);
        Iqmin_    = reader.readReal(Params::Iqmin).value_or(Iqmin_);
        Tg_r_     = reader.readNonNegative(Params::Tg_r).value_or(Tg_r_);
        kpw_      = reader.readNonNegative(Params::kpw).value_or(kpw_);
        kiw_      = reader.readNonNegative(Params::kiw).value_or(kiw_);
        Drp_      = reader.readNonNegative(Params::Drp).value_or(Drp_);
        d_        = reader.readReal(Params::d).value_or(d_);
        M_        = reader.readNonNegative(Params::M).value_or(M_);
        kplim_    = reader.readNonNegative(Params::kplim).value_or(kplim_);
        kilim_    = reader.readNonNegative(Params::kilim).value_or(kilim_);
        dbdup_    = reader.readNonNegative(Params::dbdup).value_or(dbdup_);
        dbddn_    = reader.readNonNegative(Params::dbddn).value_or(dbddn_);
        Drpup_    = reader.readNonNegative(Params::Drpup).value_or(Drpup_);
        Drpdn_    = reader.readNonNegative(Params::Drpdn).value_or(Drpdn_);
        dPmax_    = reader.readReal(Params::dPmax).value_or(dPmax_);
        dPmin_    = reader.readReal(Params::dPmin).value_or(dPmin_);
        Pmin_     = reader.readReal(Params::Pmin).value_or(Pmin_);
        Pmax_     = reader.readReal(Params::Pmax).value_or(Pmax_);
        P1_       = reader.readNonNegative(Params::P1).value_or(P1_);
        P2_       = reader.readNonNegative(Params::P2).value_or(P2_);
        P3_       = reader.readNonNegative(Params::P3).value_or(P3_);
        P4_       = reader.readNonNegative(Params::P4).value_or(P4_);
        V1_       = reader.readReal(Params::V1).value_or(V1_);
        V2_       = reader.readReal(Params::V2).value_or(V2_);
        V3_       = reader.readReal(Params::V3).value_or(V3_);
        V4_       = reader.readReal(Params::V4).value_or(V4_);
        V5_       = reader.readReal(Params::V5).value_or(V5_);
        V6_       = reader.readReal(Params::V6).value_or(V6_);
        kpp_ir_   = reader.readNonNegative(Params::kpp_ir).value_or(kpp_ir_);
        kip_ir_   = reader.readNonNegative(Params::kip_ir).value_or(kip_ir_);
        kpp_i_    = reader.readNonNegative(Params::kpp_i).value_or(kpp_i_);
        kip_i_    = reader.readNonNegative(Params::kip_i).value_or(kip_i_);
        Tg_       = reader.readNonNegative(Params::Tg).value_or(Tg_);
        Tq_       = reader.readNonNegative(Params::Tq).value_or(Tq_);
        Tp_       = reader.readNonNegative(Params::Tp).value_or(Tp_);
        Kc_       = reader.readNonNegative(Params::Kc).value_or(Kc_);
        dbd1_     = reader.readNonNegative(Params::dbd1).value_or(dbd1_);
        Kpv_      = reader.readNonNegative(Params::Kpv).value_or(Kpv_);
        Kiv_      = reader.readNonNegative(Params::Kiv).value_or(Kiv_);
        RefFlag_  = reader.readInteger(Params::RefFlag).value_or(RefFlag_);
        dbd2_     = reader.readNonNegative(Params::dbd2).value_or(dbd2_);
        Kpq_      = reader.readNonNegative(Params::Kpq).value_or(Kpq_);
        Kiq_      = reader.readNonNegative(Params::Kiq).value_or(Kiq_);
        dQmax_    = reader.readReal(Params::dQmax).value_or(dQmax_);
        dQmin_    = reader.readReal(Params::dQmin).value_or(dQmin_);
        Imax_     = reader.readReal(Params::Imax).value_or(Imax_);
        Ipmax1_   = reader.readReal(Params::Ipmax1).value_or(Ipmax1_);
        Ipmax2_   = reader.readReal(Params::Ipmax2).value_or(Ipmax2_);
        Ipmax3_   = reader.readNonNegative(Params::Ipmax3).value_or(Ipmax3_);
        Iqmax2_   = reader.readNonNegative(Params::Iqmax2).value_or(Iqmax2_);
        Iqmax3_   = reader.readNonNegative(Params::Iqmax3).value_or(Iqmax3_);
        Iqmin2_   = reader.readReal(Params::Iqmin2).value_or(Iqmin2_);
        Iqmin3_   = reader.readReal(Params::Iqmin3).value_or(Iqmin3_);
        Vblkf_    = reader.readNonNegative(Params::Vblkf).value_or(Vblkf_);
        Vblkt_    = reader.readNonNegative(Params::Vblkt).value_or(Vblkt_);
        Vunblk_   = reader.readReal(Params::Vunblk).value_or(Vunblk_);
        plldelay_ = reader.readNonNegative(Params::plldelay).value_or(plldelay_);
        Te_       = reader.readNonNegative(Params::Te).value_or(Te_);
        Rfilt_    = reader.readNonNegative(Params::Rfilt).value_or(Rfilt_);
        Xfilt_    = reader.readReal(Params::Xfilt).value_or(Xfilt_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Vhvdc3<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::p1, [this]
                      { return w_.getData()[VR1] * h_.getData()[IR1] + w_.getData()[VI1] * h_.getData()[II1]; });
        monitor_->set(Variable::q1, [this]
                      { return w_.getData()[VI1] * h_.getData()[IR1] - w_.getData()[VR1] * h_.getData()[II1]; });
        monitor_->set(Variable::p2, [this]
                      { return w_.getData()[VR2] * h_.getData()[IR2] + w_.getData()[VI2] * h_.getData()[II2]; });
        monitor_->set(Variable::q2, [this]
                      { return w_.getData()[VI2] * h_.getData()[IR2] - w_.getData()[VR2] * h_.getData()[II2]; });
        monitor_->set(Variable::udc1, [this]
                      { return y_.getData()[U1] * Vdcrated_; });
        monitor_->set(Variable::udc2, [this]
                      { return y_.getData()[U2] * Vdcrated_; });
        monitor_->set(Variable::idc, [this]
                      { return y_.getData()[IL] * ibase_; });
        monitor_->set(Variable::ich, [this]
                      { return chopperCurrent(y_.getData()[SCH], y_.getData()[U2]) * ibase_; });
        monitor_->set(Variable::ech, [this]
                      { return y_.getData()[ECH]; });
        monitor_->set(Variable::speed, [this]
                      { return s_form_ * (y_.getData()[OMEGA] + limiterFrequency(y_.getData()[PF], y_.getData()[XL], powerLimit(y_.getData()[VM1], y_.getData()[VM2]))); });
        monitor_->set(Variable::block1, [this]
                      { return Math::sigmoid(y_.getData()[SB1] - HALF<RealT>); });
        monitor_->set(Variable::block2, [this]
                      { return Math::sigmoid(y_.getData()[SB2] - HALF<RealT>); });
        monitor_->set(Variable::trip, [this]
                      { return y_.getData()[S]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Vhvdc3<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<VHVDC3_MANIFEST>({&Tdiss_, &Tr_, &Tg_r_, &Tg_, &Tq_, &Tp_, &plldelay_, &Te_});

        this->setComponentBase(MWRate_ * static_cast<RealT>(1.0e6));

        s_form_   = static_cast<RealT>(GFMflag_);
        s_follow_ = ONE<RealT> - s_form_;
        s_omega_  = s_form_ * static_cast<RealT>(kiw_ > ZERO<RealT>);
        s_volt_   = static_cast<RealT>(RefFlag_ == 1);
        s_pf_     = static_cast<RealT>(RefFlag_ == 2);
        s_q_      = ONE<RealT> - s_volt_ - s_pf_;

        const auto rate = [](RealT bound, RealT other, RealT sign)
        { return bound + static_cast<RealT>(bound == ZERO<RealT> && other == ZERO<RealT>) * sign * RATE_UNLIMITED; };
        rpmin_ = rate(dPmin_, dPmax_, -ONE<RealT>);
        rpmax_ = rate(dPmax_, dPmin_, ONE<RealT>);
        rqmin_ = rate(dQmin_, dQmax_, -ONE<RealT>);
        rqmax_ = rate(dQmax_, dQmin_, ONE<RealT>);

        kblk_ = std::numbers::ln2_v<RealT> / plldelay_;
        s_b1_ = static_cast<RealT>(Vblkf_ > ZERO<RealT>);
        s_b2_ = static_cast<RealT>(Vblkt_ > ZERO<RealT>);

        ibase_ = MWRate_ / Vdcrated_;
        rline_ = Rdc_ * ibase_ / Vdcrated_;
        wl_    = static_cast<RealT>(1.0e3) * Vdcrated_ / (Ldc_ * ibase_);
        wc_    = static_cast<RealT>(1.0e6) * ibase_ / (Cdc_ * Vdcrated_);
        kloss_ = ONE<RealT> / Effinv_ - Effrec_;
        if (Rchop_ > ZERO<RealT>)
        {
          gch_ = ONE<RealT> / Rchop_;
        }
        kch_ = ONE<RealT> / (Vchopon_ - Vchopoff_);
        g_   = Rfilt_ / (Rfilt_ * Rfilt_ + Xfilt_ * Xfilt_);
        b_   = -Xfilt_ / (Rfilt_ * Rfilt_ + Xfilt_ * Xfilt_);

        omega0_    = TWO<RealT> * std::numbers::pi_v<RealT> * freq_system_base_;
        kpower_    = s_follow_ * kip_ir_;
        kreactive_ = s_follow_ * Kiq_;
        kvoltage_  = s_form_ * K_iv_;
        kdroop_    = Drp_ / d_;
        komega_    = s_form_ / std::max(M_ / d_, TIME_CONSTANT_MINIMUM<RealT>);
        kwind_     = s_form_ * kilim_;
        kdelta_    = s_form_ * omega0_;
        td1_       = s_form_ * Tg_r_ + s_follow_ * Tg_;
        tq1_       = s_form_ * Tr_ + s_follow_ * Tq_;
        slim_      = std::max(kplim_, LIMITER_GAIN_MINIMUM);
        klim_      = ONE<RealT> / (TIME_CONSTANT_MINIMUM<RealT> * std::max(kilim_, LIMITER_GAIN_MINIMUM));

        dlo_  = s_form_ * Idmin_ + s_follow_ * Pmin_;
        kxp2_ = s_volt_ * Kpv_ + ONE<RealT> - s_volt_;
        kxp1_ = s_follow_ * kxp2_;
        kxi2_ = s_volt_ * Kiv_;
        kxi1_ = s_follow_ * kxi2_;

        const auto circle = [this](RealT ip)
        { return std::sqrt(std::max(Imax_ * Imax_ - ip * ip, ZERO<RealT>)); };
        iq1max_            = circle(Ipmax1_);
        const RealT iq2max = std::min(Iqmax2_, circle(Ipmax2_));
        const RealT iq2min = std::max(Iqmin2_, -circle(Ipmax2_));
        iq3max_            = std::min(Iqmax3_, circle(Ipmax3_));
        iq3min_            = std::max(Iqmin3_, -circle(Ipmax3_));
        kq1max_            = (iq1max_ - iq2max) / (Ipmax1_ - Ipmax2_);
        kq2max_            = (iq2max - iq3max_) / (Ipmax2_ - Ipmax3_);
        kq1min_            = (-iq1max_ - iq2min) / (Ipmax1_ - Ipmax2_);
        kq2min_            = (iq2min - iq3min_) / (Ipmax2_ - Ipmax3_);

        slope1_ = P1_ / V1_;
        slope2_ = (P2_ - P1_) / (V2_ - V1_);
        slope3_ = (P3_ - P2_) / (V3_ - V2_);
        slope4_ = (P4_ - P3_) / (V4_ - V3_);
        slope5_ = P4_ / (V6_ - V5_);
      }
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
