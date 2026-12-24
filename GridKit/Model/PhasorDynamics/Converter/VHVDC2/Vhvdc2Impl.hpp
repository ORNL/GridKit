/**
 * @file Vhvdc2Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the VHVDC2 VSC DC line model.
 */

#pragma once

#include <algorithm>
#include <array>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/VHVDC2/Vhvdc2.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/VHVDC2/Vhvdc2Data.hpp>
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
       * @brief Construct a VHVDC2 VSC DC line from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Vhvdc2<scalar_type, index_type>::Vhvdc2(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Vhvdc2InternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Vhvdc2ExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Vhvdc2CouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Vhvdc2<scalar_type, index_type>::~Vhvdc2() = default;

      /**
       * @brief Validate the VHVDC2 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Vhvdc2<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Vhvdc2");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "ACMVABase must be positive");
        checks.check(DCMWRate_ > ZERO<RealT>, "DCMWRate must be positive");
        checks.check(udc_ > ZERO<RealT> && idc_ > ZERO<RealT>, "initial values udc and idc must be positive");
        checks.check(Idmin_ < Idmax_, "Idmin must be less than Idmax");
        checks.check(Udmin_ > ZERO<RealT> && Udmin_ < Udmax_, "Udmin must be positive and less than Udmax");
        checks.check(rp_on_ == ZERO<RealT> || (dPmin_ < ZERO<RealT> && dPmax_ > ZERO<RealT>), "dPmin must be negative and dPmax positive unless both are 0");
        checks.check(rq_on_ == ZERO<RealT> || (dQmin_ < ZERO<RealT> && dQmax_ > ZERO<RealT>), "dQmin must be negative and dQmax positive unless both are 0");
        checks.check(Pmin_ < Pmax_, "Pmin must be less than Pmax");
        checks.check(V1_ > ZERO<RealT> && V1_ < V2_ && V2_ < V3_ && V3_ < V4_ && V4_ <= V5_ && V5_ < V6_, "V1 to V6 must be positive and increasing");
        checks.check(Ipmax3_ < Ipmax2_ && Ipmax2_ < Ipmax1_ && Ipmax1_ <= Imax_, "Ipmax3, Ipmax2 and Ipmax1 must be increasing up to Imax");
        checks.check(Ipmin3_ < Ipmin2_ && Ipmin2_ < Ipmin1_ && Ipmin1_ <= Imax_, "Ipmin3, Ipmin2 and Ipmin1 must be increasing up to Imax");
        checks.check(Iqmax2_ >= ZERO<RealT> && Iqmax3_ >= ZERO<RealT>, "Iqmax2 and Iqmax3 must be nonnegative");
        checks.check(Iqmin2_ <= ZERO<RealT> && Iqmin3_ <= ZERO<RealT>, "Iqmin2 and Iqmin3 must be nonpositive");
        checks.check(plldelay_ == ZERO<RealT>, "plldelay must be 0; a timed restart is not modeled");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Vhvdc2<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Vhvdc2: cannot initialize with invalid configuration\n";
          return 1;
        }
        if (!in_service_)
        {
          return this->initializeOutOfService();
        }

        auto*       y    = y_.getData();
        auto*       w    = w_.getData();
        const auto& bus1 = bus_ports_.template get<ModelDataT::Buses::bus1>();
        w[VR1]           = bus1->Vr();
        w[VI1]           = bus1->Vi();
        const auto& bus2 = bus_ports_.template get<ModelDataT::Buses::bus2>();
        w[VR2]           = bus2->Vr();
        w[VI2]           = bus2->Vi();

        const ScalarT vr1 = w[VR1];
        const ScalarT vi1 = w[VI1];
        const ScalarT ec1 = std::sqrt(vr1 * vr1 + vi1 * vi1);
        const ScalarT vr2 = w[VR2];
        const ScalarT vi2 = w[VI2];
        const ScalarT ec2 = std::sqrt(vr2 * vr2 + vi2 * vi2);
        const ScalarT ir1{ir1_};
        const ScalarT ii1{ii1_};
        const ScalarT ir2{ir2_};
        const ScalarT ii2{ii2_};
        const ScalarT pref{this->toComponentBase(pref_)};
        const ScalarT udcref{udcref_};
        const ScalarT vqref1{vqref1_};
        const ScalarT vqref2{vqref2_};

        const ScalarT i0{idc_ / ibase_};
        const ScalarT uinv = ONE<RealT> - rline_ * i0;
        const ScalarT ucap{ONE<RealT>};
        const ScalarT udref = udcref / udc_;
        const ScalarT bdc   = l_on_ * (kpc_dc_ * i0 + uinv) + (ONE<RealT> - l_on_) * udref;
        const ScalarT vlo   = Math::min(ec1, ec2);
        const ScalarT pcap  = vp_on_ * Math::min(slope1_ * vlo + (slope2_ - slope1_) * Math::ramp(vlo - V1_) + (slope3_ - slope2_) * Math::ramp(vlo - V2_) + (slope4_ - slope3_) * Math::ramp(vlo - V3_) - slope4_ * Math::ramp(vlo - V4_) - slope5_ * (Math::ramp(vlo - V5_) - Math::ramp(vlo - V6_)), Pmax_) + (ONE<RealT> - vp_on_) * Pmax_;

        vblkf_ = static_cast<RealT>(blockingVoltage(static_cast<RealT>(i0), Vbf1_, Vbf2_, Vbf3_, Vbf4_));
        b1_on_ = ZERO<RealT>;
        if (vblkf_ > ZERO<RealT>)
        {
          b1_on_ = ONE<RealT>;
        }

        const ScalarT on1 = ONE<RealT> - b1_on_ * Math::below(ec1, vblkf_);

        vblkt_ = static_cast<RealT>(blockingVoltage(static_cast<RealT>(i0), Vbt1_, Vbt2_, Vbt3_, Vbt4_));
        b2_on_ = ZERO<RealT>;
        if (vblkt_ > ZERO<RealT>)
        {
          b2_on_ = ONE<RealT>;
        }

        const ScalarT on2    = ONE<RealT> - b2_on_ * Math::below(ec2, vblkt_);
        const ScalarT on     = on1 * on2;
        const ScalarT pacref = on * pref / kdc_;
        const ScalarT vsq1   = vr1 * vr1 + vi1 * vi1;
        const ScalarT vtt1{std::sqrt(vsq1 * vsq1 + static_cast<RealT>(1.0e-8))};
        const ScalarT vt1 = std::sqrt(vtt1);
        const ScalarT p1  = vt1 * vt1 / (ec1 * ec1) * this->toComponentBase(vr1 * ir1 + vi1 * ii1);
        const ScalarT ip1{std::sqrt(p1 * p1 + static_cast<RealT>(1.0e-12)) / vt1};
        const ScalarT icir1 = sqrtramp((Imax_ - ip1) * (Imax_ + ip1));
        const ScalarT qmax1 = vt1 * Math::min(d_on_ * (iqmax3_ + kqmax2_ * Math::ramp(ip1 - Ipmax3_) + (kqmax1_ - kqmax2_) * Math::ramp(ip1 - Ipmax2_) - kqmax1_ * Math::ramp(ip1 - Ipmax1_)) + (ONE<RealT> - d_on_) * Imax_, icir1);
        const ScalarT qmin1 = vt1 * Math::max(d_on_ * (iqmin3_ + kqmin2_ * Math::ramp(ip1 - Ipmin3_) + (kqmin1_ - kqmin2_) * Math::ramp(ip1 - Ipmin2_) - kqmin1_ * Math::ramp(ip1 - Ipmin1_)) + (ONE<RealT> - d_on_) * (-Imax_), -icir1);
        const ScalarT q1    = vt1 * vt1 / (ec1 * ec1) * this->toComponentBase(vi1 * ir1 - vr1 * ii1);

        pf1_on_ = ZERO<RealT>;
        if (RefFlag_ == 2 && std::abs(p1) * this->va_component_base_ >= static_cast<RealT>(1.0e3) && std::abs(q1) <= static_cast<RealT>(10.0) * std::abs(p1))
        {
          pf1_on_ = ONE<RealT>;
        }
        kq1_ = this->toComponentBase(ONE<RealT> - v_on_ - pf1_on_);

        const ScalarT uref1 = v_on_ * Math::deadband2(vqref1 - ec1 - Kc_ * q1, -dbd1_, dbd1_) + (pf1_on_ * p1 + kq1_) * vqref1;
        const ScalarT xv1   = v_on_ * q1;
        const ScalarT qsel1 = Math::clamp(kref_ * uref1 + xv1, qmin1, qmax1);
        const ScalarT eq1   = Math::deadband2(qsel1 - q1, -dbd2_, dbd2_);
        const ScalarT xq1   = q1 / on1;
        const ScalarT uq1   = Kpq_ * eq1 + xq1;
        const ScalarT vsq2  = vr2 * vr2 + vi2 * vi2;
        const ScalarT vtt2{std::sqrt(vsq2 * vsq2 + static_cast<RealT>(1.0e-8))};
        const ScalarT vt2 = std::sqrt(vtt2);
        const ScalarT p2  = vt2 * vt2 / (ec2 * ec2) * this->toComponentBase(vr2 * ir2 + vi2 * ii2);

        rect1_ = ZERO<RealT>;
        if (p1 < ZERO<RealT>)
        {
          rect1_ = ONE<RealT>;
        }
        const ScalarT rectified{std::min(static_cast<RealT>(p1), static_cast<RealT>(p2))};
        const ScalarT inverted{std::max(static_cast<RealT>(p1), static_cast<RealT>(p2))};

        effinv_              = static_cast<RealT>(inverted / (kdc_ * uinv * i0));
        const ScalarT pdcref = Math::clamp(rp_on_ * pacref + (ONE<RealT> - rp_on_) * pacref, static_cast<ScalarT>(Pmin_), pcap) / effinv_;
        const ScalarT ptr{Math::min(pdcref, bdc * bdc / (static_cast<RealT>(4.0) * adiv_))};
        const ScalarT disc{bdc * bdc - static_cast<RealT>(4.0) * adc_ * ptr};
        const ScalarT root{std::sqrt(HALF<RealT> * (disc + std::sqrt(disc * disc + static_cast<RealT>(1.0e-12))))};
        const ScalarT idcref = on * Math::clamp(TWO<RealT> * ptr / (bdc + root), ilo_, ihi_);
        const ScalarT iinv   = l_on_ * i0 + (ONE<RealT> - l_on_) * idcref;
        const ScalarT ip2{std::sqrt(p2 * p2 + static_cast<RealT>(1.0e-12)) / vt2};
        const ScalarT icir2 = sqrtramp((Imax_ - ip2) * (Imax_ + ip2));
        const ScalarT qmax2 = vt2 * Math::min(d_on_ * (iqmax3_ + kqmax2_ * Math::ramp(ip2 - Ipmax3_) + (kqmax1_ - kqmax2_) * Math::ramp(ip2 - Ipmax2_) - kqmax1_ * Math::ramp(ip2 - Ipmax1_)) + (ONE<RealT> - d_on_) * Imax_, icir2);
        const ScalarT qmin2 = vt2 * Math::max(d_on_ * (iqmin3_ + kqmin2_ * Math::ramp(ip2 - Ipmin3_) + (kqmin1_ - kqmin2_) * Math::ramp(ip2 - Ipmin2_) - kqmin1_ * Math::ramp(ip2 - Ipmin1_)) + (ONE<RealT> - d_on_) * (-Imax_), -icir2);
        effrect_            = static_cast<RealT>(-kdc_ * i0 / rectified);
        const ScalarT q2    = vt2 * vt2 / (ec2 * ec2) * this->toComponentBase(vi2 * ir2 - vr2 * ii2);

        pf2_on_ = ZERO<RealT>;
        if (RefFlag_ == 2 && std::abs(p2) * this->va_component_base_ >= static_cast<RealT>(1.0e3) && std::abs(q2) <= static_cast<RealT>(10.0) * std::abs(p2))
        {
          pf2_on_ = ONE<RealT>;
        }
        kq2_ = this->toComponentBase(ONE<RealT> - v_on_ - pf2_on_);

        const ScalarT uref2 = v_on_ * Math::deadband2(vqref2 - ec2 - Kc_ * q2, -dbd1_, dbd1_) + (pf2_on_ * p2 + kq2_) * vqref2;
        const ScalarT xv2   = v_on_ * q2;
        const ScalarT qsel2 = Math::clamp(kref_ * uref2 + xv2, qmin2, qmax2);
        const ScalarT eq2   = Math::deadband2(qsel2 - q2, -dbd2_, dbd2_);
        const ScalarT xq2   = q2 / on2;
        const ScalarT uq2   = Kpq_ * eq2 + xq2;

        y[UCAP]   = ucap;
        y[ILINE]  = i0;
        y[XDCV]   = i0;
        y[XDCI]   = uinv;
        y[VM1]    = ec1;
        y[VM2]    = ec2;
        y[XV1]    = xv1;
        y[XV2]    = xv2;
        y[PM1]    = p1;
        y[PM2]    = p2;
        y[XQ1]    = xq1;
        y[XQ2]    = xq2;
        y[QM1]    = q1;
        y[QM2]    = q2;
        y[PRATE]  = pacref;
        y[QRATE1] = uq1;
        y[QRATE2] = uq2;
        y[VTR1]   = vr1;
        y[VTR2]   = vr2;
        y[VTI1]   = vi1;
        y[VTI2]   = vi2;
        y[PCAP]   = pcap;
        y[PDCREF] = pdcref;
        y[BDC]    = bdc;
        y[PTR]    = ptr;
        y[IDCREF] = idcref;
        y[UINV]   = uinv;
        y[IINV]   = iinv;
        y[URECT]  = c_on_ * ucap + (ONE<RealT> - c_on_) * udref;
        y[IRECT]  = c_on_ * Math::clamp(kpv_dc_ * (udref - ucap) + i0, ilo_, ihi_) + (ONE<RealT> - c_on_) * iinv;
        y[P1]     = p1;
        y[Q1]     = q1;
        y[IP1]    = ip1;
        y[ICIR1]  = icir1;
        y[UREF1]  = uref1;
        y[EQ1]    = eq1;
        y[QMAX1]  = qmax1;
        y[QMIN1]  = qmin1;
        y[QSEL1]  = qsel1;
        y[QCMD1]  = Math::clamp(rq_on_ * uq1 + (ONE<RealT> - rq_on_) * uq1, qmin1, qmax1);
        y[P2]     = p2;
        y[Q2]     = q2;
        y[IP2]    = ip2;
        y[ICIR2]  = icir2;
        y[UREF2]  = uref2;
        y[EQ2]    = eq2;
        y[QMAX2]  = qmax2;
        y[QMIN2]  = qmin2;
        y[QSEL2]  = qsel2;
        y[QCMD2]  = Math::clamp(rq_on_ * uq2 + (ONE<RealT> - rq_on_) * uq2, qmin2, qmax2);
        y[Y_IR1]  = ir1_;
        y[Y_II1]  = ii1_;
        y[Y_IR2]  = ir2_;
        y[Y_II2]  = ii2_;

        w[PREF]   = ScalarT{pref_};
        w[UDCREF] = ScalarT{udcref_};
        w[VQREF1] = ScalarT{vqref1_};
        w[VQREF2] = ScalarT{vqref2_};

        w_.setDataUpdated();
        auto* h  = h_.getData();
        h[H_IR1] = y[Y_IR1];
        h[H_II1] = y[Y_II1];
        h[H_IR2] = y[Y_IR2];
        h[H_II2] = y[Y_II2];
        h_.setDataUpdated();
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
      int Vhvdc2<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[UCAP]   = in_service_;
        tag_[ILINE]  = in_service_;
        tag_[XDCV]   = in_service_;
        tag_[XDCI]   = in_service_;
        tag_[VM1]    = in_service_;
        tag_[VM2]    = in_service_;
        tag_[XV1]    = in_service_;
        tag_[XV2]    = in_service_;
        tag_[PM1]    = in_service_;
        tag_[PM2]    = in_service_;
        tag_[XQ1]    = in_service_;
        tag_[XQ2]    = in_service_;
        tag_[QM1]    = in_service_;
        tag_[QM2]    = in_service_;
        tag_[PRATE]  = in_service_;
        tag_[QRATE1] = in_service_;
        tag_[QRATE2] = in_service_;
        tag_[VTR1]   = in_service_;
        tag_[VTR2]   = in_service_;
        tag_[VTI1]   = in_service_;
        tag_[VTI2]   = in_service_;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Vhvdc2<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        auto*       h_indices = h_indices_.getData();
        const auto& bus1      = bus_ports_.template get<ModelDataT::Buses::bus1>();
        bus1.setVoltageIndices(&w_indices[VR1]);
        bus1.setCurrentIndices(&h_indices[H_IR1], &h_.getData()[H_IR1]);
        const auto& bus2 = bus_ports_.template get<ModelDataT::Buses::bus2>();
        bus2.setVoltageIndices(&w_indices[VR2]);
        bus2.setCurrentIndices(&h_indices[H_IR2], &h_.getData()[H_IR2]);
        h_indices_.setDataUpdated();
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Vhvdc2<scalar_type, index_type>::gather()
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
      void Vhvdc2<scalar_type, index_type>::scatter()
      {
        const auto* h    = h_.getData();
        const auto& bus1 = bus_ports_.template get<ModelDataT::Buses::bus1>();
        if (bus1.canScatter())
        {
          bus1->Ir() += h[H_IR1];
          bus1->Ii() += h[H_II1];
        }
        const auto& bus2 = bus_ports_.template get<ModelDataT::Buses::bus2>();
        if (bus2.canScatter())
        {
          bus2->Ir() += h[H_IR2];
          bus2->Ii() += h[H_II2];
        }
      }

      template <typename scalar_type, typename index_type>
      int Vhvdc2<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Vhvdc2<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Vhvdc2<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        if (!in_service_)
        {
          return this->evaluateOutOfService(y, f);
        }

        const ScalarT ucap   = y[UCAP];
        const ScalarT iline  = y[ILINE];
        const ScalarT xdcv   = y[XDCV];
        const ScalarT xdci   = y[XDCI];
        const ScalarT vm1    = y[VM1];
        const ScalarT vm2    = y[VM2];
        const ScalarT xv1    = y[XV1];
        const ScalarT xv2    = y[XV2];
        const ScalarT pm1    = y[PM1];
        const ScalarT pm2    = y[PM2];
        const ScalarT xq1    = y[XQ1];
        const ScalarT xq2    = y[XQ2];
        const ScalarT qm1    = y[QM1];
        const ScalarT qm2    = y[QM2];
        const ScalarT prate  = y[PRATE];
        const ScalarT qrate1 = y[QRATE1];
        const ScalarT qrate2 = y[QRATE2];
        const ScalarT vtr1   = y[VTR1];
        const ScalarT vtr2   = y[VTR2];
        const ScalarT vti1   = y[VTI1];
        const ScalarT vti2   = y[VTI2];
        const ScalarT pcap   = y[PCAP];
        const ScalarT pdcref = y[PDCREF];
        const ScalarT bdc    = y[BDC];
        const ScalarT ptr    = y[PTR];
        const ScalarT idcref = y[IDCREF];
        const ScalarT uinv   = y[UINV];
        const ScalarT iinv   = y[IINV];
        const ScalarT urect  = y[URECT];
        const ScalarT irect  = y[IRECT];
        const ScalarT p1     = y[P1];
        const ScalarT q1     = y[Q1];
        const ScalarT ip1    = y[IP1];
        const ScalarT icir1  = y[ICIR1];
        const ScalarT uref1  = y[UREF1];
        const ScalarT eq1    = y[EQ1];
        const ScalarT qmax1  = y[QMAX1];
        const ScalarT qmin1  = y[QMIN1];
        const ScalarT qsel1  = y[QSEL1];
        const ScalarT qcmd1  = y[QCMD1];
        const ScalarT p2     = y[P2];
        const ScalarT q2     = y[Q2];
        const ScalarT ip2    = y[IP2];
        const ScalarT icir2  = y[ICIR2];
        const ScalarT uref2  = y[UREF2];
        const ScalarT eq2    = y[EQ2];
        const ScalarT qmax2  = y[QMAX2];
        const ScalarT qmin2  = y[QMIN2];
        const ScalarT qsel2  = y[QSEL2];
        const ScalarT qcmd2  = y[QCMD2];
        const ScalarT ir1    = y[Y_IR1];
        const ScalarT ii1    = y[Y_II1];
        const ScalarT ir2    = y[Y_IR2];
        const ScalarT ii2    = y[Y_II2];

        const ScalarT ucap_dot   = yp[UCAP];
        const ScalarT iline_dot  = yp[ILINE];
        const ScalarT xdcv_dot   = yp[XDCV];
        const ScalarT xdci_dot   = yp[XDCI];
        const ScalarT vm1_dot    = yp[VM1];
        const ScalarT vm2_dot    = yp[VM2];
        const ScalarT xv1_dot    = yp[XV1];
        const ScalarT xv2_dot    = yp[XV2];
        const ScalarT pm1_dot    = yp[PM1];
        const ScalarT pm2_dot    = yp[PM2];
        const ScalarT xq1_dot    = yp[XQ1];
        const ScalarT xq2_dot    = yp[XQ2];
        const ScalarT qm1_dot    = yp[QM1];
        const ScalarT qm2_dot    = yp[QM2];
        const ScalarT prate_dot  = yp[PRATE];
        const ScalarT qrate1_dot = yp[QRATE1];
        const ScalarT qrate2_dot = yp[QRATE2];
        const ScalarT vtr1_dot   = yp[VTR1];
        const ScalarT vtr2_dot   = yp[VTR2];
        const ScalarT vti1_dot   = yp[VTI1];
        const ScalarT vti2_dot   = yp[VTI2];

        const ScalarT pref   = this->toComponentBase(w[PREF]);
        const ScalarT udcref = w[UDCREF];
        const ScalarT vqref1 = w[VQREF1];
        const ScalarT vqref2 = w[VQREF2];

        const ScalarT vr1    = w[VR1];
        const ScalarT vi1    = w[VI1];
        const ScalarT vr2    = w[VR2];
        const ScalarT vi2    = w[VI2];
        const ScalarT ec1    = std::sqrt(w[VR1] * w[VR1] + w[VI1] * w[VI1]);
        const ScalarT ec2    = std::sqrt(w[VR2] * w[VR2] + w[VI2] * w[VI2]);
        const ScalarT on1    = ONE<RealT> - b1_on_ * Math::below(vm1, vblkf_);
        const ScalarT on2    = ONE<RealT> - b2_on_ * Math::below(vm2, vblkt_);
        const ScalarT on     = on1 * on2;
        const ScalarT pacref = on * pref / kdc_;
        const ScalarT vlo    = Math::min(vm1, vm2);
        const ScalarT udref  = udcref / udc_;
        const ScalarT disc   = bdc * bdc - static_cast<RealT>(4.0) * adc_ * ptr;
        const ScalarT root   = std::sqrt(HALF<RealT> * (disc + std::sqrt(disc * disc + static_cast<RealT>(1.0e-12))));
        const ScalarT prect  = -kdc_ * urect * irect / effrect_;
        const ScalarT pinv   = kdc_ * effinv_ * uinv * iinv;
        const ScalarT vsq1   = vtr1 * vtr1 + vti1 * vti1;
        const ScalarT vtt1   = std::sqrt(vsq1 * vsq1 + static_cast<RealT>(1.0e-8));
        const ScalarT vt1    = std::sqrt(vtt1);
        const ScalarT uq1    = Kpq_ * eq1 + xq1;
        const ScalarT vsq2   = vtr2 * vtr2 + vti2 * vti2;
        const ScalarT vtt2   = std::sqrt(vsq2 * vsq2 + static_cast<RealT>(1.0e-8));
        const ScalarT vt2    = std::sqrt(vtt2);
        const ScalarT uq2    = Kpq_ * eq2 + xq2;

        f[UCAP]   = -ucap_dot + wc_ * (irect - iinv);
        f[ILINE]  = -iline_dot + wl_ * (urect - rline_ * iline - uinv);
        f[XDCV]   = -xdcv_dot + c_on_ * Math::antiwindup(xdcv, kiv_dc_ * (udref - ucap), ilo_, ihi_);
        f[XDCI]   = -xdci_dot + l_on_ * Math::antiwindup(xdci, kic_dc_ * (iline - idcref), ulo_, uhi_);
        f[VM1]    = -vm1_dot + (ec1 - vm1) / Tr_;
        f[VM2]    = -vm2_dot + (ec2 - vm2) / Tr_;
        f[XV1]    = -xv1_dot + awmoving(xv1, kiref_ * uref1, qmin1, qmax1);
        f[XV2]    = -xv2_dot + awmoving(xv2, kiref_ * uref2, qmin2, qmax2);
        f[PM1]    = -pm1_dot + (p1 - pm1) / Tp_;
        f[PM2]    = -pm2_dot + (p2 - pm2) / Tp_;
        f[XQ1]    = -xq1_dot + awmoving(xq1, Kiq_ * eq1, qmin1, qmax1);
        f[XQ2]    = -xq2_dot + awmoving(xq2, Kiq_ * eq2, qmin2, qmax2);
        f[QM1]    = -qm1_dot + (q1 - qm1) / Tq_;
        f[QM2]    = -qm2_dot + (q2 - qm2) / Tq_;
        f[PRATE]  = -prate_dot + rp_on_ * Math::clamp((pacref - prate) / tdly_, dPmin_, dPmax_);
        f[QRATE1] = -qrate1_dot + rq_on_ * (Math::clamp((uq1 - qrate1) / tdly_, dQmin_, dQmax_) - rq0_);
        f[QRATE2] = -qrate2_dot + rq_on_ * (Math::clamp((uq2 - qrate2) / tdly_, dQmin_, dQmax_) - rq0_);
        f[VTR1]   = -vtr1_dot + (vr1 - vtr1) / tvolt_;
        f[VTR2]   = -vtr2_dot + (vr2 - vtr2) / tvolt_;
        f[VTI1]   = -vti1_dot + (vi1 - vti1) / tvolt_;
        f[VTI2]   = -vti2_dot + (vi2 - vti2) / tvolt_;
        f[PCAP]   = -pcap + vp_on_ * Math::min(slope1_ * vlo + (slope2_ - slope1_) * Math::ramp(vlo - V1_) + (slope3_ - slope2_) * Math::ramp(vlo - V2_) + (slope4_ - slope3_) * Math::ramp(vlo - V3_) - slope4_ * Math::ramp(vlo - V4_) - slope5_ * (Math::ramp(vlo - V5_) - Math::ramp(vlo - V6_)), Pmax_) + (ONE<RealT> - vp_on_) * Pmax_;
        f[PDCREF] = -pdcref + Math::clamp(rp_on_ * prate + (ONE<RealT> - rp_on_) * pacref, static_cast<ScalarT>(Pmin_), pcap) / effinv_;
        f[BDC]    = -bdc + l_on_ * (kpc_dc_ * iline + xdci) + (ONE<RealT> - l_on_) * udref;
        f[PTR]    = -ptr + Math::min(pdcref, bdc * bdc / (static_cast<RealT>(4.0) * adiv_));
        f[IDCREF] = -idcref + on * Math::clamp(TWO<RealT> * ptr / (bdc + root), ilo_, ihi_);
        f[UINV]   = -uinv + l_on_ * Math::clamp(kpc_dc_ * (iline - idcref) + xdci, ulo_, uhi_) + (ONE<RealT> - l_on_) * (udref - rline_ * idcref);
        f[IINV]   = -iinv + l_on_ * iline + (ONE<RealT> - l_on_) * idcref;
        f[URECT]  = -urect + c_on_ * ucap + (ONE<RealT> - c_on_) * udref;
        f[IRECT]  = -irect + c_on_ * Math::clamp(kpv_dc_ * (udref - ucap) + xdcv, ilo_, ihi_) + (ONE<RealT> - c_on_) * iinv;
        f[P1]     = -p1 + on * (rect1_ * prect + (ONE<RealT> - rect1_) * pinv);
        f[Q1]     = -q1 + on1 * qcmd1;
        f[IP1]    = -ip1 + std::sqrt(pm1 * pm1 + static_cast<RealT>(1.0e-12)) / vt1;
        f[ICIR1]  = -icir1 + sqrtramp((Imax_ - ip1) * (Imax_ + ip1));
        f[UREF1]  = -uref1 + v_on_ * Math::deadband2(vqref1 - vm1 - Kc_ * qm1, -dbd1_, dbd1_) + (pf1_on_ * pm1 + kq1_) * vqref1;
        f[EQ1]    = -eq1 + Math::deadband2(qsel1 - qm1, -dbd2_, dbd2_);
        f[QMAX1]  = -qmax1 + vt1 * Math::min(d_on_ * (iqmax3_ + kqmax2_ * Math::ramp(ip1 - Ipmax3_) + (kqmax1_ - kqmax2_) * Math::ramp(ip1 - Ipmax2_) - kqmax1_ * Math::ramp(ip1 - Ipmax1_)) + (ONE<RealT> - d_on_) * Imax_, icir1);
        f[QMIN1]  = -qmin1 + vt1 * Math::max(d_on_ * (iqmin3_ + kqmin2_ * Math::ramp(ip1 - Ipmin3_) + (kqmin1_ - kqmin2_) * Math::ramp(ip1 - Ipmin2_) - kqmin1_ * Math::ramp(ip1 - Ipmin1_)) + (ONE<RealT> - d_on_) * (-Imax_), -icir1);
        f[QSEL1]  = -qsel1 + Math::clamp(kref_ * uref1 + xv1, qmin1, qmax1);
        f[QCMD1]  = -qcmd1 + Math::clamp(rq_on_ * qrate1 + (ONE<RealT> - rq_on_) * uq1, qmin1, qmax1);
        f[P2]     = -p2 + on * ((ONE<RealT> - rect1_) * prect + rect1_ * pinv);
        f[Q2]     = -q2 + on2 * qcmd2;
        f[IP2]    = -ip2 + std::sqrt(pm2 * pm2 + static_cast<RealT>(1.0e-12)) / vt2;
        f[ICIR2]  = -icir2 + sqrtramp((Imax_ - ip2) * (Imax_ + ip2));
        f[UREF2]  = -uref2 + v_on_ * Math::deadband2(vqref2 - vm2 - Kc_ * qm2, -dbd1_, dbd1_) + (pf2_on_ * pm2 + kq2_) * vqref2;
        f[EQ2]    = -eq2 + Math::deadband2(qsel2 - qm2, -dbd2_, dbd2_);
        f[QMAX2]  = -qmax2 + vt2 * Math::min(d_on_ * (iqmax3_ + kqmax2_ * Math::ramp(ip2 - Ipmax3_) + (kqmax1_ - kqmax2_) * Math::ramp(ip2 - Ipmax2_) - kqmax1_ * Math::ramp(ip2 - Ipmax1_)) + (ONE<RealT> - d_on_) * Imax_, icir2);
        f[QMIN2]  = -qmin2 + vt2 * Math::max(d_on_ * (iqmin3_ + kqmin2_ * Math::ramp(ip2 - Ipmin3_) + (kqmin1_ - kqmin2_) * Math::ramp(ip2 - Ipmin2_) - kqmin1_ * Math::ramp(ip2 - Ipmin1_)) + (ONE<RealT> - d_on_) * (-Imax_), -icir2);
        f[QSEL2]  = -qsel2 + Math::clamp(kref_ * uref2 + xv2, qmin2, qmax2);
        f[QCMD2]  = -qcmd2 + Math::clamp(rq_on_ * qrate2 + (ONE<RealT> - rq_on_) * uq2, qmin2, qmax2);
        f[Y_IR1]  = -this->toComponentBase(ir1) + (p1 * vtr1 + q1 * vti1) / vtt1;
        f[Y_II1]  = -this->toComponentBase(ii1) + (p1 * vti1 - q1 * vtr1) / vtt1;
        f[Y_IR2]  = -this->toComponentBase(ir2) + (p2 * vtr2 + q2 * vti2) / vtt2;
        f[Y_II2]  = -this->toComponentBase(ii2) + (p2 * vti2 - q2 * vtr2) / vtt2;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Vhvdc2<scalar_type, index_type>::evaluateCouplingResidual(
          const ScalarT* y,
          const ScalarT*,
          const ScalarT*,
          ScalarT* h)
      {
        h[H_IR1] = in_service_ ? y[Y_IR1] : ScalarT{0};
        h[H_II1] = in_service_ ? y[Y_II1] : ScalarT{0};
        h[H_IR2] = in_service_ ? y[Y_IR2] : ScalarT{0};
        h[H_II2] = in_service_ ? y[Y_II2] : ScalarT{0};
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
      __attribute__((always_inline)) inline scalar_type Vhvdc2<scalar_type, index_type>::awmoving(ScalarT x, ScalarT f, ScalarT lower, ScalarT upper)
      {
        const ScalarT above  = Math::above(x - lower, ZERO<RealT>);
        const ScalarT below  = Math::below(x - upper, ZERO<RealT>);
        const ScalarT rising = Math::sigmoid(f);
        return (above * below + (ONE<RealT> - below) * (ONE<RealT> - rising) + (ONE<RealT> - above) * rising) * f;
      }

      /**
       * @brief Look up a blocking voltage at the initial DC power
       *
       * Used only by initialize(). The table ends before the first decreasing power and is constant beyond its end points.
       *
       * @param[in] power Initial DC power at the rectifier on the DC base.
       * @param[in] v1 Voltage at Pb1.
       * @param[in] v2 Voltage at Pb2.
       * @param[in] v3 Voltage at Pb3.
       * @param[in] v4 Voltage at Pb4.
       * @return Blocking voltage.
       */
      template <typename scalar_type, typename index_type>
      typename Vhvdc2<scalar_type, index_type>::RealT Vhvdc2<scalar_type, index_type>::blockingVoltage(RealT power, RealT v1, RealT v2, RealT v3, RealT v4) const
      {
        const std::array<RealT, 4> powers{Pb1_, Pb2_, Pb3_, Pb4_};
        const std::array<RealT, 4> voltages{v1, v2, v3, v4};

        RealT voltage = v1;
        for (size_t k = 1; k < powers.size() && powers[k] >= powers[k - 1]; ++k)
        {
          if (power >= powers[k])
          {
            voltage = voltages[k];
          }
          else if (power > powers[k - 1])
          {
            voltage = voltages[k - 1] + (voltages[k] - voltages[k - 1]) * (power - powers[k - 1]) / (powers[k] - powers[k - 1]);
          }
        }
        return voltage;
      }

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. The operating point supplies the required values.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Vhvdc2<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Vhvdc2");
        in_service_ = initial_values.readBool(InitialValue::in_service).value_or(true);
        const Model::ParameterReader reader(data, "Vhvdc2");

        ir1_    = in_service_ ? initial_values.requireReal(InitialValue::ir1) : ZERO<RealT>;
        ii1_    = in_service_ ? initial_values.requireReal(InitialValue::ii1) : ZERO<RealT>;
        ir2_    = in_service_ ? initial_values.requireReal(InitialValue::ir2) : ZERO<RealT>;
        ii2_    = in_service_ ? initial_values.requireReal(InitialValue::ii2) : ZERO<RealT>;
        udc_    = initial_values.requireReal(InitialValue::udc);
        idc_    = initial_values.requireReal(InitialValue::idc);
        pref_   = initial_values.readReal(InitialValue::pref).value_or(pref_);
        udcref_ = initial_values.readReal(InitialValue::udcref).value_or(udcref_);
        vqref1_ = initial_values.readReal(InitialValue::vqref1).value_or(vqref1_);
        vqref2_ = initial_values.readReal(InitialValue::vqref2).value_or(vqref2_);

        ACMVABase_ = reader.readReal(Params::ACMVABase).value_or(ACMVABase_);
        DCMWRate_  = reader.readReal(Params::DCMWRate).value_or(DCMWRate_);
        Rdc_       = reader.readNonNegative(Params::Rdc).value_or(Rdc_);
        L_         = reader.readNonNegative(Params::L).value_or(L_);
        C_         = reader.readNonNegative(Params::C).value_or(C_);
        Kii_       = reader.readNonNegative(Params::Kii).value_or(Kii_);
        Kpi_       = reader.readNonNegative(Params::Kpi).value_or(Kpi_);
        Idmax_     = reader.readReal(Params::Idmax).value_or(Idmax_);
        Idmin_     = reader.readReal(Params::Idmin).value_or(Idmin_);
        Kiu_       = reader.readNonNegative(Params::Kiu).value_or(Kiu_);
        Kpu_       = reader.readNonNegative(Params::Kpu).value_or(Kpu_);
        Udmax_     = reader.readReal(Params::Udmax).value_or(Udmax_);
        Udmin_     = reader.readReal(Params::Udmin).value_or(Udmin_);
        dPmax_     = reader.readNonNegative(Params::dPmax).value_or(dPmax_);
        dPmin_     = reader.readReal(Params::dPmin).value_or(dPmin_);
        Pmin_      = reader.readReal(Params::Pmin).value_or(Pmin_);
        VPFlag_    = reader.readBool(Params::VPFlag).value_or(VPFlag_);
        Pmax_      = reader.readReal(Params::Pmax).value_or(Pmax_);
        P1_        = reader.readNonNegative(Params::P1).value_or(P1_);
        P2_        = reader.readNonNegative(Params::P2).value_or(P2_);
        P3_        = reader.readNonNegative(Params::P3).value_or(P3_);
        P4_        = reader.readNonNegative(Params::P4).value_or(P4_);
        V1_        = reader.readReal(Params::V1).value_or(V1_);
        V2_        = reader.readReal(Params::V2).value_or(V2_);
        V3_        = reader.readReal(Params::V3).value_or(V3_);
        V4_        = reader.readReal(Params::V4).value_or(V4_);
        V5_        = reader.readReal(Params::V5).value_or(V5_);
        V6_        = reader.readReal(Params::V6).value_or(V6_);
        Tq_        = reader.readNonNegative(Params::Tq).value_or(Tq_);
        Tr_        = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Tp_        = reader.readNonNegative(Params::Tp).value_or(Tp_);
        Kc_        = reader.readNonNegative(Params::Kc).value_or(Kc_);
        dbd1_      = reader.readNonNegative(Params::dbd1).value_or(dbd1_);
        Kpv_       = reader.readNonNegative(Params::Kpv).value_or(Kpv_);
        Kiv_       = reader.readNonNegative(Params::Kiv).value_or(Kiv_);
        RefFlag_   = reader.readInteger(Params::RefFlag).value_or(RefFlag_);
        dbd2_      = reader.readNonNegative(Params::dbd2).value_or(dbd2_);
        Kpq_       = reader.readNonNegative(Params::Kpq).value_or(Kpq_);
        Kiq_       = reader.readNonNegative(Params::Kiq).value_or(Kiq_);
        dQmax_     = reader.readNonNegative(Params::dQmax).value_or(dQmax_);
        dQmin_     = reader.readReal(Params::dQmin).value_or(dQmin_);
        DFlag_     = reader.readBool(Params::DFlag).value_or(DFlag_);
        Imax_      = reader.readReal(Params::Imax).value_or(Imax_);
        Ipmax1_    = reader.readNonNegative(Params::Ipmax1).value_or(Ipmax1_);
        Ipmax2_    = reader.readNonNegative(Params::Ipmax2).value_or(Ipmax2_);
        Ipmax3_    = reader.readNonNegative(Params::Ipmax3).value_or(Ipmax3_);
        Iqmax2_    = reader.readReal(Params::Iqmax2).value_or(Iqmax2_);
        Iqmax3_    = reader.readReal(Params::Iqmax3).value_or(Iqmax3_);
        Ipmin1_    = reader.readNonNegative(Params::Ipmin1).value_or(Ipmin1_);
        Ipmin2_    = reader.readNonNegative(Params::Ipmin2).value_or(Ipmin2_);
        Ipmin3_    = reader.readNonNegative(Params::Ipmin3).value_or(Ipmin3_);
        Iqmin2_    = reader.readReal(Params::Iqmin2).value_or(Iqmin2_);
        Iqmin3_    = reader.readReal(Params::Iqmin3).value_or(Iqmin3_);
        Pb1_       = reader.readNonNegative(Params::Pb1).value_or(Pb1_);
        Pb2_       = reader.readNonNegative(Params::Pb2).value_or(Pb2_);
        Pb3_       = reader.readNonNegative(Params::Pb3).value_or(Pb3_);
        Pb4_       = reader.readNonNegative(Params::Pb4).value_or(Pb4_);
        Vbf1_      = reader.readNonNegative(Params::Vbf1).value_or(Vbf1_);
        Vbf2_      = reader.readNonNegative(Params::Vbf2).value_or(Vbf2_);
        Vbf3_      = reader.readNonNegative(Params::Vbf3).value_or(Vbf3_);
        Vbf4_      = reader.readNonNegative(Params::Vbf4).value_or(Vbf4_);
        Vbt1_      = reader.readNonNegative(Params::Vbt1).value_or(Vbt1_);
        Vbt2_      = reader.readNonNegative(Params::Vbt2).value_or(Vbt2_);
        Vbt3_      = reader.readNonNegative(Params::Vbt3).value_or(Vbt3_);
        Vbt4_      = reader.readNonNegative(Params::Vbt4).value_or(Vbt4_);
        Vunblk_    = reader.readNonNegative(Params::Vunblk).value_or(Vunblk_);
        plldelay_  = reader.readNonNegative(Params::plldelay).value_or(plldelay_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Vhvdc2<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::p1, [this]
                      { return w_.getData()[VR1] * y_.getData()[Y_IR1] + w_.getData()[VI1] * y_.getData()[Y_II1]; });
        monitor_->set(Variable::q1, [this]
                      { return w_.getData()[VI1] * y_.getData()[Y_IR1] - w_.getData()[VR1] * y_.getData()[Y_II1]; });
        monitor_->set(Variable::p2, [this]
                      { return w_.getData()[VR2] * y_.getData()[Y_IR2] + w_.getData()[VI2] * y_.getData()[Y_II2]; });
        monitor_->set(Variable::q2, [this]
                      { return w_.getData()[VI2] * y_.getData()[Y_IR2] - w_.getData()[VR2] * y_.getData()[Y_II2]; });
        monitor_->set(Variable::udcrect, [this]
                      { return y_.getData()[URECT] * udc_; });
        monitor_->set(Variable::udcinv, [this]
                      { return y_.getData()[UINV] * udc_; });
        monitor_->set(Variable::idcrect, [this]
                      { return y_.getData()[IRECT] * ibase_; });
        monitor_->set(Variable::idcinv, [this]
                      { return y_.getData()[IINV] * ibase_; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Vhvdc2<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<VHVDC2_MANIFEST>({&Tq_, &Tr_, &Tp_});

        this->setComponentBase(ACMVABase_ * static_cast<RealT>(1.0e6));

        ibase_ = DCMWRate_ / udc_;
        if (L_ >= static_cast<RealT>(5.0))
        {
          l_on_ = ONE<RealT>;
        }
        if (L_ >= static_cast<RealT>(5.0) && C_ >= static_cast<RealT>(5.0))
        {
          c_on_ = ONE<RealT>;
        }
        rline_ = Rdc_ * ibase_ / udc_;
        if (l_on_ > ZERO<RealT>)
        {
          wl_ = static_cast<RealT>(1.0e3) * udc_ / (L_ * ibase_);
        }
        if (c_on_ > ZERO<RealT>)
        {
          wc_ = static_cast<RealT>(1.0e6) * ibase_ / (C_ * udc_);
        }
        kiv_dc_ = Kii_ * udc_ / ibase_;
        kpv_dc_ = Kpi_ * udc_ / ibase_;
        kic_dc_ = Kiu_ * ibase_ / udc_;
        kpc_dc_ = Kpu_ * ibase_ / udc_;
        ilo_    = Idmin_ / ibase_;
        ihi_    = Idmax_ / ibase_;
        ulo_    = Udmin_ / udc_;
        uhi_    = Udmax_ / udc_;
        adc_    = l_on_ * kpc_dc_ + (ONE<RealT> - l_on_) * rline_;
        adiv_   = std::max(adc_, static_cast<RealT>(1.0e-3));
        kdc_    = DCMWRate_ / ACMVABase_;
        tvolt_  = TIME_CONSTANT_MINIMUM<RealT>;
        tdly_   = static_cast<RealT>(0.01);
        if (dPmax_ != ZERO<RealT> || dPmin_ != ZERO<RealT>)
        {
          rp_on_ = ONE<RealT>;
        }
        if (dQmax_ != ZERO<RealT> || dQmin_ != ZERO<RealT>)
        {
          rq_on_ = ONE<RealT>;
        }
        if (rq_on_ > ZERO<RealT> && dQmin_ < ZERO<RealT> && dQmax_ > ZERO<RealT>)
        {
          rq0_ = Math::clamp(ZERO<RealT>, dQmin_, dQmax_);
        }
        iqmax1_ = std::sqrt(std::max(Imax_ * Imax_ - Ipmax1_ * Ipmax1_, ZERO<RealT>));
        iqmax2_ = std::min(Iqmax2_, std::sqrt(std::max(Imax_ * Imax_ - Ipmax2_ * Ipmax2_, ZERO<RealT>)));
        iqmax3_ = std::min(Iqmax3_, std::sqrt(std::max(Imax_ * Imax_ - Ipmax3_ * Ipmax3_, ZERO<RealT>)));
        iqmin1_ = -std::sqrt(std::max(Imax_ * Imax_ - Ipmin1_ * Ipmin1_, ZERO<RealT>));
        iqmin2_ = std::max(Iqmin2_, -std::sqrt(std::max(Imax_ * Imax_ - Ipmin2_ * Ipmin2_, ZERO<RealT>)));
        iqmin3_ = std::max(Iqmin3_, -std::sqrt(std::max(Imax_ * Imax_ - Ipmin3_ * Ipmin3_, ZERO<RealT>)));
        kqmax1_ = (iqmax1_ - iqmax2_) / (Ipmax1_ - Ipmax2_);
        kqmax2_ = (iqmax2_ - iqmax3_) / (Ipmax2_ - Ipmax3_);
        kqmin1_ = (iqmin1_ - iqmin2_) / (Ipmin1_ - Ipmin2_);
        kqmin2_ = (iqmin2_ - iqmin3_) / (Ipmin2_ - Ipmin3_);
        slope1_ = P1_ / V1_;
        slope2_ = (P2_ - P1_) / (V2_ - V1_);
        slope3_ = (P3_ - P2_) / (V3_ - V2_);
        slope4_ = (P4_ - P3_) / (V4_ - V3_);
        slope5_ = P4_ / (V6_ - V5_);
        if (RefFlag_ == 1)
        {
          v_on_ = ONE<RealT>;
        }
        kref_  = v_on_ * Kpv_ + ONE<RealT> - v_on_;
        kiref_ = v_on_ * Kiv_;
        if (DFlag_)
        {
          d_on_ = ONE<RealT>;
        }
        if (VPFlag_)
        {
          vp_on_ = ONE<RealT>;
        }
      }

    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
