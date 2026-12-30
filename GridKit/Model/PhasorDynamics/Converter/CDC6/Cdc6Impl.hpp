/**
 * @file Cdc6Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the CDC6 converter model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/CDC6/Cdc6.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/CDC6/Cdc6Data.hpp>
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
       * @brief Construct a CDC6 converter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Cdc6<scalar_type, index_type>::Cdc6(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Cdc6InternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Cdc6ExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Cdc6CouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Cdc6<scalar_type, index_type>::~Cdc6() = default;

      /**
       * @brief Allocate the model vectors
       */
      template <typename scalar_type, typename index_type>
      int Cdc6<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        return 0;
      }

      /**
       * @brief Validate the CDC6 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Cdc6<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Cdc6");

        bus_ports_.verify(checks, this->parent_);

        checks.check(ControlMode_ == POWER_CONTROL || ControlMode_ == CURRENT_CONTROL, "ControlMode must be 1 or 2");
        checks.check(udc_ > ZERO<RealT> && idc_ > ZERO<RealT>, "Initial udc and idc must be positive");
        checks.check(Nrect_ > 0 && Ninv_ > 0, "Nrect and Ninv must be positive");
        checks.check(Xcr_ > ZERO<RealT> && Dbaser_ > ZERO<RealT> && Dbasei_ > ZERO<RealT> && Tapr_ > ZERO<RealT> && Tapi_ > ZERO<RealT>, "Xcr, Dbaser, Dbasei, Tapr, and Tapi must be positive");
        checks.check(Xci_ >= ZERO<RealT> && Rcr_ >= ZERO<RealT> && Rci_ >= ZERO<RealT> && Vdioder_ >= ZERO<RealT> && Vdiodei_ >= ZERO<RealT>, "Xci, Rcr, Rci, Vdioder, and Vdiodei must be non-negative");
        checks.check(Rdc_ >= ZERO<RealT> && Rcomp_ >= ZERO<RealT>, "Rdc and Rcomp must be non-negative");
        checks.check(ZERO<RealT> <= VCMODE_ && VCMODE_ < udc_, "VCMODE must be non-negative and less than the initial udc");
        checks.check(ZERO<RealT> <= AlphaMin_ && AlphaMin_ < RIGHT_ANGLE && ZERO<RealT> <= GammaMin_ && GammaMin_ < RIGHT_ANGLE, "AlphaMin and GammaMin must be non-negative and less than 90");
        checks.check(Imarg_ >= ZERO<RealT> && Rsvolt_ >= ZERO<RealT> && Rscur_ >= ZERO<RealT> && Vramp_ >= ZERO<RealT> && Cramp_ >= ZERO<RealT> && C0_ >= ZERO<RealT>, "Imarg, Rsvolt, Rscur, Vramp, Cramp, and C0 must be non-negative");
        checks.check(ZERO<RealT> <= V1_ && V1_ < V2_ && V2_ < V3_, "V1 to V3 must be non-negative and increase");
        checks.check(ZERO<RealT> <= C1_ && C1_ <= C2_ && C2_ <= C3_, "C1 to C3 must be non-negative and not decrease");
        checks.check(ZERO<RealT> <= Vblock_ && Vblock_ <= Vunbl_ && ZERO<RealT> <= Vdeblk_ && Vdeblk_ <= Vunbl_ && Vunbl_ < ONE<RealT>, "Vblock and Vdeblk must be non-negative and not exceed Vunbl, which must be less than 1");
        checks.check(ZERO<RealT> <= Vinblk_ && Vinblk_ <= Vunby_ && ZERO<RealT> <= Vacbyp_ && Vacbyp_ <= Vunby_ && Vunby_ < ONE<RealT>, "Vinblk and Vacbyp must be non-negative and not exceed Vunby, which must be less than 1");
        checks.check(ZERO<RealT> <= Vbypas_ && Vbypas_ < ONE<RealT>, "Vbypas must be non-negative and less than 1");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Cdc6<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Cdc6: cannot initialize with invalid configuration\n";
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
        w[PAUX]   = ScalarT{paux_};
        w[UDCREF] = ScalarT{udcref_};
        w_.setDataUpdated();

        y[UMI]  = ONE<RealT> - rdc_;
        y[UMR]  = ONE<RealT>;
        y[ZI]   = RAMP_MAX;
        y[ZV]   = RAMP_MAX;
        y[IDC]  = ONE<RealT>;
        y[UL]   = ONE<RealT>;
        y[UR]   = ONE<RealT>;
        y[S1]   = ZERO<RealT>;
        y[S2]   = ZERO<RealT>;
        y[S3]   = ZERO<RealT>;
        y[S4]   = ZERO<RealT>;
        y[S5]   = ZERO<RealT>;
        y[S6]   = ZERO<RealT>;
        y[X1]   = ZERO<RealT>;
        y[X2]   = ZERO<RealT>;
        y[X3]   = ZERO<RealT>;
        y[X4]   = ZERO<RealT>;
        y[X5]   = ZERO<RealT>;
        y[X6]   = ZERO<RealT>;
        y[X7]   = ZERO<RealT>;
        y[X8]   = ZERO<RealT>;
        y[X9]   = ZERO<RealT>;
        y[ISET] = ONE<RealT>;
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
      int Cdc6<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[UMI] = in_service_;
        tag_[UMR] = in_service_;
        tag_[ZI]  = in_service_;
        tag_[ZV]  = in_service_;
        tag_[IDC] = in_service_;
        tag_[UL]  = in_service_;
        tag_[UR]  = in_service_;
        tag_[S1]  = in_service_;
        tag_[S2]  = in_service_;
        tag_[S3]  = in_service_;
        tag_[S4]  = in_service_;
        tag_[S5]  = in_service_;
        tag_[S6]  = in_service_;
        tag_[X1]  = in_service_;
        tag_[X2]  = in_service_;
        tag_[X3]  = in_service_;
        tag_[X4]  = in_service_;
        tag_[X5]  = in_service_;
        tag_[X6]  = in_service_;
        tag_[X7]  = in_service_;
        tag_[X8]  = in_service_;
        tag_[X9]  = in_service_;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Cdc6<scalar_type, index_type>::setIndices()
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
      void Cdc6<scalar_type, index_type>::gather()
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
      void Cdc6<scalar_type, index_type>::scatter()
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
      int Cdc6<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Cdc6<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Cdc6<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT umi  = y[UMI];
        const ScalarT umr  = y[UMR];
        const ScalarT zi   = y[ZI];
        const ScalarT zv   = y[ZV];
        const ScalarT idc  = y[IDC];
        const ScalarT ul   = y[UL];
        const ScalarT ur   = y[UR];
        const ScalarT s1   = y[S1];
        const ScalarT s2   = y[S2];
        const ScalarT s3   = y[S3];
        const ScalarT s4   = y[S4];
        const ScalarT s5   = y[S5];
        const ScalarT s6   = y[S6];
        const ScalarT x1   = y[X1];
        const ScalarT x2   = y[X2];
        const ScalarT x3   = y[X3];
        const ScalarT x4   = y[X4];
        const ScalarT x5   = y[X5];
        const ScalarT x6   = y[X6];
        const ScalarT x7   = y[X7];
        const ScalarT x8   = y[X8];
        const ScalarT x9   = y[X9];
        const ScalarT iset = y[ISET];

        const ScalarT umi_dot = yp[UMI];
        const ScalarT umr_dot = yp[UMR];
        const ScalarT zi_dot  = yp[ZI];
        const ScalarT zv_dot  = yp[ZV];
        const ScalarT idc_dot = yp[IDC];
        const ScalarT ul_dot  = yp[UL];
        const ScalarT ur_dot  = yp[UR];
        const ScalarT s1_dot  = yp[S1];
        const ScalarT s2_dot  = yp[S2];
        const ScalarT s3_dot  = yp[S3];
        const ScalarT s4_dot  = yp[S4];
        const ScalarT s5_dot  = yp[S5];
        const ScalarT s6_dot  = yp[S6];
        const ScalarT x1_dot  = yp[X1];
        const ScalarT x2_dot  = yp[X2];
        const ScalarT x3_dot  = yp[X3];
        const ScalarT x4_dot  = yp[X4];
        const ScalarT x5_dot  = yp[X5];
        const ScalarT x6_dot  = yp[X6];
        const ScalarT x7_dot  = yp[X7];
        const ScalarT x8_dot  = yp[X8];
        const ScalarT x9_dot  = yp[X9];

        const ScalarT pref   = this->toComponentBase(w[PREF]);
        const ScalarT paux   = this->toComponentBase(w[PAUX]);
        const ScalarT udcref = w[UDCREF];
        const ScalarT vr1    = w[VR1];
        const ScalarT vi1    = w[VI1];
        const ScalarT vr2    = w[VR2];
        const ScalarT vi2    = w[VI2];

        const ScalarT ec1 = terminalVoltage(vr1, vi1);
        const ScalarT ec2 = terminalVoltage(vr2, vi2);
        const ScalarT sk  = blocking(y);
        const ScalarT sb  = bypassing(y);

        const ScalarT uref = udcref / udc_;
        const ScalarT upow = (ONE<RealT> - s5) * Math::max(s_p_ * umr + (ONE<RealT> - s_p_) * umi, ucm_) + s5 * ucm_;
        const ScalarT udiv = s_i_ * Math::max(uref, UMIN) + (ONE<RealT> - s_i_) * upow;
        const ScalarT iord = Math::max((pref + paux) * (ONE<RealT> / udiv), i0_);
        const ScalarT ulo  = Math::min(umi, umr);
        const ScalarT ilim = i1_ + Math::linseg(ulo, u1_, u2_, i2_ - i1_) + Math::linseg(ulo, u2_, u3_, i3_ - i2_);

        const ScalarT ux = ki_ * cos_gamma_ * ec2 + udi_ + (ri_ - TWO<RealT> * xi_ + rdc_) * iset;
        const ScalarT us = uref + (rdc_ - rcomp_) * iset;
        const ScalarT uv = Math::min(ux, us);
        const ScalarT u0 = kr_ * cos_alpha_ * ec1 - udr_;

        const ScalarT iz = (u0 - udi_) / (rr_ + ri_ + rdc_);
        const ScalarT ui = ur - rdc_ * idc;
        const ScalarT un = Math::min(uv, u0 - rr_ * idc) - rdc_ * idc;

        const ScalarT pk1 = m_k1_ * dip(ec1, Vblock_);
        const ScalarT pk2 = m_k2_ * dip(ec1, Vdeblk_);
        const ScalarT pkr = m_kr_ * dip(ec1, Vunbl_);
        const ScalarT pk3 = m_k3_ * dip(ec2, Vinblk_);
        const ScalarT pb1 = m_b1_ * Math::sigmoid((Vbypas_ - un) / (ONE<RealT> - Vbypas_));
        const ScalarT pb2 = m_b2_ * dip(ec2, Vacbyp_);
        const ScalarT pbr = m_br_ * dip(ec2, Vunby_);
        const ScalarT pc  = (ONE<RealT> - s_i_) * Math::sigmoid((ucm_ - umi) / (ONE<RealT> - ucm_));

        const ScalarT h1 = Math::sigmoid(s1 - QUARTER<RealT>);
        const ScalarT h2 = Math::sigmoid(s2 - QUARTER<RealT>);
        const ScalarT h3 = Math::sigmoid(s3 - QUARTER<RealT>);
        const ScalarT h4 = Math::sigmoid(s4 - QUARTER<RealT>);
        const ScalarT h5 = Math::sigmoid(s5 - QUARTER<RealT>);
        const ScalarT h6 = Math::sigmoid(s6 - QUARTER<RealT>);
        const ScalarT a8 = Math::sigmoid(x8 - ONE<RealT>);
        const ScalarT gi = Math::sigmoid(sk - QUARTER<RealT>);
        const ScalarT gv = ONE<RealT> - (ONE<RealT> - gi) * (ONE<RealT> - Math::sigmoid(sb - QUARTER<RealT>));

        f[UMI]  = -umi_dot + (ui - umi) / Tmeasv_;
        f[UMR]  = -umr_dot + (ur - umr) / Tvrdc_;
        f[ZI]   = -zi_dot + restartRate(zi, gi, ri_rs_);
        f[ZV]   = -zv_dot + restartRate(zv, gv, rv_rs_);
        f[IDC]  = -idc_dot + ((ONE<RealT> - sk) * Math::max(Math::min(iset, (u0 - ul) / rr_), Math::ramp(Math::min(iset - delta_, iz))) - idc) / TIME_CONSTANT_MINIMUM<RealT>;
        f[UL]   = -ul_dot + ((ONE<RealT> - sb) * Math::min(uv, urs_ + zv * us) + sb * rdc_ * iset - ul) / TIME_CONSTANT_MINIMUM<RealT>;
        f[UR]   = -ur_dot + ((ONE<RealT> - sk) * Math::min(ul, u0 - rr_ * idc) - ur) / TIME_CONSTANT_MINIMUM<RealT>;
        f[S1]   = -s1_dot + Math::latch(s1, pk1, (ONE<RealT> - pkr) * Math::sigmoid(x1 - ONE<RealT>)) / LATCH_TIME<RealT>;
        f[S2]   = -s2_dot + Math::latch(s2, Math::sigmoid(x2 - ONE<RealT>), Math::sigmoid(x3 - ONE<RealT>)) / LATCH_TIME<RealT>;
        f[S3]   = -s3_dot + Math::latch(s3, (ONE<RealT> - sk) * pb1, (ONE<RealT> - pbr) * Math::sigmoid(x4 - ONE<RealT>)) / LATCH_TIME<RealT>;
        f[S4]   = -s4_dot + Math::latch(s4, Math::sigmoid(x5 - ONE<RealT>), Math::sigmoid(x6 - ONE<RealT>)) / LATCH_TIME<RealT>;
        f[S5]   = -s5_dot + Math::latch(s5, pc, (ONE<RealT> - pc) * Math::sigmoid(x7 - ONE<RealT>)) / LATCH_TIME<RealT>;
        f[S6]   = -s6_dot + Math::latch(s6, (ONE<RealT> - s1) * (ONE<RealT> - s2) * pk3, Math::sigmoid(x9 - ONE<RealT>)) / LATCH_TIME<RealT>;
        f[X1]   = -x1_dot + timerRate(x1, h1, Tblock_);
        f[X2]   = -x2_dot + timerRate(x2, pk2 * (ONE<RealT> - s1), Tdeblk_);
        f[X3]   = -x3_dot + timerRate(x3, h2 * (ONE<RealT> - pkr), Treblk_);
        f[X4]   = -x4_dot + timerRate(x4, h3, Tbypas_);
        f[X5]   = -x5_dot + timerRate(x5, pb2 * (ONE<RealT> - sk) * (ONE<RealT> - s3), Tdebyp_);
        f[X6]   = -x6_dot + timerRate(x6, h4 * (ONE<RealT> - pbr), Tinbyp_);
        f[X7]   = -x7_dot + timerRate(x7, h5, Tcmode_);
        f[X8]   = -x8_dot + timerRate(x8, h6, Tcomb_);
        f[X9]   = -x9_dot + timerRate(x9, h6 * a8 * (ONE<RealT> - pbr), Tinblk_);
        f[ISET] = -iset + Math::min(ilim, Math::min(iord, irs_ + zi * iord));

        return 0;
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Cdc6<scalar_type, index_type>::evaluateCouplingResidual(
          const ScalarT*                  y,
          [[maybe_unused]] const ScalarT* yp,
          const ScalarT*                  w,
          ScalarT*                        h)
      {
        const ScalarT vr1 = w[VR1];
        const ScalarT vi1 = w[VI1];
        const ScalarT vr2 = w[VR2];
        const ScalarT vi2 = w[VI2];
        const ScalarT ec1 = terminalVoltage(vr1, vi1);
        const ScalarT ec2 = terminalVoltage(vr2, vi2);
        const ScalarT sb  = bypassing(y);

        const ScalarT idc = y[IDC];
        const ScalarT ur  = y[UR];
        const ScalarT ui  = ur - rdc_ * idc;
        const ScalarT e1  = ONE<RealT> / (kr_ * ec1);
        const ScalarT e2  = ONE<RealT> / (ki_ * ec2);
        const ScalarT c1  = powerFactor((ur + udr_ + rr_ * idc) * e1, TWO<RealT> * xr_ * idc * e1);
        const ScalarT c2  = powerFactor((ui - udi_ - (ri_ - TWO<RealT> * xi_) * idc) * e2, TWO<RealT> * xi_ * idc * e2);
        const ScalarT s1  = std::sqrt(ONE<RealT> - c1 * c1);
        const ScalarT s2  = std::sqrt(ONE<RealT> - c2 * c2);
        const ScalarT g1  = this->toSystemBase(kr_ * idc) / ec1;
        const ScalarT g2  = this->toSystemBase((ONE<RealT> - sb) * ki_ * idc) / ec2;

        h[IR1] = -g1 * (c1 * vr1 + s1 * vi1);
        h[II1] = -g1 * (c1 * vi1 - s1 * vr1);
        h[IR2] = g2 * (c2 * vr2 - s2 * vi2);
        h[II2] = g2 * (c2 * vi2 + s2 * vr2);

        return 0;
      }

      //
      //  Private methods
      //

      /// Voltage magnitude with a floor of `VMIN`
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Cdc6<scalar_type, index_type>::terminalVoltage(ScalarT vr, ScalarT vi)
      {
        return Math::max(std::sqrt(vr * vr + vi * vi + std::numeric_limits<RealT>::min()), VMIN);
      }

      /// 1 with a voltage below the threshold
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Cdc6<scalar_type, index_type>::dip(ScalarT e, RealT threshold)
      {
        return Math::sigmoid((threshold * threshold - e * e) / (ONE<RealT> - threshold * threshold));
      }

      /// Mean cosine of the angles at both ends of a commutation
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Cdc6<scalar_type, index_type>::powerFactor(ScalarT cosine, ScalarT drop)
      {
        return HALF<RealT> * (Math::clamp(cosine, -COS_MAX, COS_MAX) + Math::clamp(cosine - drop, -COS_MAX, COS_MAX));
      }

      /// Derivative of a normalized timer that counts with `q` and returns to zero without it
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Cdc6<scalar_type, index_type>::timerRate(ScalarT x, ScalarT q, RealT duration)
      {
        return Math::antiwindup(x, q / duration - (ONE<RealT> - q) * x / TIMER_RESET_TIME<RealT>, ZERO<RealT>, TIMER_MAX);
      }

      /// Derivative of a restart ramp that returns to zero with `g`
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Cdc6<scalar_type, index_type>::restartRate(ScalarT z, ScalarT g, RealT rate)
      {
        return (ONE<RealT> - g) * Math::min(rate, (RAMP_MAX - z) / TIME_CONSTANT_MINIMUM<RealT>) - g * z / TIMER_RESET_TIME<RealT>;
      }

      /// 1 with a blocked rectifier
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Cdc6<scalar_type, index_type>::blocking(const ScalarT* y) const
      {
        return ONE<RealT> - (ONE<RealT> - y[S1]) * (ONE<RealT> - y[S2]) * (ONE<RealT> - Math::sigmoid(y[X8] - ONE<RealT>));
      }

      /// 1 with a bypassed inverter
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Cdc6<scalar_type, index_type>::bypassing(const ScalarT* y) const
      {
        return ONE<RealT> - (ONE<RealT> - y[S3]) * (ONE<RealT> - y[S4]);
      }

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. The operating point supplies the required values.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Cdc6<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Cdc6");
        const Model::ParameterReader    reader(data, "Cdc6");

        in_service_ = initial_values.readBool(InitialValue::in_service).value_or(true);
        if (in_service_)
        {
          ir1_ = initial_values.requireReal(InitialValue::ir1);
          ii1_ = initial_values.requireReal(InitialValue::ii1);
          ir2_ = initial_values.requireReal(InitialValue::ir2);
          ii2_ = initial_values.requireReal(InitialValue::ii2);
        }
        udc_    = initial_values.requireReal(InitialValue::udc);
        idc_    = initial_values.requireReal(InitialValue::idc);
        pref_   = initial_values.readReal(InitialValue::pref).value_or(pref_);
        paux_   = initial_values.readReal(InitialValue::paux).value_or(paux_);
        udcref_ = initial_values.readReal(InitialValue::udcref).value_or(udcref_);

        ControlMode_               = reader.readInteger(Params::ControlMode).value_or(ControlMode_);
        PowerSpecifiedAtRectifier_ = reader.readBool(Params::PowerSpecifiedAtRectifier).value_or(PowerSpecifiedAtRectifier_);
        VCMODE_                    = reader.readReal(Params::VCMODE).value_or(VCMODE_);
        Nrect_                     = reader.readInteger(Params::Nrect).value_or(Nrect_);
        Ninv_                      = reader.readInteger(Params::Ninv).value_or(Ninv_);
        Xcr_                       = reader.readReal(Params::Xcr).value_or(Xcr_);
        Xci_                       = reader.readReal(Params::Xci).value_or(Xci_);
        Rcr_                       = reader.readReal(Params::Rcr).value_or(Rcr_);
        Rci_                       = reader.readReal(Params::Rci).value_or(Rci_);
        Dbaser_                    = reader.readReal(Params::Dbaser).value_or(Dbaser_);
        Dbasei_                    = reader.readReal(Params::Dbasei).value_or(Dbasei_);
        Tapr_                      = reader.readReal(Params::Tapr).value_or(Tapr_);
        Tapi_                      = reader.readReal(Params::Tapi).value_or(Tapi_);
        Vdioder_                   = reader.readReal(Params::Vdioder).value_or(Vdioder_);
        Vdiodei_                   = reader.readReal(Params::Vdiodei).value_or(Vdiodei_);
        Rdc_                       = reader.readReal(Params::Rdc).value_or(Rdc_);
        Rcomp_                     = reader.readReal(Params::Rcomp).value_or(Rcomp_);
        AlphaMin_                  = reader.readReal(Params::AlphaMin).value_or(AlphaMin_);
        GammaMin_                  = reader.readReal(Params::GammaMin).value_or(GammaMin_);
        Tmeasv_                    = reader.readNonNegative(Params::Tmeasv).value_or(Tmeasv_);
        Vblock_                    = reader.readReal(Params::Vblock).value_or(Vblock_);
        Vunbl_                     = reader.readReal(Params::Vunbl).value_or(Vunbl_);
        Tblock_                    = reader.readNonNegative(Params::Tblock).value_or(Tblock_);
        Vbypas_                    = reader.readReal(Params::Vbypas).value_or(Vbypas_);
        Vunby_                     = reader.readReal(Params::Vunby).value_or(Vunby_);
        Tbypas_                    = reader.readNonNegative(Params::Tbypas).value_or(Tbypas_);
        Rsvolt_                    = reader.readReal(Params::Rsvolt).value_or(Rsvolt_);
        Rscur_                     = reader.readReal(Params::Rscur).value_or(Rscur_);
        Vramp_                     = reader.readReal(Params::Vramp).value_or(Vramp_);
        Cramp_                     = reader.readReal(Params::Cramp).value_or(Cramp_);
        C0_                        = reader.readReal(Params::C0).value_or(C0_);
        V1_                        = reader.readReal(Params::V1).value_or(V1_);
        C1_                        = reader.readReal(Params::C1).value_or(C1_);
        V2_                        = reader.readReal(Params::V2).value_or(V2_);
        C2_                        = reader.readReal(Params::C2).value_or(C2_);
        V3_                        = reader.readReal(Params::V3).value_or(V3_);
        C3_                        = reader.readReal(Params::C3).value_or(C3_);
        Tcmode_                    = reader.readNonNegative(Params::Tcmode).value_or(Tcmode_);
        Vdeblk_                    = reader.readReal(Params::Vdeblk).value_or(Vdeblk_);
        Tdeblk_                    = reader.readNonNegative(Params::Tdeblk).value_or(Tdeblk_);
        Treblk_                    = reader.readNonNegative(Params::Treblk).value_or(Treblk_);
        Vinblk_                    = reader.readReal(Params::Vinblk).value_or(Vinblk_);
        Tcomb_                     = reader.readNonNegative(Params::Tcomb).value_or(Tcomb_);
        Vacbyp_                    = reader.readReal(Params::Vacbyp).value_or(Vacbyp_);
        Tdebyp_                    = reader.readNonNegative(Params::Tdebyp).value_or(Tdebyp_);
        Tinblk_                    = reader.readNonNegative(Params::Tinblk).value_or(Tinblk_);
        Tinbyp_                    = reader.readNonNegative(Params::Tinbyp).value_or(Tinbyp_);
        Tvrdc_                     = reader.readNonNegative(Params::Tvrdc).value_or(Tvrdc_);
        Imarg_                     = reader.readReal(Params::Imarg).value_or(Imarg_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Cdc6<scalar_type, index_type>::initializeMonitor()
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
        monitor_->set(Variable::udcrect, [this]
                      { return y_.getData()[UR] * udc_; });
        monitor_->set(Variable::udcinv, [this]
                      { return (y_.getData()[UR] - rdc_ * y_.getData()[IDC]) * udc_; });
        monitor_->set(Variable::idc, [this]
                      { return y_.getData()[IDC] * idc_; });
        monitor_->set(Variable::block, [this]
                      { return blocking(y_.getData()); });
        monitor_->set(Variable::bypass, [this]
                      { return bypassing(y_.getData()); });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Cdc6<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<CDC6_MANIFEST>({&Tmeasv_, &Tvrdc_, &Tblock_, &Tdeblk_, &Treblk_, &Tbypas_, &Tdebyp_, &Tinbyp_, &Tcmode_, &Tcomb_, &Tinblk_});

        this->setComponentBase(udc_ * idc_ * static_cast<RealT>(1.0e6));

        const RealT nr = static_cast<RealT>(Nrect_);
        const RealT ni = static_cast<RealT>(Ninv_);
        const RealT pi = std::numbers::pi_v<RealT>;
        const RealT ka = static_cast<RealT>(1.0e-3);

        kr_    = THREE<RealT> * std::numbers::sqrt2_v<RealT> / (pi * udc_) * nr * Dbaser_ / Tapr_;
        ki_    = THREE<RealT> * std::numbers::sqrt2_v<RealT> / (pi * udc_) * ni * Dbasei_ / Tapi_;
        xr_    = THREE<RealT> * idc_ / (pi * udc_) * nr * Xcr_;
        xi_    = THREE<RealT> * idc_ / (pi * udc_) * ni * Xci_;
        rr_    = xr_ + TWO<RealT> * idc_ / udc_ * nr * Rcr_;
        ri_    = xi_ + TWO<RealT> * idc_ / udc_ * ni * Rci_;
        udr_   = nr * Vdioder_ / udc_;
        udi_   = ni * Vdiodei_ / udc_;
        rdc_   = idc_ / udc_ * Rdc_;
        rcomp_ = idc_ / udc_ * Rcomp_;
        ucm_   = std::max(VCMODE_ / udc_, UMIN);
        u1_    = V1_ / udc_;
        u2_    = V2_ / udc_;
        u3_    = V3_ / udc_;
        urs_   = Rsvolt_ / udc_;
        i0_    = ka * C0_ / idc_;
        i1_    = ka * C1_ / idc_;
        i2_    = ka * C2_ / idc_;
        i3_    = ka * C3_ / idc_;
        irs_   = ka * Rscur_ / idc_;
        delta_ = ka * Imarg_ / idc_;
        ri_rs_ = ONE<RealT> / TIME_CONSTANT_MINIMUM<RealT>;
        rv_rs_ = ONE<RealT> / TIME_CONSTANT_MINIMUM<RealT>;
        if (Cramp_ > ZERO<RealT>)
        {
          ri_rs_ = Cramp_;
        }
        if (Vramp_ > ZERO<RealT>)
        {
          rv_rs_ = Vramp_;
        }

        s_p_  = static_cast<RealT>(PowerSpecifiedAtRectifier_);
        s_i_  = static_cast<RealT>(ControlMode_ == CURRENT_CONTROL);
        m_k1_ = static_cast<RealT>(Vblock_ > ZERO<RealT>);
        m_k2_ = static_cast<RealT>(Vdeblk_ > ZERO<RealT>);
        m_kr_ = static_cast<RealT>(Vunbl_ > ZERO<RealT>);
        m_b1_ = static_cast<RealT>(Vbypas_ > ZERO<RealT>);
        m_b2_ = static_cast<RealT>(Vacbyp_ > ZERO<RealT>);
        m_br_ = static_cast<RealT>(Vunby_ > ZERO<RealT>);
        m_k3_ = static_cast<RealT>(Vinblk_ > ZERO<RealT>);

        cos_alpha_ = std::cos(AlphaMin_ * pi / HALF_TURN);
        cos_gamma_ = std::cos(GammaMin_ * pi / HALF_TURN);
      }
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
