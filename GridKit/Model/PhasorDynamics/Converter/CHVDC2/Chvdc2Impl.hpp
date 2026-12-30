/**
 * @file Chvdc2Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the CHVDC2 converter model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/CHVDC2/Chvdc2.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/CHVDC2/Chvdc2Data.hpp>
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
       * @brief Construct a CHVDC2 converter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Chvdc2<scalar_type, index_type>::Chvdc2(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Chvdc2InternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Chvdc2ExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Chvdc2CouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Chvdc2<scalar_type, index_type>::~Chvdc2() = default;

      /**
       * @brief Allocate the model vectors
       */
      template <typename scalar_type, typename index_type>
      int Chvdc2<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        return 0;
      }

      /**
       * @brief Validate the CHVDC2 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Chvdc2<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Chvdc2");

        bus_ports_.verify(checks, this->parent_);

        checks.check(Vrate_ > ZERO<RealT> && Irate_ > ZERO<RealT>, "Vrate and Irate must be positive");
        checks.check(Nrect_ > 0 && Ninv_ > 0, "Nrect and Ninv must be positive");
        checks.check(Dbaser_ > ZERO<RealT> && Dbasei_ > ZERO<RealT>, "Dbaser and Dbasei must be positive");
        checks.check(Tapr_ > ZERO<RealT> && Tapi_ > ZERO<RealT>, "Tapr and Tapi must be positive");
        checks.check(Xcr_ >= ZERO<RealT> && Xci_ >= ZERO<RealT> && Rcr_ >= ZERO<RealT> && Rci_ >= ZERO<RealT>, "Xcr, Xci, Rcr, and Rci must be non-negative");
        checks.check(Vdioder_ >= ZERO<RealT> && Vdiodei_ >= ZERO<RealT> && Rdc_ >= ZERO<RealT>, "Vdioder, Vdiodei, and Rdc must be non-negative");
        checks.check(Lline_ >= ZERO<RealT> && Lsmr_rec_ >= ZERO<RealT> && Lsmr_inv_ >= ZERO<RealT> && C_ >= ZERO<RealT>, "Lline, Lsmr_rec, Lsmr_inv, and C must be non-negative");
        checks.check(Lline_ + Lsmr_rec_ + Xcr_ > ZERO<RealT> && Lline_ + Lsmr_inv_ + Xci_ > ZERO<RealT>, "Both sides of the DC line must have an inductance");
        checks.check(Kir_ >= ZERO<RealT> && Kpr_ >= ZERO<RealT> && Kii_ >= ZERO<RealT> && Kpi_ >= ZERO<RealT>, "Kir, Kpr, Kii, and Kpi must be non-negative");
        checks.check(Kcos_ >= ZERO<RealT> && Kref_ >= ZERO<RealT> && Kmax_ >= ZERO<RealT> && gamma_cf_ >= ZERO<RealT>, "Kcos, Kref, Kmax, and gamma_cf must be non-negative");
        checks.check(ZERO<RealT> <= Alpha_min_r_ && Alpha_min_r_ < alpha_max_ram_ && alpha_max_ram_ <= Alpha_max_r_ && Alpha_max_r_ <= HALF_TURN, "Alpha_min_r must be non-negative and less than alpha_max_ram, which must not exceed Alpha_max_r up to 180");
        checks.check(ZERO<RealT> <= Alpha_min_i_ && Alpha_min_i_ < HALF_TURN, "Alpha_min_i must be non-negative and less than 180");
        checks.check(ZERO<RealT> <= Idc_margin_r_ && Idc_margin_r_ < Idc_margin_i_, "Idc_margin_r must be non-negative and less than Idc_margin_i");
        checks.check(minc_ < ZERO<RealT> && maxc_ > ZERO<RealT>, "minc must be negative and maxc positive");
        checks.check(rmin_ < ZERO<RealT> && rmax_ > ZERO<RealT>, "rmin must be negative and rmax positive");
        checks.check(cbeta_min_ < cosmin_i_ && cosmin_i_ < ONE<RealT>, "cosmin_i must be positive, less than 1, and allow an angle above Alpha_min_i");
        checks.check(ZERO<RealT> <= Imax1_ && Imax1_ <= Imax2_, "Imax1 must be non-negative and not exceed Imax2");
        checks.check(ZERO<RealT> <= V1_ && V1_ < V2_, "V1 must be non-negative and less than V2");
        checks.check(ZERO<RealT> <= Imin_lim_ && Imin_lim_ < Imax_lim_, "Imin_lim must be non-negative and less than Imax_lim");
        checks.check(min_err_ < ZERO<RealT> && max_err_ > ZERO<RealT>, "min_err must be negative and max_err positive");
        checks.check(ZERO<RealT> <= Vram_ && Vram_ < ONE<RealT> && ZERO<RealT> <= Vac_ucf_ && Vac_ucf_ < ONE<RealT>, "Vram and Vac_ucf must be non-negative and less than 1");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Chvdc2<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Chvdc2: cannot initialize with invalid configuration\n";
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

        w[IDCREF] = ScalarT{idcref_};
        w[IAUX]   = ScalarT{iaux_};
        w[COSREF] = ScalarT{cosref_};
        w_.setDataUpdated();

        const ScalarT ec1 = terminalVoltage(w[VR1], w[VI1]);
        const ScalarT ec2 = terminalVoltage(w[VR2], w[VI2]);
        const ScalarT i{idc_ / ibase_};
        const ScalarT ur{udc_ / Vrate_};
        const ScalarT ui = ur - rdc_ * i;

        const RealT lbase = static_cast<RealT>(1750.0) / (TWO<RealT> * std::numbers::pi_v<RealT> * freq_system_base_);
        const RealT lr    = HALF<RealT> * Lline_ + Lsmr_rec_ + lbase * static_cast<RealT>(Nrect_) * Xcr_;
        const RealT li    = HALF<RealT> * Lline_ + Lsmr_inv_ + lbase * static_cast<RealT>(Ninv_) * Xci_;
        wr_               = static_cast<RealT>(1.0e3) * Vrate_ / (ibase_ * lr);
        wi_               = static_cast<RealT>(1.0e3) * Vrate_ / (ibase_ * li);
        um_r_             = (ONE<RealT> - s_c_) * li / (lr + li);
        um_i_             = (ONE<RealT> - s_c_) * lr / (lr + li);
        vref_             = std::min({Vac_ref_, static_cast<RealT>(ec1), static_cast<RealT>(ec2)});

        const ScalarT iar{Imax_lim_ + restingGap(static_cast<RealT>(voltageError(ec1)))};
        const ScalarT iai{Imax_lim_ + restingGap(static_cast<RealT>(voltageError(ec2)))};
        const ScalarT iordr  = currentOrder(ur, iar, w[IDCREF], w[IAUX]);
        const ScalarT iordi  = currentOrder(ui, iai, w[IDCREF], w[IAUX]);
        const ScalarT xf     = Kref_ * iordi;
        const ScalarT xe     = Kmax_ * (i - iordi);
        const ScalarT alphar = std::acos((ur + udr_ + rr_ * i) / (kr_ * ec1));
        const RealT   gap    = restingGap(static_cast<RealT>(kii_ * (i + Idc_margin_i_ - iordi)));

        y[IMR]    = i;
        y[UMR]    = ur;
        y[VM1]    = ec1;
        y[IMI]    = i;
        y[UMI]    = ui;
        y[VM2]    = ec2;
        y[XR]     = alphar - kpr_ * (i + Idc_margin_r_ - iordr);
        y[ALPHAR] = alphar;
        y[XW]     = ZERO<RealT>;
        y[IAR]    = iar;
        y[XI]     = maxInverterAngle(ec2, xf, xe, w[COSREF]) + gap;
        y[ALPHAI] = std::acos((udi_ + ri_ * i - ui) / (ki_ * ec2));
        y[XF]     = xf;
        y[XE]     = xe;
        y[IAI]    = iai;
        y[IDCR]   = i;
        y[IDCI]   = i;
        y[UC]     = ur - HALF<RealT> * rdc_ * i;
        y[XA]     = ZERO<RealT>;
        y[SA]     = ZERO<RealT>;
        y[XB]     = ZERO<RealT>;
        y[SB]     = ZERO<RealT>;
        y[SF]     = ZERO<RealT>;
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
      int Chvdc2<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[IMR]    = in_service_;
        tag_[UMR]    = in_service_;
        tag_[VM1]    = in_service_;
        tag_[IMI]    = in_service_;
        tag_[UMI]    = in_service_;
        tag_[VM2]    = in_service_;
        tag_[XR]     = in_service_;
        tag_[ALPHAR] = in_service_;
        tag_[XW]     = in_service_;
        tag_[IAR]    = in_service_;
        tag_[XI]     = in_service_;
        tag_[ALPHAI] = in_service_;
        tag_[XF]     = in_service_;
        tag_[XE]     = in_service_;
        tag_[IAI]    = in_service_;
        tag_[IDCR]   = in_service_;
        tag_[IDCI]   = in_service_;
        tag_[UC]     = in_service_;
        tag_[XA]     = in_service_;
        tag_[SA]     = in_service_;
        tag_[XB]     = in_service_;
        tag_[SB]     = in_service_;
        tag_[SF]     = in_service_;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Chvdc2<scalar_type, index_type>::setIndices()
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
      void Chvdc2<scalar_type, index_type>::gather()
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
      void Chvdc2<scalar_type, index_type>::scatter()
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
      int Chvdc2<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Chvdc2<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Chvdc2<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT imr    = y[IMR];
        const ScalarT umr    = y[UMR];
        const ScalarT vm1    = y[VM1];
        const ScalarT imi    = y[IMI];
        const ScalarT umi    = y[UMI];
        const ScalarT vm2    = y[VM2];
        const ScalarT xr     = y[XR];
        const ScalarT alphar = y[ALPHAR];
        const ScalarT xw     = y[XW];
        const ScalarT iar    = y[IAR];
        const ScalarT xi     = y[XI];
        const ScalarT alphai = y[ALPHAI];
        const ScalarT xf     = y[XF];
        const ScalarT xe     = y[XE];
        const ScalarT iai    = y[IAI];
        const ScalarT idcr   = y[IDCR];
        const ScalarT idci   = y[IDCI];
        const ScalarT uc     = y[UC];
        const ScalarT xa     = y[XA];
        const ScalarT sa     = y[SA];
        const ScalarT xb     = y[XB];
        const ScalarT sb     = y[SB];
        const ScalarT sf     = y[SF];

        const ScalarT imr_dot    = yp[IMR];
        const ScalarT umr_dot    = yp[UMR];
        const ScalarT vm1_dot    = yp[VM1];
        const ScalarT imi_dot    = yp[IMI];
        const ScalarT umi_dot    = yp[UMI];
        const ScalarT vm2_dot    = yp[VM2];
        const ScalarT xr_dot     = yp[XR];
        const ScalarT alphar_dot = yp[ALPHAR];
        const ScalarT xw_dot     = yp[XW];
        const ScalarT iar_dot    = yp[IAR];
        const ScalarT xi_dot     = yp[XI];
        const ScalarT alphai_dot = yp[ALPHAI];
        const ScalarT xf_dot     = yp[XF];
        const ScalarT xe_dot     = yp[XE];
        const ScalarT iai_dot    = yp[IAI];
        const ScalarT idcr_dot   = yp[IDCR];
        const ScalarT idci_dot   = yp[IDCI];
        const ScalarT uc_dot     = yp[UC];
        const ScalarT xa_dot     = yp[XA];
        const ScalarT sa_dot     = yp[SA];
        const ScalarT xb_dot     = yp[XB];
        const ScalarT sb_dot     = yp[SB];
        const ScalarT sf_dot     = yp[SF];

        const ScalarT idcref = w[IDCREF];
        const ScalarT iaux   = w[IAUX];
        const ScalarT cosref = w[COSREF];
        const ScalarT vr1    = w[VR1];
        const ScalarT vi1    = w[VI1];
        const ScalarT vr2    = w[VR2];
        const ScalarT vi2    = w[VI2];

        const ScalarT ec1   = terminalVoltage(vr1, vi1);
        const ScalarT ec2   = terminalVoltage(vr2, vi2);
        const ScalarT ur    = rectifierVoltage(ec1, alphar, idcr);
        const ScalarT ui    = inverterVoltage(ec2, alphai, idci, sb);
        const ScalarT um    = s_c_ * uc + um_r_ * (ur - HALF<RealT> * rdc_ * idcr) + um_i_ * (ui + HALF<RealT> * rdc_ * idci);
        const ScalarT iordr = currentOrder(umr, iar, idcref, iaux);
        const ScalarT iordi = currentOrder(umi, iai, idcref, iaux);
        const ScalarT er    = imr + Idc_margin_r_ - iordr;
        const ScalarT ei    = imi + Idc_margin_i_ - iordi;

        const ScalarT alphalo  = alphamin_r_ + sa * (Math::clamp(sa * alpha_ram_ - xw, alphamin_r_, alpha_ram_) - alphamin_r_);
        const ScalarT alphamax = maxInverterAngle(vm2, xf, xe, cosref);

        const ScalarT pa = Math::sigmoid(kva_ * (Vram_ * Vram_ - vm1 * vm1));
        const ScalarT pv = Math::sigmoid(kvb_ * (Vac_ucf_ * Vac_ucf_ - ec2 * ec2));
        const ScalarT pg = m_b_ * Math::sigmoid(kb_ * (extinctionCosine(ec2, alphai, idci) - cos_b_));
        const ScalarT qa = Math::sigmoid(sa - QUARTER<RealT>);
        const ScalarT qb = Math::sigmoid(sb - QUARTER<RealT>);
        const ScalarT fa = qa / Ttram_ - (ONE<RealT> - qa) * xa / TIMER_RESET_TIME<RealT>;
        const ScalarT fb = qb / Tcf_ - (ONE<RealT> - qb) * xb / TIMER_RESET_TIME<RealT>;

        f[IMR]    = -imr_dot + (idcr - imr) / Tr_;
        f[UMR]    = -umr_dot + voltageLag(ur, umr, Tur_, Tdr_);
        f[VM1]    = -vm1_dot + (ec1 - vm1) / Tr_;
        f[IMI]    = -imi_dot + (idci - imi) / Tr_;
        f[UMI]    = -umi_dot + voltageLag(ui, umi, Tui_, Tdi_);
        f[VM2]    = -vm2_dot + (ec2 - vm2) / Tr_;
        f[XR]     = -xr_dot + Math::antiwindup(xr, kir_ * er, alphamin_r_, alphamax_r_);
        f[ALPHAR] = -alphar_dot + angleRate(alphar, xr + kpr_ * er, alphalo, ScalarT{alphamax_r_}, Talpr_);
        f[XW]     = -xw_dot + (sa * alpha_ram_ - xw) / Tram_;
        f[IAR]    = -iar_dot + limitedRate(iar, voltageError(vm1), Imin_lim_, ScalarT{Imax_lim_});
        f[XI]     = -xi_dot + limitedRate(xi, kii_ * ei, alphamin_i_, alphamax);
        f[ALPHAI] = -alphai_dot + angleRate(alphai, xi + kpi_ * ei, ScalarT{alphamin_i_}, alphamax, Talpi_);
        f[XF]     = -xf_dot + (Kref_ * iordi - xf) / Tref_;
        f[XE]     = -xe_dot + Math::antiwindup(xe, (Kmax_ * (imi - iordi) - xe) / Tmax_, minc_, maxc_);
        f[IAI]    = -iai_dot + limitedRate(iai, voltageError(vm2), Imin_lim_, ScalarT{Imax_lim_});
        f[IDCR]   = -idcr_dot + Math::max(TIME_CONSTANT_MINIMUM<RealT> * wr_ * (ur - HALF<RealT> * rdc_ * idcr - um), -idcr) / TIME_CONSTANT_MINIMUM<RealT>;
        f[IDCI]   = -idci_dot + Math::max(TIME_CONSTANT_MINIMUM<RealT> * wi_ * (um - HALF<RealT> * rdc_ * idci - ui), -idci) / TIME_CONSTANT_MINIMUM<RealT>;
        f[UC]     = -uc_dot + wc_ * (idcr - idci);
        f[XA]     = -xa_dot + Math::antiwindup(xa, fa, ZERO<RealT>, ONE<RealT>);
        f[SA]     = -sa_dot + Math::latch(sa, pa, (ONE<RealT> - pa) * Math::sigmoid(xa - ONE<RealT>)) / LATCH_TIME<RealT>;
        f[XB]     = -xb_dot + Math::antiwindup(xb, fb, ZERO<RealT>, ONE<RealT>);
        f[SB]     = -sb_dot + Math::latch(sb, pg * (ONE<RealT> - sf), (ONE<RealT> - pv) * Math::sigmoid(xb - ONE<RealT>)) / LATCH_TIME<RealT>;
        f[SF]     = -sf_dot + Math::latch(sf, Math::sigmoid(sb - FAILED), (ONE<RealT> - qb) * (ONE<RealT> - pg)) / LATCH_TIME<RealT>;

        return 0;
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Chvdc2<scalar_type, index_type>::evaluateCouplingResidual(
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

        const ScalarT cosr = std::cos(y[ALPHAR]);
        const ScalarT cosg = extinctionCosine(ec2, y[ALPHAI], y[IDCI]);
        const ScalarT c1   = HALF<RealT> * (cosr + Math::clamp(cosr - TWO<RealT> * xr_ / kr_ * y[IDCR] / ec1, -COS_MAX, COS_MAX));
        const ScalarT c2   = HALF<RealT> * (Math::clamp(cosg, -COS_MAX, COS_MAX) - std::cos(y[ALPHAI]));
        const ScalarT s1   = std::sqrt(ONE<RealT> - c1 * c1);
        const ScalarT s2   = std::sqrt(ONE<RealT> - c2 * c2);
        const ScalarT g1   = this->toSystemBase(kr_ * y[IDCR]) / ec1;
        const ScalarT g2   = this->toSystemBase((ONE<RealT> - y[SB]) * ki_ * y[IDCI]) / ec2;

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
      __attribute__((always_inline)) inline scalar_type Chvdc2<scalar_type, index_type>::terminalVoltage(ScalarT vr, ScalarT vi)
      {
        return Math::max(std::sqrt(vr * vr + vi * vi + std::numeric_limits<RealT>::min()), VMIN);
      }

      /// Derivative of a lag with different time constants for a rising and a falling input
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Chvdc2<scalar_type, index_type>::voltageLag(ScalarT u, ScalarT um, RealT rising, RealT falling)
      {
        return (ONE<RealT> / falling + (ONE<RealT> / rising - ONE<RealT> / falling) * Math::sigmoid(u - um)) * (u - um);
      }

      /// Derivative of an integrator that returns to its limits with the minimum time constant
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Chvdc2<scalar_type, index_type>::limitedRate(ScalarT x, ScalarT rate, RealT lower, ScalarT upper)
      {
        return Math::min(Math::max(rate, (lower - x) / TIME_CONSTANT_MINIMUM<RealT>), (upper - x) / TIME_CONSTANT_MINIMUM<RealT>);
      }

      /// Distance from the upper limit at which `limitedRate` cancels a rate
      template <typename scalar_type, typename index_type>
      typename Chvdc2<scalar_type, index_type>::RealT Chvdc2<scalar_type, index_type>::restingGap(RealT rate)
      {
        const RealT open = std::max(ONE<RealT> - std::exp(-Math::MU<RealT> * rate), static_cast<RealT>(1.0e-16));
        return TIME_CONSTANT_MINIMUM<RealT> / Math::MU<RealT> * std::log(open);
      }

      /// DC voltage of the rectifier
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Chvdc2<scalar_type, index_type>::rectifierVoltage(ScalarT ec1, ScalarT alphar, ScalarT idcr) const
      {
        return kr_ * ec1 * std::cos(alphar) - udr_ - rr_ * idcr;
      }

      /// DC voltage of the inverter, zero in a commutation failure
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Chvdc2<scalar_type, index_type>::inverterVoltage(ScalarT ec2, ScalarT alphai, ScalarT idci, ScalarT sb) const
      {
        return (ONE<RealT> - sb) * (udi_ + ri_ * idci - ki_ * ec2 * std::cos(alphai));
      }

      /// Cosine of the extinction angle
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Chvdc2<scalar_type, index_type>::extinctionCosine(ScalarT ec2, ScalarT alphai, ScalarT idci) const
      {
        return TWO<RealT> * xi_ / ki_ * idci / ec2 - std::cos(alphai);
      }

      /// Maximum firing angle of the inverter, the arc cosine of `-cbeta`
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Chvdc2<scalar_type, index_type>::maxInverterAngle(ScalarT vm2, ScalarT xf, ScalarT xe, ScalarT cosref) const
      {
        const ScalarT cbeta = Math::clamp(cosref - Kcos_ * xf / Math::max(vm2 / Tapi_, DIVISOR_MIN) - xe, cbeta_min_, cosmin_i_);
        return std::atan2(std::sqrt(ONE<RealT> - cbeta * cbeta), -cbeta);
      }

      /// Current order inside the DC and AC voltage-dependent limits
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Chvdc2<scalar_type, index_type>::currentOrder(ScalarT um, ScalarT ia, ScalarT idcref, ScalarT iaux) const
      {
        const ScalarT iv = Math::min(idcref / ibase_, Imax1_ + Math::linseg(um, V1_, V2_, Imax2_ - Imax1_));
        return iv - s_ac_ * Math::ramp(iv - ia) + iaux / ibase_;
      }

      /// Rate of an AC voltage-dependent limit
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Chvdc2<scalar_type, index_type>::voltageError(ScalarT vm) const
      {
        return Math::clamp(vm - vref_, min_err_, max_err_) / Tvd_;
      }

      /// Rate of a firing angle that follows a command between two limits
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Chvdc2<scalar_type, index_type>::angleRate(ScalarT alpha, ScalarT command, ScalarT lower, ScalarT upper, RealT lag) const
      {
        const ScalarT rmin = Math::clamp((lower - alpha) / lag, ratemin_, ratemax_);
        const ScalarT rmax = Math::clamp((upper - alpha) / lag, ratemin_, ratemax_);
        return Math::clamp((command - alpha) / lag, rmin, rmax);
      }

      /// Extinction angle in degrees
      template <typename scalar_type, typename index_type>
      typename Chvdc2<scalar_type, index_type>::RealT Chvdc2<scalar_type, index_type>::extinctionAngle() const
      {
        const auto* y      = y_.getData();
        const auto* w      = w_.getData();
        const auto  cosine = extinctionCosine(terminalVoltage(w[VR2], w[VI2]), y[ALPHAI], y[IDCI]);
        return DEGREES * std::acos(std::min(static_cast<RealT>(cosine), ONE<RealT>));
      }

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. The operating point supplies the required values.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Chvdc2<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Chvdc2");
        const Model::ParameterReader    reader(data, "Chvdc2");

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
        idcref_ = initial_values.readReal(InitialValue::idcref).value_or(idcref_);
        iaux_   = initial_values.readReal(InitialValue::iaux).value_or(iaux_);
        cosref_ = initial_values.readReal(InitialValue::cosref).value_or(cosref_);

        Vrate_         = reader.readReal(Params::Vrate).value_or(Vrate_);
        Irate_         = reader.readReal(Params::Irate).value_or(Irate_);
        Nrect_         = reader.readInteger(Params::Nrect).value_or(Nrect_);
        Ninv_          = reader.readInteger(Params::Ninv).value_or(Ninv_);
        Xcr_           = reader.readReal(Params::Xcr).value_or(Xcr_);
        Xci_           = reader.readReal(Params::Xci).value_or(Xci_);
        Rcr_           = reader.readReal(Params::Rcr).value_or(Rcr_);
        Rci_           = reader.readReal(Params::Rci).value_or(Rci_);
        Dbaser_        = reader.readReal(Params::Dbaser).value_or(Dbaser_);
        Dbasei_        = reader.readReal(Params::Dbasei).value_or(Dbasei_);
        Tapr_          = reader.readReal(Params::Tapr).value_or(Tapr_);
        Tapi_          = reader.readReal(Params::Tapi).value_or(Tapi_);
        Vdioder_       = reader.readReal(Params::Vdioder).value_or(Vdioder_);
        Vdiodei_       = reader.readReal(Params::Vdiodei).value_or(Vdiodei_);
        Rdc_           = reader.readReal(Params::Rdc).value_or(Rdc_);
        Flag_          = reader.readBool(Params::Flag).value_or(Flag_);
        Talpr_         = reader.readNonNegative(Params::Talpr).value_or(Talpr_);
        Kir_           = reader.readReal(Params::Kir).value_or(Kir_);
        Kpr_           = reader.readReal(Params::Kpr).value_or(Kpr_);
        Alpha_max_r_   = reader.readReal(Params::Alpha_max_r).value_or(Alpha_max_r_);
        Alpha_min_r_   = reader.readReal(Params::Alpha_min_r).value_or(Alpha_min_r_);
        Idc_margin_r_  = reader.readReal(Params::Idc_margin_r).value_or(Idc_margin_r_);
        maxc_          = reader.readReal(Params::maxc).value_or(maxc_);
        minc_          = reader.readReal(Params::minc).value_or(minc_);
        rmax_          = reader.readReal(Params::rmax).value_or(rmax_);
        rmin_          = reader.readReal(Params::rmin).value_or(rmin_);
        Tr_            = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Talpi_         = reader.readNonNegative(Params::Talpi).value_or(Talpi_);
        Kii_           = reader.readReal(Params::Kii).value_or(Kii_);
        Kpi_           = reader.readReal(Params::Kpi).value_or(Kpi_);
        Kcos_          = reader.readReal(Params::Kcos).value_or(Kcos_);
        Kref_          = reader.readReal(Params::Kref).value_or(Kref_);
        Tref_          = reader.readNonNegative(Params::Tref).value_or(Tref_);
        Kmax_          = reader.readReal(Params::Kmax).value_or(Kmax_);
        Tmax_          = reader.readNonNegative(Params::Tmax).value_or(Tmax_);
        cosmin_i_      = reader.readReal(Params::cosmin_i).value_or(cosmin_i_);
        Alpha_min_i_   = reader.readReal(Params::Alpha_min_i).value_or(Alpha_min_i_);
        Idc_margin_i_  = reader.readReal(Params::Idc_margin_i).value_or(Idc_margin_i_);
        Imax1_         = reader.readReal(Params::Imax1).value_or(Imax1_);
        Imax2_         = reader.readReal(Params::Imax2).value_or(Imax2_);
        V1_            = reader.readReal(Params::V1).value_or(V1_);
        V2_            = reader.readReal(Params::V2).value_or(V2_);
        Tur_           = reader.readNonNegative(Params::Tur).value_or(Tur_);
        Tdr_           = reader.readNonNegative(Params::Tdr).value_or(Tdr_);
        Tui_           = reader.readNonNegative(Params::Tui).value_or(Tui_);
        Tdi_           = reader.readNonNegative(Params::Tdi).value_or(Tdi_);
        Imax_lim_      = reader.readReal(Params::Imax_lim).value_or(Imax_lim_);
        Imin_lim_      = reader.readReal(Params::Imin_lim).value_or(Imin_lim_);
        max_err_       = reader.readReal(Params::max_err).value_or(max_err_);
        min_err_       = reader.readReal(Params::min_err).value_or(min_err_);
        Tvd_           = reader.readNonNegative(Params::Tvd).value_or(Tvd_);
        Vac_ref_       = reader.readReal(Params::Vac_ref).value_or(Vac_ref_);
        alpha_max_ram_ = reader.readReal(Params::alpha_max_ram).value_or(alpha_max_ram_);
        Tram_          = reader.readNonNegative(Params::Tram).value_or(Tram_);
        Vram_          = reader.readReal(Params::Vram).value_or(Vram_);
        Ttram_         = reader.readNonNegative(Params::Ttram).value_or(Ttram_);
        Lline_         = reader.readReal(Params::Lline).value_or(Lline_);
        Lsmr_rec_      = reader.readReal(Params::Lsmr_rec).value_or(Lsmr_rec_);
        Lsmr_inv_      = reader.readReal(Params::Lsmr_inv).value_or(Lsmr_inv_);
        C_             = reader.readReal(Params::C).value_or(C_);
        gamma_cf_      = reader.readReal(Params::gamma_cf).value_or(gamma_cf_);
        Tcf_           = reader.readNonNegative(Params::Tcf).value_or(Tcf_);
        Vac_ucf_       = reader.readReal(Params::Vac_ucf).value_or(Vac_ucf_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Chvdc2<scalar_type, index_type>::initializeMonitor()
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
                      { return rectifierVoltage(terminalVoltage(w_.getData()[VR1], w_.getData()[VI1]), y_.getData()[ALPHAR], y_.getData()[IDCR]) * Vrate_; });
        monitor_->set(Variable::udcinv, [this]
                      { return inverterVoltage(terminalVoltage(w_.getData()[VR2], w_.getData()[VI2]), y_.getData()[ALPHAI], y_.getData()[IDCI], y_.getData()[SB]) * Vrate_; });
        monitor_->set(Variable::idcrect, [this]
                      { return y_.getData()[IDCR] * ibase_; });
        monitor_->set(Variable::idcinv, [this]
                      { return y_.getData()[IDCI] * ibase_; });
        monitor_->set(Variable::alpha, [this]
                      { return y_.getData()[ALPHAR] * DEGREES; });
        monitor_->set(Variable::gamma, [this]
                      { return extinctionAngle(); });
        monitor_->set(Variable::bypass, [this]
                      { return y_.getData()[SB]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Chvdc2<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<CHVDC2_MANIFEST>({&Talpr_, &Tr_, &Talpi_, &Tref_, &Tmax_, &Tur_, &Tdr_, &Tui_, &Tdi_, &Tvd_, &Tram_, &Ttram_, &Tcf_});

        this->setComponentBase(Vrate_ * Irate_ * static_cast<RealT>(1.0e3));

        const RealT nr = static_cast<RealT>(Nrect_);
        const RealT ni = static_cast<RealT>(Ninv_);
        const RealT pi = std::numbers::pi_v<RealT>;

        ibase_ = static_cast<RealT>(1.0e-3) * Irate_;
        kr_    = THREE<RealT> * std::numbers::sqrt2_v<RealT> / (pi * Vrate_) * nr * Dbaser_ / Tapr_;
        ki_    = THREE<RealT> * std::numbers::sqrt2_v<RealT> / (pi * Vrate_) * ni * Dbasei_ / Tapi_;
        xr_    = THREE<RealT> * ibase_ / (pi * Vrate_) * nr * Xcr_;
        xi_    = THREE<RealT> * ibase_ / (pi * Vrate_) * ni * Xci_;
        rr_    = xr_ + TWO<RealT> * ibase_ / Vrate_ * nr * Rcr_;
        ri_    = xi_ + TWO<RealT> * ibase_ / Vrate_ * ni * Rci_;
        udr_   = nr * Vdioder_ / Vrate_;
        udi_   = ni * Vdiodei_ / Vrate_;
        rdc_   = ibase_ / Vrate_ * Rdc_;
        s_ac_  = static_cast<RealT>(Flag_);
        s_c_   = static_cast<RealT>(C_ > ZERO<RealT>);
        if (C_ > ZERO<RealT>)
        {
          wc_ = static_cast<RealT>(1.0e6) * ibase_ / (C_ * Vrate_);
        }

        kir_        = Kir_ / DEGREES;
        kpr_        = Kpr_ / DEGREES;
        kii_        = Kii_ / DEGREES;
        kpi_        = Kpi_ / DEGREES;
        alphamax_r_ = Alpha_max_r_ / DEGREES;
        alphamin_r_ = Alpha_min_r_ / DEGREES;
        alphamin_i_ = Alpha_min_i_ / DEGREES;
        alpha_ram_  = alpha_max_ram_ / DEGREES;
        ratemax_    = rmax_ / DEGREES;
        ratemin_    = rmin_ / DEGREES;
        cbeta_min_  = std::max(ZERO<RealT>, -std::cos(alphamin_i_));
        cos_b_      = std::cos(gamma_cf_ / DEGREES);
        kb_         = ONE<RealT> / std::max(ONE<RealT> - cos_b_, static_cast<RealT>(1.0e-3));
        m_b_        = static_cast<RealT>(gamma_cf_ > ZERO<RealT>);
        kva_        = ONE<RealT> / (ONE<RealT> - Vram_ * Vram_);
        kvb_        = ONE<RealT> / (ONE<RealT> - Vac_ucf_ * Vac_ucf_);
      }
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
