/**
 * @file Ac10cImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the AC10C exciter model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <numbers>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/AC10C/Ac10c.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/AC10C/Ac10cData.hpp>
#include <GridKit/Model/PhasorDynamics/ModelMath.hpp>
#include <GridKit/Model/PhasorDynamics/TimeConstants.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Construct a AC10C exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Ac10c<scalar_type, index_type>::Ac10c(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Ac10cInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Ac10cExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Ac10cCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Ac10c<scalar_type, index_type>::~Ac10c() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Ac10c<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Ac10cSignalOutputs::efd>())
        {
          port.link(&y[EFD], &indices[EFD]);
        }
        return 0;
      }

      /**
       * @brief Validate the AC10C configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Ac10c<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Ac10c");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Kr_ > ZERO<RealT>, "Kr must be positive");
        checks.check(Kp_ > ZERO<RealT>, "Kp must be positive");
        checks.check(VbMax1_ > ZERO<RealT>, "VbMax1 must be positive");
        checks.check(VRmin_ < VRmax_, "VRmin must be less than VRmax");
        checks.check(VRSmin_ < VRSmax_, "VRSmin must be less than VRSmax");
        checks.check(OEL_ >= static_cast<IdxT>(0) && OEL_ <= static_cast<IdxT>(3), "OEL must be 0, 1, 2, or 3");
        checks.check(UEL_ >= static_cast<IdxT>(0) && UEL_ <= static_cast<IdxT>(3), "UEL must be 0, 1, 2, or 3");
        checks.check(SCL_ >= static_cast<IdxT>(0) && SCL_ <= static_cast<IdxT>(3), "SCL must be 0, 1, 2, or 3");
        checks.check(VOS_ >= static_cast<IdxT>(0) && VOS_ <= static_cast<IdxT>(3), "VOS must be 0, 1, 2, or 3");
        checks.check(SW1_ >= static_cast<IdxT>(1) && SW1_ <= static_cast<IdxT>(2), "SW1 must be 1 or 2");
        checks.check(SWEXC_ >= static_cast<IdxT>(1) && SWEXC_ <= static_cast<IdxT>(2), "SWEXC must be 1 or 2");
        checks.check((KC_ == ZERO<RealT> && Kd_ == ZERO<RealT>) || ports_.in.template get<Ac10cSignalInputs::ifd>().connected(), "ifd signal is required when KC or Kd is nonzero");
        checks.check((gir_ == ZERO<RealT> && gii_ == ZERO<RealT> && KI2_ == ZERO<RealT>) || (ports_.in.template get<Ac10cSignalInputs::ir>().connected() && ports_.in.template get<Ac10cSignalInputs::ii>().connected()), "ir and ii signals are required when a source depends on the terminal current");
        checks.check(!Spdmlt_ || ports_.in.template get<Ac10cSignalInputs::speed>().connected(), "speed signal is required when Spdmlt is enabled");

        const bool sb_disabled = SE1_ == ZERO<RealT> && SE2_ == ZERO<RealT>;
        const bool sb_ordered  = (E2_ > E1_ && SE2_ > SE1_) || (E2_ < E1_ && SE2_ < SE1_);
        checks.check(SE1_ >= ZERO<RealT> && SE2_ >= ZERO<RealT>, "SE1 and SE2 must be non-negative");
        checks.check(sb_disabled || (E1_ > ZERO<RealT> && E2_ > ZERO<RealT> && sb_ordered), "E1/E2 must be positive and ordered consistently with SE1/SE2");
        checks.check(ports_.out.template get<Ac10cSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Ac10c<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Ac10c: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto*       y   = y_.getData();
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VREAL]        = bus->Vr();
        w[VIMAG]        = bus->Vi();

        const ScalarT vtr = w[VREAL];
        const ScalarT vti = w[VIMAG];
        const ScalarT ec  = std::sqrt(vtr * vtr + vti * vti);
        const ScalarT efd{efd_};
        const ScalarT ve{ve_};
        const ScalarT ifd{ifd_};
        const ScalarT ir{this->toComponentBase(ir_)};
        const ScalarT ii{this->toComponentBase(ii_)};
        const ScalarT vref{vref_};
        const ScalarT vs{vs_};
        const ScalarT vuel{vuel_};
        const ScalarT voel{voel_};
        const ScalarT vscl{vscl_};
        const ScalarT vscluel{vscluel_};
        const ScalarT vscloel{vscloel_};

        if (ports_.in.template get<Ac10cSignalInputs::vuel>().connected())
        {
          vuel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Ac10cSignalInputs::voel>().connected())
        {
          voel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Ac10cSignalInputs::vscluel>().connected())
        {
          vscluel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Ac10cSignalInputs::vscloel>().connected())
        {
          vscloel_on_ = ONE<RealT>;
        }

        const ScalarT vfe  = Ke_ * ve + SB_ * Math::qramp(ve - SA_) + Kd_ * ifd;
        const ScalarT vei1 = gvr_ * vti + gvi_ * vtr + gir_ * ir - gii_ * ii;
        const ScalarT ver1 = gvr_ * vtr - gvi_ * vti - gir_ * ii - gii_ * ir + gdc_;
        const ScalarT ve1  = std::sqrt(ver1 * ver1 + vei1 * vei1);
        const ScalarT vb1  = Math::min(ve1 * rectifier(KC1_ * vfe / ve1), VbMax1_);
        const ScalarT vi   = std::sqrt(KI2_ * KI2_ * (ir * ir + ii * ii) + vi_min_ * vi_min_);
        const ScalarT vb2  = Math::min(vi * rectifier(KC2_ * vfe / vi), VbMax2_);
        const ScalarT xexc = KEXC_ * (exc_on_ * efd + (ONE<RealT> - exc_on_) * vfe);
        const ScalarT ek   = Kr_ * (vref + uel1_ * vuel + oel1_ * voel + scl1_ * vscl - ec);
        const ScalarT vh1  = ek + uel2_ * vuel_on_ * (Math::max(ek, Kr_ * vuel) - ek);
        const ScalarT vhv1 = vh1 + scl2_ * vscluel_on_ * (Math::max(vh1, Kr_ * vscluel) - vh1);
        const ScalarT vr2  = (vfe - vb2) / vb1;

        ScalarT reference = vr2;
        if (cr_on_ > ZERO<RealT>)
        {
          reference = xexc + vr2 / KCR_;
        }

        const ScalarT ec1   = KCR_ * (Math::clamp(reference, VRmin_, VRmax_) - xexc);
        const ScalarT xp2   = Kr_ * vos3_ * vs;
        const ScalarT xp1   = Math::clamp(xp2, -lim_p_, lim_p_);
        const ScalarT vlv2  = reference - Math::clamp(xp1, VRSmin_, VRSmax_);
        const ScalarT oact  = oel2_ * voel_on_ * Math::sigmoid(vhv1 - Kr_ * voel);
        const ScalarT oact3 = oel3_ * voel_on_ * Math::sigmoid(vlv2 - voel);
        const ScalarT uact  = uel2_ * vuel_on_ * Math::sigmoid(Kr_ * vuel - ek);
        const ScalarT uact3 = uel3_ * vuel_on_ * Math::sigmoid(vuel - vlv2);
        const ScalarT lim   = ONE<RealT> - (ONE<RealT> - uact - uact3) * (ONE<RealT> - oact - oact3);
        const ScalarT vl1   = vhv1 + oel2_ * voel_on_ * (Math::min(vhv1, Kr_ * voel) - vhv1);
        const ScalarT vlv1  = vl1 + scl2_ * vscloel_on_ * (Math::min(vl1, Kr_ * vscloel) - vl1);
        const ScalarT er    = vlv1 + Kr_ * (vos1_ + vos2_ * (ONE<RealT> - lim)) * vs;
        const ScalarT xn2{std::clamp(static_cast<RealT>(er), -lim_n_, lim_n_)};
        const ScalarT vn2 = Math::clamp(Math::leadlag(er, xn2, TC2_, TB2_), -lim_n_, lim_n_);
        const ScalarT xu2{std::clamp(static_cast<RealT>(er), -lim_u_, lim_u_)};
        const ScalarT xo2{std::clamp(static_cast<RealT>(er), -lim_o_, lim_o_)};
        const ScalarT vu2 = Math::clamp(Math::leadlag(er, xu2, TUC2_, TUB2_), -lim_u_, lim_u_);
        const ScalarT vo2 = Math::clamp(Math::leadlag(er, xo2, TOC2_, TOB2_), -lim_o_, lim_o_);

        y[VE]    = ve_;
        y[VC]    = ec;
        y[XN1]   = std::clamp(static_cast<RealT>(vn2), VRmin_, VRmax_);
        y[XN2]   = xn2;
        y[XP1]   = xp1;
        y[XP2]   = xp2;
        y[XU1]   = std::clamp(static_cast<RealT>(vu2), VRmin_, VRmax_);
        y[XU2]   = xu2;
        y[XO1]   = std::clamp(static_cast<RealT>(vo2), VRmin_, VRmax_);
        y[XO2]   = xo2;
        y[XEXC]  = xexc;
        y[XFE]   = vfe;
        y[XCR]   = std::clamp(static_cast<RealT>(ec1), VRmin_, VRmax_);
        y[LIM]   = lim;
        y[VHV1]  = vhv1;
        y[ER]    = er;
        y[VN2]   = vn2;
        y[VU2]   = vu2;
        y[VO2]   = vo2;
        y[VR]    = vlv2;
        y[VHV2]  = vlv2;
        y[VR1]   = reference;
        y[VCR]   = vr2;
        y[VR2]   = vr2;
        y[VB1]   = vb1;
        y[VB2]   = vb2;
        y[EFE]   = vfe;
        y[VFE]   = vfe;
        y[VRECT] = ve * rectifier(KC_ * ifd / ve);
        y[EFD]   = efd_;

        w[OMEGA]   = ScalarT{speed_};
        w[IFD]     = ScalarT{ifd_};
        w[IR]      = ScalarT{ir_};
        w[II]      = ScalarT{ii_};
        w[VREF]    = ScalarT{vref_};
        w[VS]      = ScalarT{vs_};
        w[VUEL]    = ScalarT{vuel_};
        w[VOEL]    = ScalarT{voel_};
        w[VSCL]    = ScalarT{vscl_};
        w[VSCLUEL] = ScalarT{vscluel_};
        w[VSCLOEL] = ScalarT{vscloel_};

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
      int Ac10c<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VE]   = true;
        tag_[VC]   = true;
        tag_[XN1]  = true;
        tag_[XN2]  = true;
        tag_[XP1]  = true;
        tag_[XP2]  = true;
        tag_[XU1]  = true;
        tag_[XU2]  = true;
        tag_[XO1]  = true;
        tag_[XO2]  = true;
        tag_[XEXC] = true;
        tag_[XFE]  = true;
        tag_[XCR]  = true;
        tag_[LIM]  = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Ac10c<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VREAL]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Ac10c<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VREAL]        = bus->Vr();
        w[VIMAG]        = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Ac10c<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Ac10c<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Ac10c<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT ve    = y[VE];
        const ScalarT vc    = y[VC];
        const ScalarT xn1   = y[XN1];
        const ScalarT xn2   = y[XN2];
        const ScalarT xp1   = y[XP1];
        const ScalarT xp2   = y[XP2];
        const ScalarT xu1   = y[XU1];
        const ScalarT xu2   = y[XU2];
        const ScalarT xo1   = y[XO1];
        const ScalarT xo2   = y[XO2];
        const ScalarT xexc  = y[XEXC];
        const ScalarT xfe   = y[XFE];
        const ScalarT xcr   = y[XCR];
        const ScalarT lim   = y[LIM];
        const ScalarT vhv1  = y[VHV1];
        const ScalarT er    = y[ER];
        const ScalarT vn2   = y[VN2];
        const ScalarT vu2   = y[VU2];
        const ScalarT vo2   = y[VO2];
        const ScalarT vr    = y[VR];
        const ScalarT vhv2  = y[VHV2];
        const ScalarT vr1   = y[VR1];
        const ScalarT vcr   = y[VCR];
        const ScalarT vr2   = y[VR2];
        const ScalarT vb1   = y[VB1];
        const ScalarT vb2   = y[VB2];
        const ScalarT efe   = y[EFE];
        const ScalarT vfe   = y[VFE];
        const ScalarT vrect = y[VRECT];
        const ScalarT efd   = y[EFD];

        const ScalarT ve_dot   = yp[VE];
        const ScalarT vc_dot   = yp[VC];
        const ScalarT xn1_dot  = yp[XN1];
        const ScalarT xn2_dot  = yp[XN2];
        const ScalarT xp1_dot  = yp[XP1];
        const ScalarT xp2_dot  = yp[XP2];
        const ScalarT xu1_dot  = yp[XU1];
        const ScalarT xu2_dot  = yp[XU2];
        const ScalarT xo1_dot  = yp[XO1];
        const ScalarT xo2_dot  = yp[XO2];
        const ScalarT xexc_dot = yp[XEXC];
        const ScalarT xfe_dot  = yp[XFE];
        const ScalarT xcr_dot  = yp[XCR];
        const ScalarT lim_dot  = yp[LIM];

        const ScalarT omega   = w[OMEGA];
        const ScalarT ifd     = w[IFD];
        const ScalarT ir      = this->toComponentBase(w[IR]);
        const ScalarT ii      = this->toComponentBase(w[II]);
        const ScalarT vref    = w[VREF];
        const ScalarT vs      = w[VS];
        const ScalarT vuel    = w[VUEL];
        const ScalarT voel    = w[VOEL];
        const ScalarT vscl    = w[VSCL];
        const ScalarT vscluel = w[VSCLUEL];
        const ScalarT vscloel = w[VSCLOEL];

        const ScalarT ec  = std::sqrt(w[VREAL] * w[VREAL] + w[VIMAG] * w[VIMAG]);
        const ScalarT vtr = w[VREAL];
        const ScalarT vti = w[VIMAG];

        const ScalarT ek    = Kr_ * (vref + uel1_ * vuel + oel1_ * voel + scl1_ * vscl - vc);
        const ScalarT vh1   = ek + uel2_ * vuel_on_ * (Math::max(ek, Kr_ * vuel) - ek);
        const ScalarT vl1   = vhv1 + oel2_ * voel_on_ * (Math::min(vhv1, Kr_ * voel) - vhv1);
        const ScalarT vlv1  = vl1 + scl2_ * vscloel_on_ * (Math::min(vl1, Kr_ * vscloel) - vl1);
        const ScalarT uact  = uel2_ * vuel_on_ * Math::sigmoid(Kr_ * vuel - ek);
        const ScalarT oact  = oel2_ * voel_on_ * Math::sigmoid(vhv1 - Kr_ * voel);
        const ScalarT vn1   = Math::leadlag(vn2, xn1, TC1_, TB1_);
        const ScalarT vu1   = Math::leadlag(vu2, xu1, TUC1_, TUB1_);
        const ScalarT vo1   = Math::leadlag(vo2, xo1, TOC1_, TOB1_);
        const ScalarT vsel  = vn1 + uact * (vu1 - vn1);
        const ScalarT vh2   = vr + uel3_ * vuel_on_ * (Math::max(vr, vuel) - vr);
        const ScalarT vl2   = vhv2 + oel3_ * voel_on_ * (Math::min(vhv2, voel) - vhv2);
        const ScalarT vlv2  = vl2 + scl3_ * vscloel_on_ * (Math::min(vl2, vscloel) - vl2);
        const ScalarT uact3 = uel3_ * vuel_on_ * Math::sigmoid(vuel - vr);
        const ScalarT oact3 = oel3_ * voel_on_ * Math::sigmoid(vhv2 - voel);
        const ScalarT ep    = Kr_ * (vos2_ * lim + vos3_) * vs;
        const ScalarT vp2   = Math::clamp(Math::leadlag(ep, xp2, TC2_, TB2_), -lim_p_, lim_p_);
        const ScalarT vp1   = Math::leadlag(vp2, xp1, TC1_, TB1_);
        const ScalarT vlim  = VRmax_ + fl_on_ * (KLIM_ * (Vfelim_ - KVFE_ * xfe) - VRmax_);
        const ScalarT ec1   = KCR_ * (Math::clamp(vr1, VRmin_, VRmax_) - xexc);
        const ScalarT ver1  = gvr_ * vtr - gvi_ * vti - gir_ * ii - gii_ * ir + gdc_;
        const ScalarT vei1  = gvr_ * vti + gvi_ * vtr + gir_ * ir - gii_ * ii;
        const ScalarT ve1   = std::sqrt(ver1 * ver1 + vei1 * vei1);
        const ScalarT vi    = std::sqrt(KI2_ * KI2_ * (ir * ir + ii * ii) + vi_min_ * vi_min_);

        f[VE]    = -ve_dot + awfe<ScalarT>(ve, vfe, (efe - vfe) / TE_, Vemin_, Vfemax_);
        f[VC]    = -vc_dot + (ec - vc) / Tr_;
        f[XN1]   = -xn1_dot + Math::antiwindup(xn1, (vn2 - xn1) / TB1_, VRmin_, VRmax_);
        f[XN2]   = -xn2_dot + Math::antiwindup(xn2, (er - xn2) / TB2_, -lim_n_, lim_n_);
        f[XP1]   = -xp1_dot + Math::antiwindup(xp1, (vp2 - xp1) / TB1_, VRSmin_, VRSmax_);
        f[XP2]   = -xp2_dot + Math::antiwindup(xp2, (ep - xp2) / TB2_, -lim_p_, lim_p_);
        f[XU1]   = -xu1_dot + Math::antiwindup(xu1, (vu2 - xu1) / TUB1_, VRmin_, VRmax_);
        f[XU2]   = -xu2_dot + Math::antiwindup(xu2, (er - xu2) / TUB2_, -lim_u_, lim_u_);
        f[XO1]   = -xo1_dot + Math::antiwindup(xo1, (vo2 - xo1) / TOB1_, VRmin_, VRmax_);
        f[XO2]   = -xo2_dot + Math::antiwindup(xo2, (er - xo2) / TOB2_, -lim_o_, lim_o_);
        f[XEXC]  = -xexc_dot + (KEXC_ * (exc_on_ * efd + (ONE<RealT> - exc_on_) * vfe) - xexc) / TEXC_;
        f[XFE]   = -xfe_dot + (vfe - xfe) / TEXC_;
        f[XCR]   = -xcr_dot + Math::antiwindup(xcr, (ec1 - xcr) / Tf2_, VRmin_, VRmax_);
        f[LIM]   = -lim_dot + (ONE<RealT> - (ONE<RealT> - uact - uact3) * (ONE<RealT> - oact - oact3) - lim) / t_lim_;
        f[VHV1]  = -vhv1 + vh1 + scl2_ * vscluel_on_ * (Math::max(vh1, Kr_ * vscluel) - vh1);
        f[ER]    = -er + vlv1 + Kr_ * (vos1_ + vos2_ * (ONE<RealT> - lim)) * vs;
        f[VN2]   = -vn2 + Math::clamp(Math::leadlag(er, xn2, TC2_, TB2_), -lim_n_, lim_n_);
        f[VU2]   = -vu2 + Math::clamp(Math::leadlag(er, xu2, TUC2_, TUB2_), -lim_u_, lim_u_);
        f[VO2]   = -vo2 + Math::clamp(Math::leadlag(er, xo2, TOC2_, TOB2_), -lim_o_, lim_o_);
        f[VR]    = -vr + Math::clamp(vsel + oact * (vo1 - vsel), VRmin_, VRmax_);
        f[VHV2]  = -vhv2 + vh2 + scl3_ * vscluel_on_ * (Math::max(vh2, vscluel) - vh2);
        f[VR1]   = -vr1 + vlv2 + Math::clamp(vp1, VRSmin_, VRSmax_);
        f[VCR]   = -vcr + vr1 + cr_on_ * (Math::clamp(Math::leadlag(ec1, xcr, Tf1_, Tf2_), VRmin_, VRmax_) - vr1);
        f[VR2]   = -vr2 + Math::clamp(vr1 + ss_on_ * (Math::min(vcr, vlim) - vr1), VRmin_, VRmax_);
        f[VB1]   = -vb1 + Math::min(ve1 * rectifier(KC1_ * vfe / ve1), VbMax1_);
        f[VB2]   = -vb2 + Math::min(vi * rectifier(KC2_ * vfe / vi), VbMax2_);
        f[EFE]   = -efe + vr2 * vb1 + vb2;
        f[VFE]   = -vfe + Ke_ * ve + SB_ * Math::qramp(ve - SA_) + Kd_ * ifd;
        f[VRECT] = -vrect + ve * rectifier(KC_ * ifd / ve);
        f[EFD]   = -efd + (ONE<RealT> + spd_on_ * omega) * vrect;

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
      void Ac10c<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Ac10c");
        const Model::ParameterReader    reader(data, "Ac10c");

        efd_     = initial_values.requireReal(InitialValue::efd);
        ve_      = initial_values.requireReal(InitialValue::ve);
        speed_   = initial_values.readReal(InitialValue::speed).value_or(speed_);
        ifd_     = initial_values.readReal(InitialValue::ifd).value_or(ifd_);
        ir_      = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_      = initial_values.readReal(InitialValue::ii).value_or(ii_);
        vref_    = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vs_      = initial_values.readReal(InitialValue::vs).value_or(vs_);
        vuel_    = initial_values.readReal(InitialValue::vuel).value_or(vuel_);
        voel_    = initial_values.readReal(InitialValue::voel).value_or(voel_);
        vscl_    = initial_values.readReal(InitialValue::vscl).value_or(vscl_);
        vscluel_ = initial_values.readReal(InitialValue::vscluel).value_or(vscluel_);
        vscloel_ = initial_values.readReal(InitialValue::vscloel).value_or(vscloel_);

        mva_    = reader.readReal(Params::mva).value_or(mva_);
        OEL_    = reader.readInteger(Params::OEL).value_or(OEL_);
        UEL_    = reader.readInteger(Params::UEL).value_or(UEL_);
        VOS_    = reader.readInteger(Params::VOS).value_or(VOS_);
        SCL_    = reader.readInteger(Params::SCL).value_or(SCL_);
        Tr_     = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Kr_     = reader.readReal(Params::Kr).value_or(Kr_);
        TB1_    = reader.readNonNegative(Params::TB1).value_or(TB1_);
        TC1_    = reader.readNonNegative(Params::TC1).value_or(TC1_);
        TB2_    = reader.readNonNegative(Params::TB2).value_or(TB2_);
        TC2_    = reader.readNonNegative(Params::TC2).value_or(TC2_);
        TUB1_   = reader.readNonNegative(Params::TUB1).value_or(TUB1_);
        TUC1_   = reader.readNonNegative(Params::TUC1).value_or(TUC1_);
        TUB2_   = reader.readNonNegative(Params::TUB2).value_or(TUB2_);
        TUC2_   = reader.readNonNegative(Params::TUC2).value_or(TUC2_);
        TOB1_   = reader.readNonNegative(Params::TOB1).value_or(TOB1_);
        TOC1_   = reader.readNonNegative(Params::TOC1).value_or(TOC1_);
        TOB2_   = reader.readNonNegative(Params::TOB2).value_or(TOB2_);
        TOC2_   = reader.readNonNegative(Params::TOC2).value_or(TOC2_);
        VRmax_  = reader.readReal(Params::VRmax).value_or(VRmax_);
        VRmin_  = reader.readReal(Params::VRmin).value_or(VRmin_);
        VRSmax_ = reader.readReal(Params::VRSmax).value_or(VRSmax_);
        VRSmin_ = reader.readReal(Params::VRSmin).value_or(VRSmin_);
        TE_     = reader.readNonNegative(Params::TE).value_or(TE_);
        KC_     = reader.readNonNegative(Params::KC).value_or(KC_);
        Kd_     = reader.readReal(Params::Kd).value_or(Kd_);
        Ke_     = reader.readReal(Params::Ke).value_or(Ke_);
        Vfemax_ = reader.readReal(Params::Vfemax).value_or(Vfemax_);
        E1_     = reader.readReal(Params::E1).value_or(E1_);
        SE1_    = reader.readReal(Params::SE1).value_or(SE1_);
        E2_     = reader.readReal(Params::E2).value_or(E2_);
        SE2_    = reader.readReal(Params::SE2).value_or(SE2_);
        SW1_    = reader.readInteger(Params::SW1).value_or(SW1_);
        Kp_     = reader.readNonNegative(Params::Kp).value_or(Kp_);
        ThetaP_ = reader.readReal(Params::ThetaP).value_or(ThetaP_);
        KI_     = reader.readNonNegative(Params::KI).value_or(KI_);
        XL_     = reader.readReal(Params::XL).value_or(XL_);
        KC1_    = reader.readNonNegative(Params::KC1).value_or(KC1_);
        VbMax1_ = reader.readReal(Params::VbMax1).value_or(VbMax1_);
        KI2_    = reader.readNonNegative(Params::KI2).value_or(KI2_);
        KC2_    = reader.readNonNegative(Params::KC2).value_or(KC2_);
        VbMax2_ = reader.readReal(Params::VbMax2).value_or(VbMax2_);
        SWEXC_  = reader.readInteger(Params::SWEXC).value_or(SWEXC_);
        TEXC_   = reader.readNonNegative(Params::TEXC).value_or(TEXC_);
        KEXC_   = reader.readReal(Params::KEXC).value_or(KEXC_);
        KCR_    = reader.readNonNegative(Params::KCR).value_or(KCR_);
        Tf1_    = reader.readNonNegative(Params::Tf1).value_or(Tf1_);
        Tf2_    = reader.readNonNegative(Params::Tf2).value_or(Tf2_);
        KVFE_   = reader.readReal(Params::KVFE).value_or(KVFE_);
        KLIM_   = reader.readNonNegative(Params::KLIM).value_or(KLIM_);
        Vfelim_ = reader.readReal(Params::Vfelim).value_or(Vfelim_);
        Vemin_  = reader.readReal(Params::Vemin).value_or(Vemin_);
        Spdmlt_ = reader.readBool(Params::Spdmlt).value_or(Spdmlt_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Ac10c<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[EFD]; });
        monitor_->set(Variable::ve, [this]
                      { return y_.getData()[VE]; });
        monitor_->set(Variable::efe, [this]
                      { return y_.getData()[EFE]; });
        monitor_->set(Variable::vfe, [this]
                      { return y_.getData()[VFE]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[VR]; });
        monitor_->set(Variable::vr1, [this]
                      { return y_.getData()[VR1]; });
        monitor_->set(Variable::vr2, [this]
                      { return y_.getData()[VR2]; });
        monitor_->set(Variable::vb1, [this]
                      { return y_.getData()[VB1]; });
        monitor_->set(Variable::vb2, [this]
                      { return y_.getData()[VB2]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Ac10c<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<AC10C_MANIFEST>({&Tr_, &TB1_, &TC1_, &TB2_, &TUB1_, &TUC1_, &TUB2_, &TOB1_, &TOC1_, &TOB2_, &TE_, &TEXC_, &Tf2_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        std::tie(SA_, SB_) = saturationCoefficients(E1_, SE1_, E2_, SE2_);

        if (UEL_ == static_cast<IdxT>(1))
        {
          uel1_ = ONE<RealT>;
        }
        if (UEL_ == static_cast<IdxT>(2))
        {
          uel2_ = ONE<RealT>;
        }
        if (UEL_ == static_cast<IdxT>(3))
        {
          uel3_ = ONE<RealT>;
        }
        if (OEL_ == static_cast<IdxT>(1))
        {
          oel1_ = ONE<RealT>;
        }
        if (OEL_ == static_cast<IdxT>(2))
        {
          oel2_ = ONE<RealT>;
        }
        if (OEL_ == static_cast<IdxT>(3))
        {
          oel3_ = ONE<RealT>;
        }
        if (SCL_ == static_cast<IdxT>(1))
        {
          scl1_ = ONE<RealT>;
        }
        if (SCL_ == static_cast<IdxT>(2))
        {
          scl2_ = ONE<RealT>;
        }
        if (SCL_ == static_cast<IdxT>(3))
        {
          scl3_ = ONE<RealT>;
        }
        if (VOS_ == static_cast<IdxT>(1))
        {
          vos1_ = ONE<RealT>;
        }
        if (VOS_ == static_cast<IdxT>(2))
        {
          vos2_ = ONE<RealT>;
        }
        if (VOS_ == static_cast<IdxT>(3))
        {
          vos3_ = ONE<RealT>;
        }
        if (SW1_ == static_cast<IdxT>(1))
        {
          src_on_ = ONE<RealT>;
        }
        const RealT theta = ThetaP_ * std::numbers::pi_v<RealT> / static_cast<RealT>(180.0);
        gvr_              = src_on_ * Kp_ * std::cos(theta);
        gvi_              = src_on_ * Kp_ * std::sin(theta);
        gir_              = src_on_ * KI_ + gvr_ * XL_;
        gii_              = gvi_ * XL_;
        gdc_              = Kp_ - src_on_ * Kp_;
        lim_n_            = (VRmax_ - VRmin_) * TB1_ / TC1_;
        lim_u_            = (VRmax_ - VRmin_) * TUB1_ / TUC1_;
        lim_o_            = (VRmax_ - VRmin_) * TOB1_ / TOC1_;
        lim_p_            = (VRSmax_ - VRSmin_) * TB1_ / TC1_;
        if (SWEXC_ == static_cast<IdxT>(1))
        {
          exc_on_ = ONE<RealT>;
        }
        if (KCR_ > ZERO<RealT>)
        {
          cr_on_ = ONE<RealT>;
        }
        if (KLIM_ > ZERO<RealT>)
        {
          fl_on_ = ONE<RealT>;
        }
        if (KCR_ + KLIM_ > ZERO<RealT>)
        {
          ss_on_ = ONE<RealT>;
        }
        vi_min_ = static_cast<RealT>(0.001);
        t_lim_  = static_cast<RealT>(0.001);
        if (Spdmlt_)
        {
          spd_on_ = ONE<RealT>;
        }
      }

    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
