/**
 * @file Dc4cImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the DC4C exciter model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <numbers>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/DC4C/Dc4c.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/DC4C/Dc4cData.hpp>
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
       * @brief Construct a DC4C exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Dc4c<scalar_type, index_type>::Dc4c(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Dc4cInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Dc4cExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Dc4cCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Dc4c<scalar_type, index_type>::~Dc4c() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Dc4c<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Dc4cSignalOutputs::efd>())
        {
          port.link(&y[EFD], &indices[EFD]);
        }
        return 0;
      }

      /**
       * @brief Validate the DC4C configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Dc4c<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Dc4c");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(OEL_ >= static_cast<IdxT>(0) && OEL_ <= static_cast<IdxT>(2), "OEL must be 0, 1, or 2");
        checks.check(UEL_ >= static_cast<IdxT>(0) && UEL_ <= static_cast<IdxT>(2), "UEL must be 0, 1, or 2");
        checks.check(SCL_ >= static_cast<IdxT>(0) && SCL_ <= static_cast<IdxT>(2), "SCL must be 0, 1, or 2");
        checks.check(Ka_ > ZERO<RealT>, "Ka must be positive");
        checks.check(Kpr_ != ZERO<RealT> || Kir_ != ZERO<RealT>, "Kpr and Kir must not both be zero");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(SW1_ >= static_cast<IdxT>(1) && SW1_ <= static_cast<IdxT>(2), "SW1 must be 1 or 2");
        checks.check(Kp_ > ZERO<RealT> || (sw_on_ == ONE<RealT> && Ki_ > ZERO<RealT>), "Kp must be positive, or Ki when SW1 is 1");
        checks.check(Vbmax_ > ZERO<RealT>, "Vbmax must be positive");
        checks.check(sw_on_ == ZERO<RealT> || (ki_re_ == ZERO<RealT> && ki_im_ == ZERO<RealT>) || (ports_.in.template get<Dc4cSignalInputs::ir>().connected() && ports_.in.template get<Dc4cSignalInputs::ii>().connected()), "ir and ii signals are required when Ki or Kp and XL are nonzero");
        checks.check(!Spdmlt_ || ports_.in.template get<Dc4cSignalInputs::speed>().connected(), "speed signal is required when Spdmlt is enabled");

        const bool sb_disabled = SE1_ == ZERO<RealT> && SE2_ == ZERO<RealT>;
        const bool sb_ordered  = (E2_ > E1_ && SE2_ > SE1_) || (E2_ < E1_ && SE2_ < SE1_);
        checks.check(SE1_ >= ZERO<RealT> && SE2_ >= ZERO<RealT>, "SE1 and SE2 must be non-negative");
        checks.check(sb_disabled || (E1_ > ZERO<RealT> && E2_ > ZERO<RealT> && sb_ordered), "E1/E2 must be positive and ordered consistently with SE1/SE2");
        checks.check(ports_.out.template get<Dc4cSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Dc4c<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Dc4c: cannot initialize with invalid configuration\n";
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
        const ScalarT omega{speed_};
        const ScalarT ir{this->toComponentBase(ir_)};
        const ScalarT ii{this->toComponentBase(ii_)};
        const ScalarT vref{vref_};
        const ScalarT vs{vs_};
        const ScalarT vuel{vuel_};
        const ScalarT voel{voel_};
        const ScalarT vscl{vscl_};

        if (ports_.in.template get<Dc4cSignalInputs::vuel>().connected())
        {
          vuel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Dc4cSignalInputs::voel>().connected())
        {
          voel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Dc4cSignalInputs::vscluel>().connected())
        {
          vscluel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Dc4cSignalInputs::vscloel>().connected())
        {
          vscloel_on_ = ONE<RealT>;
        }

        const ScalarT ex   = efd / (ONE<RealT> + spd_on_ * omega);
        const ScalarT vfe  = Ke_ * ex + SB_ * Math::qramp(ex - SA_);
        const ScalarT vei  = kp_re_ * vti + kp_im_ * vtr + ki_re_ * ir - ki_im_ * ii;
        const ScalarT ver  = kp_re_ * vtr - kp_im_ * vti - ki_re_ * ii - ki_im_ * ir;
        const ScalarT ve   = std::sqrt(sw_on_ * (ver * ver + vei * vei) + (ONE<RealT> - sw_on_) * Kp_ * Kp_);
        const ScalarT vb   = Math::min(ve * rectifier(KC1_ * vfe / ve), Vbmax_);
        const ScalarT ev   = vref + vs + uel1_ * vuel + oel1_ * voel + scl1_ * vscl - ec;
        const ScalarT vr   = vfe / vb;
        const ScalarT vlv  = vr / Ka_;
        const ScalarT vl   = (Ka_ * vlv) / Ka_;
        const ScalarT vhv  = (Ka_ * vl) / Ka_;
        const ScalarT vh   = (Ka_ * vhv) / Ka_;
        const ScalarT vpid = (Ka_ * vh) / Ka_;

        y[EX]   = ex;
        y[VC]   = ec;
        y[XI]   = vpid - Kpr_ * ev;
        y[XD]   = ev;
        y[VR]   = vr;
        y[XF]   = ex;
        y[VPID] = vpid;
        y[VHV]  = vhv;
        y[VLV]  = vlv;
        y[VFE]  = vfe;
        y[VB]   = vb;
        y[EFD]  = efd_;

        w[OMEGA]   = ScalarT{speed_};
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
      int Dc4c<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[EX] = true;
        tag_[VC] = true;
        tag_[XI] = true;
        tag_[XD] = true;
        tag_[VR] = true;
        tag_[XF] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Dc4c<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VREAL]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Dc4c<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VREAL]        = bus->Vr();
        w[VIMAG]        = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Dc4c<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Dc4c<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Dc4c<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT ex   = y[EX];
        const ScalarT vc   = y[VC];
        const ScalarT xi   = y[XI];
        const ScalarT xd   = y[XD];
        const ScalarT vr   = y[VR];
        const ScalarT xf   = y[XF];
        const ScalarT vpid = y[VPID];
        const ScalarT vhv  = y[VHV];
        const ScalarT vlv  = y[VLV];
        const ScalarT vfe  = y[VFE];
        const ScalarT vb   = y[VB];
        const ScalarT efd  = y[EFD];

        const ScalarT ex_dot = yp[EX];
        const ScalarT vc_dot = yp[VC];
        const ScalarT xi_dot = yp[XI];
        const ScalarT xd_dot = yp[XD];
        const ScalarT vr_dot = yp[VR];
        const ScalarT xf_dot = yp[XF];

        const ScalarT omega   = w[OMEGA];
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

        const ScalarT vf   = Kf_ / Tf_ * (ex - xf);
        const ScalarT ev   = vref + vs + uel1_ * vuel + oel1_ * voel + scl1_ * vscl - vc - vf;
        const ScalarT upid = Kpr_ * ev + xi + KDR_ / TDR_ * (ev - xd);
        const ScalarT vh   = vpid + uel2_ * vuel_on_ * (Math::max(Ka_ * vpid, Ka_ * vuel) / Ka_ - vpid);
        const ScalarT vl   = vhv + oel2_ * voel_on_ * (Math::min(Ka_ * vhv, Ka_ * voel) / Ka_ - vhv);
        const ScalarT ver  = kp_re_ * vtr - kp_im_ * vti - ki_re_ * ii - ki_im_ * ir;
        const ScalarT vei  = kp_re_ * vti + kp_im_ * vtr + ki_re_ * ir - ki_im_ * ii;
        const ScalarT ve   = std::sqrt(sw_on_ * (ver * ver + vei * vei) + (ONE<RealT> - sw_on_) * Kp_ * Kp_);

        f[EX]   = -ex_dot + awmin<ScalarT>(ex, (vr * vb - vfe) / Te_, Vemin_);
        f[VC]   = -vc_dot + (ec - vc) / Tr_;
        f[XI]   = -xi_dot + Math::antiwindup(upid, Kir_ * ev, Vrmin_ / Ka_, Vrmax_ / Ka_);
        f[XD]   = -xd_dot + (ev - xd) / TDR_;
        f[VR]   = -vr_dot + Math::antiwindup(vr, (Ka_ * vlv - vr) / Ta_, Vrmin_, Vrmax_);
        f[XF]   = -xf_dot + (ex - xf) / Tf_;
        f[VPID] = -vpid + Math::clamp(upid, Vrmin_ / Ka_, Vrmax_ / Ka_);
        f[VHV]  = -vhv + vh + scl2_ * vscluel_on_ * (Math::max(Ka_ * vh, Ka_ * vscluel) / Ka_ - vh);
        f[VLV]  = -vlv + vl + scl2_ * vscloel_on_ * (Math::min(Ka_ * vl, Ka_ * vscloel) / Ka_ - vl);
        f[VFE]  = -vfe + Ke_ * ex + SB_ * Math::qramp(ex - SA_);
        f[VB]   = -vb + Math::min(ve * rectifier(KC1_ * vfe / ve), Vbmax_);
        f[EFD]  = -efd + (ONE<RealT> + spd_on_ * omega) * ex;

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
      void Dc4c<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Dc4c");
        const Model::ParameterReader    reader(data, "Dc4c");

        efd_     = initial_values.requireReal(InitialValue::efd);
        speed_   = initial_values.readReal(InitialValue::speed).value_or(speed_);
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
        SCL_    = reader.readInteger(Params::SCL).value_or(SCL_);
        SW1_    = reader.readInteger(Params::SW1).value_or(SW1_);
        Tr_     = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Kpr_    = reader.readReal(Params::Kpr).value_or(Kpr_);
        Kir_    = reader.readNonNegative(Params::Kir).value_or(Kir_);
        KDR_    = reader.readReal(Params::KDR).value_or(KDR_);
        TDR_    = reader.readNonNegative(Params::TDR).value_or(TDR_);
        Vrmax_  = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_  = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Ka_     = reader.readReal(Params::Ka).value_or(Ka_);
        Ta_     = reader.readNonNegative(Params::Ta).value_or(Ta_);
        Ke_     = reader.readReal(Params::Ke).value_or(Ke_);
        Te_     = reader.readNonNegative(Params::Te).value_or(Te_);
        Kf_     = reader.readReal(Params::Kf).value_or(Kf_);
        Tf_     = reader.readNonNegative(Params::Tf).value_or(Tf_);
        Vemin_  = reader.readReal(Params::Vemin).value_or(Vemin_);
        E1_     = reader.readReal(Params::E1).value_or(E1_);
        SE1_    = reader.readReal(Params::SE1).value_or(SE1_);
        E2_     = reader.readReal(Params::E2).value_or(E2_);
        SE2_    = reader.readReal(Params::SE2).value_or(SE2_);
        Kp_     = reader.readNonNegative(Params::Kp).value_or(Kp_);
        Ki_     = reader.readNonNegative(Params::Ki).value_or(Ki_);
        XL_     = reader.readReal(Params::XL).value_or(XL_);
        ThetaP_ = reader.readReal(Params::ThetaP).value_or(ThetaP_);
        KC1_    = reader.readNonNegative(Params::KC1).value_or(KC1_);
        Vbmax_  = reader.readReal(Params::Vbmax).value_or(Vbmax_);
        Spdmlt_ = reader.readBool(Params::Spdmlt).value_or(Spdmlt_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Dc4c<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[EFD]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[VR]; });
        monitor_->set(Variable::vpid, [this]
                      { return y_.getData()[VPID]; });
        monitor_->set(Variable::vb, [this]
                      { return y_.getData()[VB]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Dc4c<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<DC4C_MANIFEST>({&Tr_, &TDR_, &Ta_, &Te_, &Tf_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        std::tie(SA_, SB_) = saturationCoefficients(E1_, SE1_, E2_, SE2_);

        if (OEL_ == static_cast<IdxT>(1))
        {
          oel1_ = ONE<RealT>;
        }
        if (OEL_ == static_cast<IdxT>(2))
        {
          oel2_ = ONE<RealT>;
        }
        if (UEL_ == static_cast<IdxT>(1))
        {
          uel1_ = ONE<RealT>;
        }
        if (UEL_ == static_cast<IdxT>(2))
        {
          uel2_ = ONE<RealT>;
        }
        if (SCL_ == static_cast<IdxT>(1))
        {
          scl1_ = ONE<RealT>;
        }
        if (SCL_ == static_cast<IdxT>(2))
        {
          scl2_ = ONE<RealT>;
        }
        const RealT theta = ThetaP_ * std::numbers::pi_v<RealT> / static_cast<RealT>(180.0);
        kp_re_            = Kp_ * std::cos(theta);
        kp_im_            = Kp_ * std::sin(theta);
        ki_re_            = Ki_ + kp_re_ * XL_;
        ki_im_            = kp_im_ * XL_;
        if (SW1_ == static_cast<IdxT>(1))
        {
          sw_on_ = ONE<RealT>;
        }
        if (Spdmlt_)
        {
          spd_on_ = ONE<RealT>;
        }
      }

    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
