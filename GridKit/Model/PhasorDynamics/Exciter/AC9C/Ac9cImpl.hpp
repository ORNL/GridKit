/**
 * @file Ac9cImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the AC9C exciter model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <numbers>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/AC9C/Ac9c.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/AC9C/Ac9cData.hpp>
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
       * @brief Construct a AC9C exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Ac9c<scalar_type, index_type>::Ac9c(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Ac9cInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Ac9cExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Ac9cCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Ac9c<scalar_type, index_type>::~Ac9c() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Ac9c<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Ac9cSignalOutputs::efd>())
        {
          port.link(&y[EFD], &indices[EFD]);
        }
        return 0;
      }

      /**
       * @brief Validate the AC9C configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Ac9c<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Ac9c");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Kpr_ != ZERO<RealT> || Kir_ != ZERO<RealT>, "Kpr and Kir must not both be zero");
        checks.check(KPA_ != ZERO<RealT> || KIA_ != ZERO<RealT>, "KPA and KIA must not both be zero");
        checks.check(Ka_ > ZERO<RealT>, "Ka must be positive");
        checks.check(KP_ > ZERO<RealT>, "KP must be positive");
        checks.check(VbMax1_ > ZERO<RealT>, "VbMax1 must be positive");
        checks.check(Vpidmin_ < Vpidmax_, "Vpidmin must be less than Vpidmax");
        checks.check(VaMin_ < VaMax_, "VaMin must be less than VaMax");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(VFWmin_ < VFWmax_, "VFWmin must be less than VFWmax");
        checks.check(Vlim2_ < Vlim1_, "Vlim2 must be less than Vlim1");
        checks.check(OEL_ >= static_cast<IdxT>(0) && OEL_ <= static_cast<IdxT>(2), "OEL must be 0, 1, or 2");
        checks.check(UEL_ >= static_cast<IdxT>(0) && UEL_ <= static_cast<IdxT>(2), "UEL must be 0, 1, or 2");
        checks.check(SCL_ >= static_cast<IdxT>(0) && SCL_ <= static_cast<IdxT>(2), "SCL must be 0, 1, or 2");
        checks.check(SW1_ >= static_cast<IdxT>(1) && SW1_ <= static_cast<IdxT>(2), "SW1 must be 1 or 2");
        checks.check((KC_ == ZERO<RealT> && Kd_ == ZERO<RealT>) || ports_.in.template get<Ac9cSignalInputs::ifd>().connected(), "ifd signal is required when KC or Kd is nonzero");
        checks.check((gir_ == ZERO<RealT> && gii_ == ZERO<RealT> && KI2_ == ZERO<RealT>) || (ports_.in.template get<Ac9cSignalInputs::ir>().connected() && ports_.in.template get<Ac9cSignalInputs::ii>().connected()), "ir and ii signals are required when a source depends on the terminal current");
        checks.check(!Spdmlt_ || ports_.in.template get<Ac9cSignalInputs::speed>().connected(), "speed signal is required when Spdmlt is enabled");

        const bool sb_disabled = SE1_ == ZERO<RealT> && SE2_ == ZERO<RealT>;
        const bool sb_ordered  = (E2_ > E1_ && SE2_ > SE1_) || (E2_ < E1_ && SE2_ < SE1_);
        checks.check(SE1_ >= ZERO<RealT> && SE2_ >= ZERO<RealT>, "SE1 and SE2 must be non-negative");
        checks.check(sb_disabled || (E1_ > ZERO<RealT> && E2_ > ZERO<RealT> && sb_ordered), "E1/E2 must be positive and ordered consistently with SE1/SE2");
        checks.check(ports_.out.template get<Ac9cSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Ac9c<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Ac9c: cannot initialize with invalid configuration\n";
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
        const ScalarT ve{ve_};
        const ScalarT ifd{ifd_};
        const ScalarT ir{this->toComponentBase(ir_)};
        const ScalarT ii{this->toComponentBase(ii_)};
        const ScalarT vref{vref_};
        const ScalarT vs{vs_};
        const ScalarT vuel{vuel_};
        const ScalarT voel{voel_};
        const ScalarT vscl{vscl_};

        if (ports_.in.template get<Ac9cSignalInputs::vuel>().connected())
        {
          vuel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Ac9cSignalInputs::voel>().connected())
        {
          voel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Ac9cSignalInputs::vscluel>().connected())
        {
          vscluel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Ac9cSignalInputs::vscloel>().connected())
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
        const ScalarT vf   = KF_ * vfe;
        const ScalarT ev   = vref + vs + uel1_ * vuel + oel1_ * voel + scl1_ * vscl - ec;
        const ScalarT vavr = (vfe - vb2) / (Ka_ * vb1);

        ScalarT vlv{ZERO<RealT>};
        if (KIA_ == ZERO<RealT>)
        {
          vlv = vavr / KPA_;
        }

        const ScalarT vpid = vlv + vf;

        y[VE]    = ve_;
        y[VC]    = ec;
        y[XD]    = ev;
        y[XR]    = vpid - Kpr_ * ev;
        y[VR]    = std::clamp(static_cast<RealT>(Ka_ * vavr), Vrmin_, Vrmax_);
        y[XA]    = vavr - KPA_ * vlv;
        y[VF]    = vf;
        y[VPID]  = vpid;
        y[VAVR]  = vavr;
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
      int Ac9c<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VE] = true;
        tag_[VC] = true;
        tag_[XD] = true;
        tag_[XR] = true;
        tag_[VR] = true;
        tag_[XA] = true;
        tag_[VF] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Ac9c<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VREAL]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Ac9c<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VREAL]        = bus->Vr();
        w[VIMAG]        = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Ac9c<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Ac9c<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Ac9c<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT ve    = y[VE];
        const ScalarT vc    = y[VC];
        const ScalarT xd    = y[XD];
        const ScalarT xr    = y[XR];
        const ScalarT vr    = y[VR];
        const ScalarT xa    = y[XA];
        const ScalarT vf    = y[VF];
        const ScalarT vpid  = y[VPID];
        const ScalarT vavr  = y[VAVR];
        const ScalarT vb1   = y[VB1];
        const ScalarT vb2   = y[VB2];
        const ScalarT efe   = y[EFE];
        const ScalarT vfe   = y[VFE];
        const ScalarT vrect = y[VRECT];
        const ScalarT efd   = y[EFD];

        const ScalarT ve_dot = yp[VE];
        const ScalarT vc_dot = yp[VC];
        const ScalarT xd_dot = yp[XD];
        const ScalarT xr_dot = yp[XR];
        const ScalarT vr_dot = yp[VR];
        const ScalarT xa_dot = yp[XA];
        const ScalarT vf_dot = yp[VF];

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

        const ScalarT ev     = vref + vs + uel1_ * vuel + oel1_ * voel + scl1_ * vscl - vc;
        const ScalarT upid   = Kpr_ * ev + xr + Kdr_ / Tdr_ * (ev - xd);
        const ScalarT eif    = vpid - vf;
        const ScalarT vh     = eif + uel2_ * vuel_on_ * (Math::max(eif, vuel) - eif);
        const ScalarT vhv    = vh + scl2_ * vscluel_on_ * (Math::max(vh, vscluel) - vh);
        const ScalarT vl     = vhv + oel2_ * voel_on_ * (Math::min(vhv, voel) - vhv);
        const ScalarT vlv    = vl + scl2_ * vscloel_on_ * (Math::min(vl, vscloel) - vl);
        const ScalarT ua     = KPA_ * vlv + xa;
        const ScalarT ver1   = gvr_ * vtr - gvi_ * vti - gir_ * ii - gii_ * ir + gdc_;
        const ScalarT vei1   = gvr_ * vti + gvi_ * vtr + gir_ * ir - gii_ * ii;
        const ScalarT ve1    = std::sqrt(ver1 * ver1 + vei1 * vei1);
        const ScalarT vi     = std::sqrt(KI2_ * KI2_ * (ir * ir + ii * ii) + vi_min_ * vi_min_);
        const ScalarT vct    = vr * vb1;
        const ScalarT vfw    = Math::clamp(KFW_ * vfe, VFWmin_, VFWmax_);
        const ScalarT vstage = sct_on_ * vct + (ONE<RealT> - sct_on_) * (Math::above(vavr, Vlim1_) * vct - Math::below(vavr, Vlim2_) * vfw);

        f[VE]    = -ve_dot + awfe<ScalarT>(ve, vfe, (efe - vfe) / Te_, Vemin_, Vfemax_);
        f[VC]    = -vc_dot + (ec - vc) / Tr_;
        f[XD]    = -xd_dot + (ev - xd) / Tdr_;
        f[XR]    = -xr_dot + Math::antiwindup(upid, Kir_ * ev, Vpidmin_, Vpidmax_);
        f[VR]    = -vr_dot + Math::antiwindup(vr, (Ka_ * vavr - vr) / Ta_, Vrmin_, Vrmax_);
        f[XA]    = -xa_dot + Math::antiwindup(ua, KIA_ * vlv, VaMin_, VaMax_);
        f[VF]    = -vf_dot + (KF_ * vfe - vf) / Tf_;
        f[VPID]  = -vpid + Math::clamp(upid, Vpidmin_, Vpidmax_);
        f[VAVR]  = -vavr + Math::clamp(ua, VaMin_, VaMax_);
        f[VB1]   = -vb1 + Math::min(ve1 * rectifier(KC1_ * vfe / ve1), VbMax1_);
        f[VB2]   = -vb2 + Math::min(vi * rectifier(KC2_ * vfe / vi), VbMax2_);
        f[EFE]   = -efe + vstage + vb2;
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
      void Ac9c<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Ac9c");
        const Model::ParameterReader    reader(data, "Ac9c");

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

        mva_     = reader.readReal(Params::mva).value_or(mva_);
        OEL_     = reader.readInteger(Params::OEL).value_or(OEL_);
        UEL_     = reader.readInteger(Params::UEL).value_or(UEL_);
        SCL_     = reader.readInteger(Params::SCL).value_or(SCL_);
        SW1_     = reader.readInteger(Params::SW1).value_or(SW1_);
        Tr_      = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Kpr_     = reader.readReal(Params::Kpr).value_or(Kpr_);
        Kir_     = reader.readReal(Params::Kir).value_or(Kir_);
        Kdr_     = reader.readReal(Params::Kdr).value_or(Kdr_);
        Tdr_     = reader.readNonNegative(Params::Tdr).value_or(Tdr_);
        Vpidmax_ = reader.readReal(Params::Vpidmax).value_or(Vpidmax_);
        Vpidmin_ = reader.readReal(Params::Vpidmin).value_or(Vpidmin_);
        KPA_     = reader.readReal(Params::KPA).value_or(KPA_);
        KIA_     = reader.readReal(Params::KIA).value_or(KIA_);
        VaMax_   = reader.readReal(Params::VaMax).value_or(VaMax_);
        VaMin_   = reader.readReal(Params::VaMin).value_or(VaMin_);
        Ka_      = reader.readReal(Params::Ka).value_or(Ka_);
        Ta_      = reader.readNonNegative(Params::Ta).value_or(Ta_);
        Vrmax_   = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_   = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        KF_      = reader.readReal(Params::KF).value_or(KF_);
        Tf_      = reader.readNonNegative(Params::Tf).value_or(Tf_);
        KFW_     = reader.readReal(Params::KFW).value_or(KFW_);
        VFWmax_  = reader.readReal(Params::VFWmax).value_or(VFWmax_);
        VFWmin_  = reader.readReal(Params::VFWmin).value_or(VFWmin_);
        SCT_     = reader.readInteger(Params::SCT).value_or(SCT_);
        KC_      = reader.readNonNegative(Params::KC).value_or(KC_);
        Kd_      = reader.readReal(Params::Kd).value_or(Kd_);
        Ke_      = reader.readReal(Params::Ke).value_or(Ke_);
        Te_      = reader.readNonNegative(Params::Te).value_or(Te_);
        Vfemax_  = reader.readReal(Params::Vfemax).value_or(Vfemax_);
        Vemin_   = reader.readReal(Params::Vemin).value_or(Vemin_);
        E1_      = reader.readReal(Params::E1).value_or(E1_);
        SE1_     = reader.readReal(Params::SE1).value_or(SE1_);
        E2_      = reader.readReal(Params::E2).value_or(E2_);
        SE2_     = reader.readReal(Params::SE2).value_or(SE2_);
        KP_      = reader.readNonNegative(Params::KP).value_or(KP_);
        KI1_     = reader.readNonNegative(Params::KI1).value_or(KI1_);
        KI2_     = reader.readNonNegative(Params::KI2).value_or(KI2_);
        KC1_     = reader.readNonNegative(Params::KC1).value_or(KC1_);
        KC2_     = reader.readNonNegative(Params::KC2).value_or(KC2_);
        XL_      = reader.readReal(Params::XL).value_or(XL_);
        ThetaP_  = reader.readReal(Params::ThetaP).value_or(ThetaP_);
        VbMax1_  = reader.readReal(Params::VbMax1).value_or(VbMax1_);
        VbMax2_  = reader.readReal(Params::VbMax2).value_or(VbMax2_);
        Vlim1_   = reader.readReal(Params::Vlim1).value_or(Vlim1_);
        Vlim2_   = reader.readReal(Params::Vlim2).value_or(Vlim2_);
        Spdmlt_  = reader.readBool(Params::Spdmlt).value_or(Spdmlt_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Ac9c<scalar_type, index_type>::initializeMonitor()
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
        monitor_->set(Variable::vpid, [this]
                      { return y_.getData()[VPID]; });
        monitor_->set(Variable::vavr, [this]
                      { return y_.getData()[VAVR]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[VR]; });
        monitor_->set(Variable::vb1, [this]
                      { return y_.getData()[VB1]; });
        monitor_->set(Variable::vb2, [this]
                      { return y_.getData()[VB2]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Ac9c<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<AC9C_MANIFEST>({&Tr_, &Tdr_, &Ta_, &Tf_, &Te_});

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
        if (OEL_ == static_cast<IdxT>(1))
        {
          oel1_ = ONE<RealT>;
        }
        if (OEL_ == static_cast<IdxT>(2))
        {
          oel2_ = ONE<RealT>;
        }
        if (SCL_ == static_cast<IdxT>(1))
        {
          scl1_ = ONE<RealT>;
        }
        if (SCL_ == static_cast<IdxT>(2))
        {
          scl2_ = ONE<RealT>;
        }
        if (SW1_ == static_cast<IdxT>(1))
        {
          src_on_ = ONE<RealT>;
        }
        const RealT theta = ThetaP_ * std::numbers::pi_v<RealT> / static_cast<RealT>(180.0);
        gvr_              = src_on_ * KP_ * std::cos(theta);
        gvi_              = src_on_ * KP_ * std::sin(theta);
        gir_              = src_on_ * KI1_ + gvr_ * XL_;
        gii_              = gvi_ * XL_;
        gdc_              = KP_ - src_on_ * KP_;
        if (SCT_ != static_cast<IdxT>(0))
        {
          sct_on_ = ONE<RealT>;
        }
        vi_min_ = static_cast<RealT>(0.001);
        if (Spdmlt_)
        {
          spd_on_ = ONE<RealT>;
        }
      }

    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
