/**
 * @file Ac7cImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the AC7C exciter model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <numbers>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/AC7C/Ac7c.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/AC7C/Ac7cData.hpp>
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
       * @brief Construct a AC7C exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Ac7c<scalar_type, index_type>::Ac7c(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Ac7cInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Ac7cExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Ac7cCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Ac7c<scalar_type, index_type>::~Ac7c() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Ac7c<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Ac7cSignalOutputs::efd>())
        {
          port.link(&y[EFD], &indices[EFD]);
        }
        return 0;
      }

      /**
       * @brief Validate the AC7C configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Ac7c<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Ac7c");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Kpr_ != ZERO<RealT> || Kir_ != ZERO<RealT>, "Kpr and Kir must not both be zero");
        checks.check(Kpa_ != ZERO<RealT> || Kia_ != ZERO<RealT>, "Kpa and Kia must not both be zero");
        checks.check(Kp_ > ZERO<RealT>, "Kp must be positive");
        checks.check(Vbmax_ > ZERO<RealT>, "Vbmax must be positive");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(VaMin_ < VaMax_, "VaMin must be less than VaMax");
        checks.check(OEL_ >= static_cast<IdxT>(0) && OEL_ <= static_cast<IdxT>(4), "OEL must be 0, 1, 2, 3, or 4");
        checks.check(UEL_ >= static_cast<IdxT>(0) && UEL_ <= static_cast<IdxT>(3), "UEL must be 0, 1, 2, or 3");
        checks.check(SCL_ >= static_cast<IdxT>(0) && SCL_ <= static_cast<IdxT>(3), "SCL must be 0, 1, 2, or 3");
        checks.check(VOS_ >= static_cast<IdxT>(0) && VOS_ <= static_cast<IdxT>(2), "VOS must be 0, 1, or 2");
        checks.check(SW1_ >= static_cast<IdxT>(1) && SW1_ <= static_cast<IdxT>(2), "SW1 must be 1 or 2");
        checks.check(SW2_ >= static_cast<IdxT>(1) && SW2_ <= static_cast<IdxT>(2), "SW2 must be 1 or 2");
        checks.check(SW2_ == static_cast<IdxT>(1) || Kr_ > ZERO<RealT>, "Kr must be positive when SW2 is 2");
        checks.check((KC_ == ZERO<RealT> && Kd_ == ZERO<RealT>) || ports_.in.template get<Ac7cSignalInputs::ifd>().connected(), "ifd signal is required when KC or Kd is nonzero");
        checks.check((gir_ == ZERO<RealT> && gii_ == ZERO<RealT>) || (ports_.in.template get<Ac7cSignalInputs::ir>().connected() && ports_.in.template get<Ac7cSignalInputs::ii>().connected()), "ir and ii signals are required when the source depends on the terminal current");
        checks.check(!Spdmlt_ || ports_.in.template get<Ac7cSignalInputs::speed>().connected(), "speed signal is required when Spdmlt is enabled");

        const bool sb_disabled = SE1_ == ZERO<RealT> && SE2_ == ZERO<RealT>;
        const bool sb_ordered  = (E2_ > E1_ && SE2_ > SE1_) || (E2_ < E1_ && SE2_ < SE1_);
        checks.check(SE1_ >= ZERO<RealT> && SE2_ >= ZERO<RealT>, "SE1 and SE2 must be non-negative");
        checks.check(sb_disabled || (E1_ > ZERO<RealT> && E2_ > ZERO<RealT> && sb_ordered), "E1/E2 must be positive and ordered consistently with SE1/SE2");
        checks.check(ports_.out.template get<Ac7cSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Ac7c<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Ac7c: cannot initialize with invalid configuration\n";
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

        if (ports_.in.template get<Ac7cSignalInputs::vuel>().connected())
        {
          vuel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Ac7cSignalInputs::voel>().connected())
        {
          voel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Ac7cSignalInputs::vscluel>().connected())
        {
          vscluel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Ac7cSignalInputs::vscloel>().connected())
        {
          vscloel_on_ = ONE<RealT>;
        }

        const ScalarT vfe  = Ke_ * ve + SB_ * Math::qramp(ve - SA_) + Kd_ * ifd;
        const ScalarT vei1 = gvr_ * vti + gvi_ * vtr + gir_ * ir - gii_ * ii;
        const ScalarT ver1 = gvr_ * vtr - gvi_ * vti - gir_ * ii - gii_ * ir + gdc_;
        const ScalarT ve1  = std::sqrt(ver1 * ver1 + vei1 * vei1);
        const ScalarT vb   = Math::min(ve1 * rectifier(KC1_ * vfe / ve1), Vbmax_);
        const ScalarT esum = vref + vos1_ * vs + uel1_ * vuel + oel1_ * voel + scl1_ * vscl - ec;
        const ScalarT vh1  = esum + uel2_ * vuel_on_ * (Math::max(esum, vuel) - esum);
        const ScalarT vhc  = ec + vh1 + scl2_ * vscluel_on_ * (Math::max(vh1, vscluel) - vh1);
        const ScalarT vhv1 = vhc - ec;
        const ScalarT vps  = vhv1 + vos2_ * vs;
        const ScalarT vl1  = vps + oel2_ * voel_on_ * (Math::min(vps, voel) - vps);
        const ScalarT ev   = vl1 + scl2_ * vscloel_on_ * (Math::min(vl1, vscloel) - vl1);
        const ScalarT vsup = sup_on_ * vb + (ONE<RealT> - sup_on_) * Kr_ * efd;
        const ScalarT vlva = vfe / vsup;

        ScalarT amplifier_error{ZERO<RealT>};
        if (Kia_ == ZERO<RealT>)
        {
          amplifier_error = vlva / Kpa_;
        }

        const ScalarT vlv2 = amplifier_error + KF1_ * efd + KF2_ * vfe;

        y[VE]    = ve_;
        y[VC]    = ec;
        y[XR]    = vlv2 - Kpr_ * ev;
        y[XD]    = ev;
        y[XF]    = vfe;
        y[XA]    = vlva - Kpa_ * amplifier_error;
        y[VHC]   = vhc;
        y[UPID]  = vlv2;
        y[VPID]  = vlv2;
        y[VHV2]  = vlv2;
        y[VA]    = vlva;
        y[VB]    = vb;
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
      int Ac7c<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VE] = true;
        tag_[VC] = true;
        tag_[XR] = true;
        tag_[XD] = true;
        tag_[XF] = true;
        tag_[XA] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Ac7c<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VR]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Ac7c<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Ac7c<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Ac7c<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Ac7c<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT ve    = y[VE];
        const ScalarT vc    = y[VC];
        const ScalarT xr    = y[XR];
        const ScalarT xd    = y[XD];
        const ScalarT xf    = y[XF];
        const ScalarT xa    = y[XA];
        const ScalarT vhc   = y[VHC];
        const ScalarT upid  = y[UPID];
        const ScalarT vpid  = y[VPID];
        const ScalarT vhv2  = y[VHV2];
        const ScalarT va    = y[VA];
        const ScalarT vb    = y[VB];
        const ScalarT efe   = y[EFE];
        const ScalarT vfe   = y[VFE];
        const ScalarT vrect = y[VRECT];
        const ScalarT efd   = y[EFD];

        const ScalarT ve_dot = yp[VE];
        const ScalarT vc_dot = yp[VC];
        const ScalarT xr_dot = yp[XR];
        const ScalarT xd_dot = yp[XD];
        const ScalarT xf_dot = yp[XF];
        const ScalarT xa_dot = yp[XA];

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

        const ScalarT ec  = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);
        const ScalarT vtr = w[VR];
        const ScalarT vti = w[VI];

        const ScalarT vf   = KF3_ / Tf_ * (vfe - xf);
        const ScalarT esum = vref + vos1_ * vs + uel1_ * vuel + oel1_ * voel + scl1_ * vscl - vc - vf;
        const ScalarT vh1  = esum + uel2_ * vuel_on_ * (Math::max(esum, vuel) - esum);
        const ScalarT vhv1 = vhc - vc;
        const ScalarT vps  = vhv1 + vos2_ * vs;
        const ScalarT vl1  = vps + oel2_ * voel_on_ * (Math::min(vps, voel) - vps);
        const ScalarT ev   = vl1 + scl2_ * vscloel_on_ * (Math::min(vl1, vscloel) - vl1);
        const ScalarT vh2  = vpid + uel3_ * vuel_on_ * (Math::max(vpid, vuel) - vpid);
        const ScalarT vl2  = vhv2 + oel3_ * voel_on_ * (Math::min(vhv2, voel) - vhv2);
        const ScalarT vlv2 = vl2 + scl3_ * vscloel_on_ * (Math::min(vl2, vscloel) - vl2);
        const ScalarT ea   = vlv2 - KF1_ * efd - KF2_ * vfe;
        const ScalarT ua   = Kpa_ * ea + xa;
        const ScalarT vlva = va + oel4_ * voel_on_ * (Math::min(va, voel) - va);
        const ScalarT ver1 = gvr_ * vtr - gvi_ * vti - gir_ * ii - gii_ * ir + gdc_;
        const ScalarT vei1 = gvr_ * vti + gvi_ * vtr + gir_ * ir - gii_ * ii;
        const ScalarT ve1  = std::sqrt(ver1 * ver1 + vei1 * vei1);
        const ScalarT vsup = sup_on_ * vb + (ONE<RealT> - sup_on_) * Kr_ * efd;

        f[VE]    = -ve_dot + awfe<ScalarT>(ve, vfe, (efe - vfe) / Te_, Vemin_, Vfemax_);
        f[VC]    = -vc_dot + (ec - vc) / Tr_;
        f[XR]    = -xr_dot + Math::antiwindup(upid, Kir_ * ev, Vrmin_, Vrmax_);
        f[XD]    = -xd_dot + (ev - xd) / Tdr_;
        f[XF]    = -xf_dot + (vfe - xf) / Tf_;
        f[XA]    = -xa_dot + Math::antiwindup(ua, Kia_ * ea, VaMin_, VaMax_);
        f[VHC]   = -vhc + vc + vh1 + scl2_ * vscluel_on_ * (Math::max(vh1, vscluel) - vh1);
        f[UPID]  = -upid + Kpr_ * ev + xr + Kdr_ / Tdr_ * (ev - xd);
        f[VPID]  = -vpid + Math::clamp(upid, Vrmin_, Vrmax_);
        f[VHV2]  = -vhv2 + vh2 + scl3_ * vscluel_on_ * (Math::max(vh2, vscluel) - vh2);
        f[VA]    = -va + Math::clamp(ua, VaMin_, VaMax_);
        f[VB]    = -vb + Math::min(ve1 * rectifier(KC1_ * vfe / ve1), Vbmax_);
        f[EFE]   = -efe + Math::max(vsup * vlva, -Kl_ * vfe);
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
      void Ac7c<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Ac7c");
        const Model::ParameterReader    reader(data, "Ac7c");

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
        SCL_    = reader.readInteger(Params::SCL).value_or(SCL_);
        VOS_    = reader.readInteger(Params::VOS).value_or(VOS_);
        SW1_    = reader.readInteger(Params::SW1).value_or(SW1_);
        SW2_    = reader.readInteger(Params::SW2).value_or(SW2_);
        Tr_     = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Kpr_    = reader.readReal(Params::Kpr).value_or(Kpr_);
        Kir_    = reader.readReal(Params::Kir).value_or(Kir_);
        Kdr_    = reader.readReal(Params::Kdr).value_or(Kdr_);
        Tdr_    = reader.readNonNegative(Params::Tdr).value_or(Tdr_);
        Vrmax_  = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_  = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Kpa_    = reader.readReal(Params::Kpa).value_or(Kpa_);
        Kia_    = reader.readReal(Params::Kia).value_or(Kia_);
        VaMax_  = reader.readReal(Params::VaMax).value_or(VaMax_);
        VaMin_  = reader.readReal(Params::VaMin).value_or(VaMin_);
        Kp_     = reader.readNonNegative(Params::Kp).value_or(Kp_);
        Kl_     = reader.readNonNegative(Params::Kl).value_or(Kl_);
        KF1_    = reader.readReal(Params::KF1).value_or(KF1_);
        KF2_    = reader.readReal(Params::KF2).value_or(KF2_);
        KF3_    = reader.readReal(Params::KF3).value_or(KF3_);
        Tf_     = reader.readNonNegative(Params::Tf).value_or(Tf_);
        KC_     = reader.readNonNegative(Params::KC).value_or(KC_);
        Kd_     = reader.readReal(Params::Kd).value_or(Kd_);
        Ke_     = reader.readReal(Params::Ke).value_or(Ke_);
        Te_     = reader.readNonNegative(Params::Te).value_or(Te_);
        Vfemax_ = reader.readReal(Params::Vfemax).value_or(Vfemax_);
        Vemin_  = reader.readReal(Params::Vemin).value_or(Vemin_);
        E1_     = reader.readReal(Params::E1).value_or(E1_);
        SE1_    = reader.readReal(Params::SE1).value_or(SE1_);
        E2_     = reader.readReal(Params::E2).value_or(E2_);
        SE2_    = reader.readReal(Params::SE2).value_or(SE2_);
        Ki_     = reader.readNonNegative(Params::Ki).value_or(Ki_);
        XL_     = reader.readReal(Params::XL).value_or(XL_);
        ThetaP_ = reader.readReal(Params::ThetaP).value_or(ThetaP_);
        KC1_    = reader.readNonNegative(Params::KC1).value_or(KC1_);
        Vbmax_  = reader.readReal(Params::Vbmax).value_or(Vbmax_);
        Kr_     = reader.readReal(Params::Kr).value_or(Kr_);
        Spdmlt_ = reader.readBool(Params::Spdmlt).value_or(Spdmlt_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Ac7c<scalar_type, index_type>::initializeMonitor()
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
        monitor_->set(Variable::va, [this]
                      { return y_.getData()[VA]; });
        monitor_->set(Variable::vb, [this]
                      { return y_.getData()[VB]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Ac7c<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<AC7C_MANIFEST>({&Tr_, &Tdr_, &Tf_, &Te_});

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
        if (OEL_ == static_cast<IdxT>(4))
        {
          oel4_ = ONE<RealT>;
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
        if (SW1_ == static_cast<IdxT>(1))
        {
          src_on_ = ONE<RealT>;
        }
        const RealT theta = ThetaP_ * std::numbers::pi_v<RealT> / static_cast<RealT>(180.0);
        gvr_              = src_on_ * Kp_ * std::cos(theta);
        gvi_              = src_on_ * Kp_ * std::sin(theta);
        gir_              = src_on_ * Ki_ + gvr_ * XL_;
        gii_              = gvi_ * XL_;
        gdc_              = Kp_ - src_on_ * Kp_;
        if (SW2_ == static_cast<IdxT>(1))
        {
          sup_on_ = ONE<RealT>;
        }
        if (Spdmlt_)
        {
          spd_on_ = ONE<RealT>;
        }
      }

    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
