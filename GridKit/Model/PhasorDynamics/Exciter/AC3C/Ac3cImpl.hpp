/**
 * @file Ac3cImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the AC3C exciter model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/AC3C/Ac3c.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/AC3C/Ac3cData.hpp>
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
       * @brief Construct a AC3C exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Ac3c<scalar_type, index_type>::Ac3c(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Ac3cInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Ac3cExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Ac3cCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Ac3c<scalar_type, index_type>::~Ac3c() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Ac3c<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Ac3cSignalOutputs::efd>())
        {
          port.link(&y[EFD], &indices[EFD]);
        }
        return 0;
      }

      /**
       * @brief Validate the AC3C configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Ac3c<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Ac3c");

        bus_ports_.verify(checks, this->parent_);

        checks.check(Ka_ > ZERO<RealT>, "Ka must be positive");
        checks.check(Kr_ > ZERO<RealT>, "Kr must be positive");
        checks.check(Kpr_ != ZERO<RealT> || Kir_ != ZERO<RealT>, "Kpr and Kir must not both be zero");
        checks.check(VaMin_ < VaMax_, "VaMin must be less than VaMax");
        checks.check(Vpidmin_ < Vpidmax_, "Vpidmin must be less than Vpidmax");
        checks.check(OEL_ >= static_cast<IdxT>(0) && OEL_ <= static_cast<IdxT>(2), "OEL must be 0, 1, or 2");
        checks.check(UEL_ >= static_cast<IdxT>(0) && UEL_ <= static_cast<IdxT>(2), "UEL must be 0, 1, or 2");
        checks.check(SCL_ >= static_cast<IdxT>(0) && SCL_ <= static_cast<IdxT>(2), "SCL must be 0, 1, or 2");
        checks.check((Kc_ == ZERO<RealT> && Kd_ == ZERO<RealT>) || ports_.in.template get<Ac3cSignalInputs::ifd>().connected(), "ifd signal is required when Kc or Kd is nonzero");
        checks.check(!Spdmlt_ || ports_.in.template get<Ac3cSignalInputs::speed>().connected(), "speed signal is required when Spdmlt is enabled");

        const bool sb_disabled = SE1_ == ZERO<RealT> && SE2_ == ZERO<RealT>;
        const bool sb_ordered  = (E2_ > E1_ && SE2_ > SE1_) || (E2_ < E1_ && SE2_ < SE1_);
        checks.check(SE1_ >= ZERO<RealT> && SE2_ >= ZERO<RealT>, "SE1 and SE2 must be non-negative");
        checks.check(sb_disabled || (E1_ > ZERO<RealT> && E2_ > ZERO<RealT> && sb_ordered), "E1/E2 must be positive and ordered consistently with SE1/SE2");
        checks.check(ports_.out.template get<Ac3cSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Ac3c<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Ac3c: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto*       y   = y_.getData();
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();

        const ScalarT ec = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);
        const ScalarT efd{efd_};
        const ScalarT ve{ve_};
        const ScalarT ifd{ifd_};
        const ScalarT vref{vref_};
        const ScalarT vs{vs_};
        const ScalarT vuel{vuel_};
        const ScalarT voel{voel_};
        const ScalarT vscl{vscl_};

        if (ports_.in.template get<Ac3cSignalInputs::vuel>().connected())
        {
          vuel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Ac3cSignalInputs::voel>().connected())
        {
          voel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Ac3cSignalInputs::vscluel>().connected())
        {
          vscluel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Ac3cSignalInputs::vscloel>().connected())
        {
          vscloel_on_ = ONE<RealT>;
        }

        const ScalarT vfe = Ke_ * ve + SB_ * Math::qramp(ve - SA_) + Kd_ * ifd;
        const ScalarT ev  = vref + vs + uel1_ * vuel + oel1_ * voel + scl1_ * vscl - ec;
        const ScalarT vn  = Kf_ * efd + (Kn_ - Kf_) * Math::ramp(efd - Efdn_);
        const ScalarT va  = vfe / (Kr_ * efd);
        const ScalarT vlv = va / Ka_;

        y[VE]    = ve_;
        y[VC]    = ec;
        y[VA]    = va;
        y[XLL]   = vlv;
        y[XF]    = vn;
        y[XR]    = vlv - Kpr_ * ev;
        y[XD]    = ev;
        y[VPID]  = vlv;
        y[VHV]   = vlv;
        y[EFE]   = vfe;
        y[VFE]   = vfe;
        y[VRECT] = ve * rectifier(Kc_ * ifd / ve);
        y[EFD]   = efd_;

        w[OMEGA]   = ScalarT{speed_};
        w[IFD]     = ScalarT{ifd_};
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
      int Ac3c<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VE]  = true;
        tag_[VC]  = true;
        tag_[VA]  = true;
        tag_[XLL] = true;
        tag_[XF]  = true;
        tag_[XR]  = true;
        tag_[XD]  = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Ac3c<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VR]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Ac3c<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Ac3c<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Ac3c<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Ac3c<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT ve    = y[VE];
        const ScalarT vc    = y[VC];
        const ScalarT va    = y[VA];
        const ScalarT xll   = y[XLL];
        const ScalarT xf    = y[XF];
        const ScalarT xr    = y[XR];
        const ScalarT xd    = y[XD];
        const ScalarT vpid  = y[VPID];
        const ScalarT vhv   = y[VHV];
        const ScalarT efe   = y[EFE];
        const ScalarT vfe   = y[VFE];
        const ScalarT vrect = y[VRECT];
        const ScalarT efd   = y[EFD];

        const ScalarT ve_dot  = yp[VE];
        const ScalarT vc_dot  = yp[VC];
        const ScalarT va_dot  = yp[VA];
        const ScalarT xll_dot = yp[XLL];
        const ScalarT xf_dot  = yp[XF];
        const ScalarT xr_dot  = yp[XR];
        const ScalarT xd_dot  = yp[XD];

        const ScalarT omega   = w[OMEGA];
        const ScalarT ifd     = w[IFD];
        const ScalarT vref    = w[VREF];
        const ScalarT vs      = w[VS];
        const ScalarT vuel    = w[VUEL];
        const ScalarT voel    = w[VOEL];
        const ScalarT vscl    = w[VSCL];
        const ScalarT vscluel = w[VSCLUEL];
        const ScalarT vscloel = w[VSCLOEL];

        const ScalarT ec = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);

        const ScalarT ev   = vref + vs + uel1_ * vuel + oel1_ * voel + scl1_ * vscl - vc;
        const ScalarT upid = Kpr_ * ev + xr + Kdr_ / Tdr_ * (ev - xd);
        const ScalarT vll  = Math::leadlag(vpid, xll, Tc_, Tb_);
        const ScalarT vh   = vll + uel2_ * vuel_on_ * (Math::max(vll, vuel) - vll);
        const ScalarT vl   = vhv + oel2_ * voel_on_ * (Math::min(vhv, voel) - vhv);
        const ScalarT vlv  = vl + scl2_ * vscloel_on_ * (Math::min(vl, vscloel) - vl);
        const ScalarT vn   = Kf_ * efd + (Kn_ - Kf_) * Math::ramp(efd - Efdn_);
        const ScalarT vf   = (vn - xf) / Tf_;

        f[VE]    = -ve_dot + awfe<ScalarT>(ve, vfe, (efe - vfe) / Te_, Vemin_, Vfemax_);
        f[VC]    = -vc_dot + (ec - vc) / Tr_;
        f[VA]    = -va_dot + Math::antiwindup(va, (Ka_ * (vlv - vf) - va) / Ta_, VaMin_, VaMax_);
        f[XLL]   = -xll_dot + (vpid - xll) / Tb_;
        f[XF]    = -xf_dot + (vn - xf) / Tf_;
        f[XR]    = -xr_dot + Math::antiwindup(upid, Kir_ * ev, Vpidmin_, Vpidmax_);
        f[XD]    = -xd_dot + (ev - xd) / Tdr_;
        f[VPID]  = -vpid + Math::clamp(upid, Vpidmin_, Vpidmax_);
        f[VHV]   = -vhv + vh + scl2_ * vscluel_on_ * (Math::max(vh, vscluel) - vh);
        f[EFE]   = -efe + Kr_ * efd * va;
        f[VFE]   = -vfe + Ke_ * ve + SB_ * Math::qramp(ve - SA_) + Kd_ * ifd;
        f[VRECT] = -vrect + ve * rectifier(Kc_ * ifd / ve);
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
      void Ac3c<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Ac3c");
        const Model::ParameterReader    reader(data, "Ac3c");

        efd_     = initial_values.requireReal(InitialValue::efd);
        ve_      = initial_values.requireReal(InitialValue::ve);
        speed_   = initial_values.readReal(InitialValue::speed).value_or(speed_);
        ifd_     = initial_values.readReal(InitialValue::ifd).value_or(ifd_);
        vref_    = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vs_      = initial_values.readReal(InitialValue::vs).value_or(vs_);
        vuel_    = initial_values.readReal(InitialValue::vuel).value_or(vuel_);
        voel_    = initial_values.readReal(InitialValue::voel).value_or(voel_);
        vscl_    = initial_values.readReal(InitialValue::vscl).value_or(vscl_);
        vscluel_ = initial_values.readReal(InitialValue::vscluel).value_or(vscluel_);
        vscloel_ = initial_values.readReal(InitialValue::vscloel).value_or(vscloel_);

        OEL_     = reader.readInteger(Params::OEL).value_or(OEL_);
        UEL_     = reader.readInteger(Params::UEL).value_or(UEL_);
        SCL_     = reader.readInteger(Params::SCL).value_or(SCL_);
        Tr_      = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Tb_      = reader.readNonNegative(Params::Tb).value_or(Tb_);
        Tc_      = reader.readNonNegative(Params::Tc).value_or(Tc_);
        Ka_      = reader.readReal(Params::Ka).value_or(Ka_);
        Ta_      = reader.readNonNegative(Params::Ta).value_or(Ta_);
        VaMax_   = reader.readReal(Params::VaMax).value_or(VaMax_);
        VaMin_   = reader.readReal(Params::VaMin).value_or(VaMin_);
        Te_      = reader.readNonNegative(Params::Te).value_or(Te_);
        Vemin_   = reader.readReal(Params::Vemin).value_or(Vemin_);
        Kr_      = reader.readReal(Params::Kr).value_or(Kr_);
        Kf_      = reader.readReal(Params::Kf).value_or(Kf_);
        Tf_      = reader.readNonNegative(Params::Tf).value_or(Tf_);
        Kn_      = reader.readReal(Params::Kn).value_or(Kn_);
        Efdn_    = reader.readReal(Params::Efdn).value_or(Efdn_);
        Kc_      = reader.readNonNegative(Params::Kc).value_or(Kc_);
        Kd_      = reader.readReal(Params::Kd).value_or(Kd_);
        Ke_      = reader.readReal(Params::Ke).value_or(Ke_);
        Vfemax_  = reader.readReal(Params::Vfemax).value_or(Vfemax_);
        E1_      = reader.readReal(Params::E1).value_or(E1_);
        SE1_     = reader.readReal(Params::SE1).value_or(SE1_);
        E2_      = reader.readReal(Params::E2).value_or(E2_);
        SE2_     = reader.readReal(Params::SE2).value_or(SE2_);
        Kpr_     = reader.readReal(Params::Kpr).value_or(Kpr_);
        Kir_     = reader.readReal(Params::Kir).value_or(Kir_);
        Kdr_     = reader.readReal(Params::Kdr).value_or(Kdr_);
        Tdr_     = reader.readNonNegative(Params::Tdr).value_or(Tdr_);
        Vpidmax_ = reader.readReal(Params::Vpidmax).value_or(Vpidmax_);
        Vpidmin_ = reader.readReal(Params::Vpidmin).value_or(Vpidmin_);
        Spdmlt_  = reader.readBool(Params::Spdmlt).value_or(Spdmlt_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Ac3c<scalar_type, index_type>::initializeMonitor()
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
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Ac3c<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<AC3C_MANIFEST>({&Tr_, &Tb_, &Ta_, &Te_, &Tf_, &Tdr_});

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
        if (Spdmlt_)
        {
          spd_on_ = ONE<RealT>;
        }
      }

    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
