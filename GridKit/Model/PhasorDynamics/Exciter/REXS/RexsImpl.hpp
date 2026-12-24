/**
 * @file RexsImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the REXS exciter model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/REXS/Rexs.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/REXS/RexsData.hpp>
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
       * @brief Construct a REXS exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Rexs<scalar_type, index_type>::Rexs(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<RexsInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<RexsExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<RexsCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Rexs<scalar_type, index_type>::~Rexs() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Rexs<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<RexsSignalOutputs::efd>())
        {
          port.link(&y[EFD], &indices[EFD]);
        }
        return 0;
      }

      /**
       * @brief Validate the REXS configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Rexs<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Rexs");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Kvp_ != ZERO<RealT> || Kvi_ != ZERO<RealT>, "Kvp and Kvi must not both be zero");
        checks.check(Kip_ != ZERO<RealT> || Kii_ != ZERO<RealT>, "Kip and Kii must not both be zero");
        checks.check(ViMax_ > ZERO<RealT>, "ViMax must be positive");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(VfMin_ < VfMax_, "VfMin must be less than VfMax");
        checks.check(Fbf_ >= static_cast<IdxT>(0) && Fbf_ <= static_cast<IdxT>(2), "Fbf must be 0, 1, or 2");
        checks.check(Kvphz_ == ZERO<RealT>, "the V/Hz limiter is not modeled; Kvphz must be zero");
        checks.check(Limflg_ == static_cast<IdxT>(0), "Limflg is not modeled and must be zero");
        checks.check((Kc_ == ZERO<RealT> && Kd_ == ZERO<RealT>) || ports_.in.template get<RexsSignalInputs::ifd>().connected(), "ifd signal is required when Kc or Kd is nonzero");
        checks.check(Xc_ == ZERO<RealT> || (ports_.in.template get<RexsSignalInputs::ir>().connected() && ports_.in.template get<RexsSignalInputs::ii>().connected()), "ir and ii signals are required when Xc is nonzero");

        const bool sb_disabled = SE1_ == ZERO<RealT> && SE2_ == ZERO<RealT>;
        const bool sb_ordered  = (E2_ > E1_ && SE2_ > SE1_) || (E2_ < E1_ && SE2_ < SE1_);
        checks.check(SE1_ >= ZERO<RealT> && SE2_ >= ZERO<RealT>, "SE1 and SE2 must be non-negative");
        checks.check(sb_disabled || (E1_ > ZERO<RealT> && E2_ > ZERO<RealT> && sb_ordered), "E1/E2 must be positive and ordered consistently with SE1/SE2");
        checks.check(ports_.out.template get<RexsSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Rexs<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Rexs: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto*       y   = y_.getData();
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VREAL]        = bus->Vr();
        w[VIMAG]        = bus->Vi();

        const ScalarT ec = std::sqrt(w[VREAL] * w[VREAL] + w[VIMAG] * w[VIMAG]);
        const ScalarT efd{efd_};
        const ScalarT ve{ve_};
        const ScalarT ir{this->toComponentBase(ir_)};
        const ScalarT ii{this->toComponentBase(ii_)};
        const ScalarT ifd{ifd_};
        const ScalarT vref{vref_};
        const ScalarT vs{vs_};
        const ScalarT vuel{vuel_};
        const ScalarT voel{voel_};

        if (ports_.in.template get<RexsSignalInputs::vuel>().connected())
        {
          vuel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<RexsSignalInputs::voel>().connected())
        {
          voel_on_ = ONE<RealT>;
        }

        const ScalarT ife   = Ke_ * ve + SB_ * Math::qramp(ve - SA_) + Kd_ * ifd;
        const ScalarT iterm = std::sqrt(ir * ir + ii * ii + ONE<RealT> - cmp_on_);
        const ScalarT vp    = ife - cmp_on_ * Math::min(Xc_ * iterm, VcMax_);

        ScalarT current_error{ZERO<RealT>};
        if (Kii_ == ZERO<RealT>)
        {
          current_error = vp / Kip_;
        }

        const ScalarT vr  = current_error - Kefd_ * efd + Kh_ * ife;
        const ScalarT vfb = fb0_ * vr + fb1_ * ife + fb2_ * efd;
        const ScalarT ev  = Math::clamp(vref + vs + vuel_on_ * vuel + voel_on_ * voel - ec, -ViMax_, ViMax_);
        const ScalarT xv  = vr - Kvp_ * ev;
        const ScalarT upi = Kvp_ * ev + xv;

        y[VE]  = ve_;
        y[VC]  = ec;
        y[XP]  = vp;
        y[XI]  = vp - Kip_ * current_error;
        y[XA]  = vr;
        y[XV]  = xv;
        y[X1]  = upi;
        y[X2]  = upi;
        y[XF]  = vfb;
        y[XFL] = vfb;
        y[EV]  = ev;
        y[VR]  = vr;
        y[VP]  = vp;
        y[IFE] = ife;
        y[EFD] = efd_;

        w[OMEGA] = ScalarT{speed_};
        w[IR]    = ScalarT{ir_};
        w[II]    = ScalarT{ii_};
        w[IFD]   = ScalarT{ifd_};
        w[VREF]  = ScalarT{vref_};
        w[VS]    = ScalarT{vs_};
        w[VUEL]  = ScalarT{vuel_};
        w[VOEL]  = ScalarT{voel_};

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
      int Rexs<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VE]  = true;
        tag_[VC]  = true;
        tag_[XP]  = true;
        tag_[XI]  = true;
        tag_[XA]  = true;
        tag_[XV]  = true;
        tag_[X1]  = true;
        tag_[X2]  = true;
        tag_[XF]  = true;
        tag_[XFL] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Rexs<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VREAL]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Rexs<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VREAL]        = bus->Vr();
        w[VIMAG]        = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Rexs<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Rexs<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Rexs<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT ve  = y[VE];
        const ScalarT vc  = y[VC];
        const ScalarT xp  = y[XP];
        const ScalarT xi  = y[XI];
        const ScalarT xa  = y[XA];
        const ScalarT xv  = y[XV];
        const ScalarT x1  = y[X1];
        const ScalarT x2  = y[X2];
        const ScalarT xf  = y[XF];
        const ScalarT xfl = y[XFL];
        const ScalarT ev  = y[EV];
        const ScalarT vr  = y[VR];
        const ScalarT vp  = y[VP];
        const ScalarT ife = y[IFE];
        const ScalarT efd = y[EFD];

        const ScalarT ve_dot  = yp[VE];
        const ScalarT vc_dot  = yp[VC];
        const ScalarT xp_dot  = yp[XP];
        const ScalarT xi_dot  = yp[XI];
        const ScalarT xa_dot  = yp[XA];
        const ScalarT xv_dot  = yp[XV];
        const ScalarT x1_dot  = yp[X1];
        const ScalarT x2_dot  = yp[X2];
        const ScalarT xf_dot  = yp[XF];
        const ScalarT xfl_dot = yp[XFL];

        const ScalarT omega = w[OMEGA];
        const ScalarT ir    = this->toComponentBase(w[IR]);
        const ScalarT ii    = this->toComponentBase(w[II]);
        const ScalarT ifd   = w[IFD];
        const ScalarT vref  = w[VREF];
        const ScalarT vs    = w[VS];
        const ScalarT vuel  = w[VUEL];
        const ScalarT voel  = w[VOEL];

        const ScalarT ec = std::sqrt(w[VREAL] * w[VREAL] + w[VIMAG] * w[VIMAG]);

        const ScalarT klim  = ONE<RealT> + lim_on_ * (ec - ONE<RealT>);
        const ScalarT upi   = Kvp_ * ev + xv;
        const ScalarT vl1   = Math::leadlag(upi, x1, Tc1_, Tb1_);
        const ScalarT vl2   = Math::leadlag(vl1, x2, Tc2_, Tb2_);
        const ScalarT ei    = vr + Kefd_ * efd - Kh_ * ife;
        const ScalarT vfb   = fb0_ * vr + fb1_ * ife + fb2_ * efd;
        const ScalarT vfl   = Math::leadlag(vfb, xfl, Tf1_, Tf2_);
        const ScalarT vf    = Kf_ / Tf_ * (vfl - xf);
        const ScalarT iterm = std::sqrt(ir * ir + ii * ii + ONE<RealT> - cmp_on_);
        const ScalarT vcmp  = cmp_on_ * Math::min(Xc_ * iterm, VcMax_);

        f[VE]  = -ve_dot + awmin<ScalarT>(ve, (vp + vcmp - ife) / Te_, ZERO<RealT>);
        f[VC]  = -vc_dot + (ec - vc) / Tr_;
        f[XP]  = -xp_dot + awmoving<ScalarT>(xp, (Kip_ * ei + xi - xp) / Tp_, klim * VfMin_, klim * VfMax_);
        f[XI]  = -xi_dot + Kii_ * ei;
        f[XA]  = -xa_dot + awmoving<ScalarT>(xa, (vl2 - xa) / Ta_, klim * Vrmin_, klim * Vrmax_);
        f[XV]  = -xv_dot + Kvi_ * ev;
        f[X1]  = -x1_dot + (upi - x1) / Tb1_;
        f[X2]  = -x2_dot + (vl1 - x2) / Tb2_;
        f[XF]  = -xf_dot + (vfl - xf) / Tf_;
        f[XFL] = -xfl_dot + (vfb - xfl) / Tf2_;
        f[EV]  = -ev + Math::clamp(vref + vs + vuel_on_ * vuel + voel_on_ * voel - vc - vf, -ViMax_, ViMax_);
        f[VR]  = -vr + Math::clamp(xa, klim * Vrmin_, klim * Vrmax_);
        f[VP]  = -vp + Math::clamp(xp, klim * VfMin_, klim * VfMax_);
        f[IFE] = -ife + Ke_ * ve + SB_ * Math::qramp(ve - SA_) + Kd_ * ifd;
        f[EFD] = -efd / (ONE<RealT> + omega) + ve * rectifier(Kc_ * ifd / ve);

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
      void Rexs<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Rexs");
        const Model::ParameterReader    reader(data, "Rexs");

        efd_   = initial_values.requireReal(InitialValue::efd);
        ve_    = initial_values.requireReal(InitialValue::ve);
        speed_ = initial_values.readReal(InitialValue::speed).value_or(speed_);
        ir_    = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_    = initial_values.readReal(InitialValue::ii).value_or(ii_);
        ifd_   = initial_values.readReal(InitialValue::ifd).value_or(ifd_);
        vref_  = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vs_    = initial_values.readReal(InitialValue::vs).value_or(vs_);
        vuel_  = initial_values.readReal(InitialValue::vuel).value_or(vuel_);
        voel_  = initial_values.readReal(InitialValue::voel).value_or(voel_);

        mva_    = reader.readReal(Params::mva).value_or(mva_);
        Tr_     = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Kvp_    = reader.readReal(Params::Kvp).value_or(Kvp_);
        Kvi_    = reader.readReal(Params::Kvi).value_or(Kvi_);
        ViMax_  = reader.readReal(Params::ViMax).value_or(ViMax_);
        Ta_     = reader.readNonNegative(Params::Ta).value_or(Ta_);
        Tb1_    = reader.readNonNegative(Params::Tb1).value_or(Tb1_);
        Tc1_    = reader.readNonNegative(Params::Tc1).value_or(Tc1_);
        Tb2_    = reader.readNonNegative(Params::Tb2).value_or(Tb2_);
        Tc2_    = reader.readNonNegative(Params::Tc2).value_or(Tc2_);
        Vrmax_  = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_  = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Kf_     = reader.readReal(Params::Kf).value_or(Kf_);
        Tf_     = reader.readNonNegative(Params::Tf).value_or(Tf_);
        Tf1_    = reader.readNonNegative(Params::Tf1).value_or(Tf1_);
        Tf2_    = reader.readNonNegative(Params::Tf2).value_or(Tf2_);
        Fbf_    = reader.readInteger(Params::Fbf).value_or(Fbf_);
        Kip_    = reader.readReal(Params::Kip).value_or(Kip_);
        Kii_    = reader.readReal(Params::Kii).value_or(Kii_);
        Tp_     = reader.readNonNegative(Params::Tp).value_or(Tp_);
        VfMax_  = reader.readReal(Params::VfMax).value_or(VfMax_);
        VfMin_  = reader.readReal(Params::VfMin).value_or(VfMin_);
        Kh_     = reader.readReal(Params::Kh).value_or(Kh_);
        Ke_     = reader.readReal(Params::Ke).value_or(Ke_);
        Te_     = reader.readNonNegative(Params::Te).value_or(Te_);
        Kc_     = reader.readNonNegative(Params::Kc).value_or(Kc_);
        Kd_     = reader.readReal(Params::Kd).value_or(Kd_);
        E1_     = reader.readReal(Params::E1).value_or(E1_);
        SE1_    = reader.readReal(Params::SE1).value_or(SE1_);
        E2_     = reader.readReal(Params::E2).value_or(E2_);
        SE2_    = reader.readReal(Params::SE2).value_or(SE2_);
        Nvphz_  = reader.readReal(Params::Nvphz).value_or(Nvphz_);
        Kvphz_  = reader.readReal(Params::Kvphz).value_or(Kvphz_);
        Flimf_  = reader.readBool(Params::Flimf).value_or(Flimf_);
        Xc_     = reader.readNonNegative(Params::Xc).value_or(Xc_);
        VcMax_  = reader.readNonNegative(Params::VcMax).value_or(VcMax_);
        Kefd_   = reader.readReal(Params::Kefd).value_or(Kefd_);
        Limflg_ = reader.readInteger(Params::Limflg).value_or(Limflg_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Rexs<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[EFD]; });
        monitor_->set(Variable::ve, [this]
                      { return y_.getData()[VE]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[VR]; });
        monitor_->set(Variable::ife, [this]
                      { return y_.getData()[IFE]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Rexs<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<REXS_MANIFEST>({&Tr_, &Ta_, &Tb1_, &Tb2_, &Tf_, &Tf2_, &Tp_, &Te_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        std::tie(SA_, SB_) = saturationCoefficients(E1_, SE1_, E2_, SE2_);

        if (Fbf_ == static_cast<IdxT>(0))
        {
          fb0_ = ONE<RealT>;
        }
        if (Fbf_ == static_cast<IdxT>(1))
        {
          fb1_ = ONE<RealT>;
        }
        if (Fbf_ == static_cast<IdxT>(2))
        {
          fb2_ = ONE<RealT>;
        }
        if (Flimf_)
        {
          lim_on_ = ONE<RealT>;
        }
        if (Xc_ > ZERO<RealT>)
        {
          cmp_on_ = ONE<RealT>;
        }
      }

    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
