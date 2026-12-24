/**
 * @file Rexsy1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the REXSY1 exciter model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/REXSY1/Rexsy1.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/REXSY1/Rexsy1Data.hpp>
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
       * @brief Construct a REXSY1 exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Rexsy1<scalar_type, index_type>::Rexsy1(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Rexsy1InternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Rexsy1ExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Rexsy1CouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Rexsy1<scalar_type, index_type>::~Rexsy1() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Rexsy1<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Rexsy1SignalOutputs::efd>())
        {
          port.link(&y[EFD], &indices[EFD]);
        }
        return 0;
      }

      /**
       * @brief Validate the REXSY1 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Rexsy1<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Rexsy1");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Kvp_ != ZERO<RealT> || Kvi_ != ZERO<RealT>, "Kvp and Kvi must not both be zero");
        checks.check(Kip_ != ZERO<RealT> || Kii_ != ZERO<RealT>, "Kip and Kii must not both be zero");
        checks.check(Ke_ + Kd_ > ZERO<RealT>, "Ke and Kd must have a positive sum");
        checks.check(ViMax_ > ZERO<RealT>, "ViMax must be positive");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(VfMin_ < VfMax_, "VfMin must be less than VfMax");
        checks.check(Fbf_ >= static_cast<IdxT>(0) && Fbf_ <= static_cast<IdxT>(2), "Fbf must be 0, 1, or 2");
        checks.check((Kc_ == ZERO<RealT> && Kd_ == ZERO<RealT>) || ports_.in.template get<Rexsy1SignalInputs::ifd>().connected(), "ifd signal is required when Kc or Kd is nonzero");
        checks.check(Xc_ == ZERO<RealT> || (ports_.in.template get<Rexsy1SignalInputs::ir>().connected() && ports_.in.template get<Rexsy1SignalInputs::ii>().connected()), "ir and ii signals are required when Xc is nonzero");

        const bool sb_disabled = SE1_ == ZERO<RealT> && SE2_ == ZERO<RealT>;
        const bool sb_ordered  = (E2_ > E1_ && SE2_ > SE1_) || (E2_ < E1_ && SE2_ < SE1_);
        checks.check(SE1_ >= ZERO<RealT> && SE2_ >= ZERO<RealT>, "SE1 and SE2 must be non-negative");
        checks.check(sb_disabled || (E1_ > ZERO<RealT> && E2_ > ZERO<RealT> && sb_ordered), "E1/E2 must be positive and ordered consistently with SE1/SE2");
        checks.check(ports_.out.template get<Rexsy1SignalOutputs::efd>().connected(), "efd output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Rexsy1<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Rexsy1: cannot initialize with invalid configuration\n";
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

        if (ports_.in.template get<Rexsy1SignalInputs::vuel>().connected())
        {
          vuel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Rexsy1SignalInputs::voel>().connected())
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

        const ScalarT vr   = current_error + Kh_ * ife;
        const ScalarT vfb  = fb0_ * vr + fb1_ * ife + fb2_ * efd;
        const ScalarT verr = Math::clamp(vref + vs + vuel_on_ * vuel + voel_on_ * voel - ec, -ViMax_, ViMax_);
        const ScalarT xv   = vr - Kvp_ * verr;
        const ScalarT upi  = Kvp_ * verr + xv;

        y[VE]   = ve_;
        y[VC]   = ec;
        y[XP]   = vp;
        y[XI]   = vp - Kip_ * current_error;
        y[XA]   = vr;
        y[XV]   = xv;
        y[X1]   = upi;
        y[X2]   = upi;
        y[XF]   = vfb;
        y[XFL]  = ZERO<RealT>;
        y[FLIM] = (ONE<RealT> + lim_on_ * (ec - ONE<RealT>) ) * (Ke_ + Kd_ + SB_ * Math::qramp(ve - SA_) / ve);
        y[VR]   = vr;
        y[VP]   = vp;
        y[IFE]  = ife;
        y[EFD]  = efd_;

        w[IR]   = ScalarT{ir_};
        w[II]   = ScalarT{ii_};
        w[IFD]  = ScalarT{ifd_};
        w[VREF] = ScalarT{vref_};
        w[VS]   = ScalarT{vs_};
        w[VUEL] = ScalarT{vuel_};
        w[VOEL] = ScalarT{voel_};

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
      int Rexsy1<scalar_type, index_type>::tagDifferentiable()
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
      int Rexsy1<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VREAL]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Rexsy1<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VREAL]        = bus->Vr();
        w[VIMAG]        = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Rexsy1<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Rexsy1<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Rexsy1<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT ve   = y[VE];
        const ScalarT vc   = y[VC];
        const ScalarT xp   = y[XP];
        const ScalarT xi   = y[XI];
        const ScalarT xa   = y[XA];
        const ScalarT xv   = y[XV];
        const ScalarT x1   = y[X1];
        const ScalarT x2   = y[X2];
        const ScalarT xf   = y[XF];
        const ScalarT xfl  = y[XFL];
        const ScalarT flim = y[FLIM];
        const ScalarT vr   = y[VR];
        const ScalarT vp   = y[VP];
        const ScalarT ife  = y[IFE];
        const ScalarT efd  = y[EFD];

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

        const ScalarT ir   = this->toComponentBase(w[IR]);
        const ScalarT ii   = this->toComponentBase(w[II]);
        const ScalarT ifd  = w[IFD];
        const ScalarT vref = w[VREF];
        const ScalarT vs   = w[VS];
        const ScalarT vuel = w[VUEL];
        const ScalarT voel = w[VOEL];

        const ScalarT ec = std::sqrt(w[VREAL] * w[VREAL] + w[VIMAG] * w[VIMAG]);

        const ScalarT vfb   = fb0_ * vr + fb1_ * ife + fb2_ * efd;
        const ScalarT vw    = Kf_ / Tf_ * (vfb - xf);
        const ScalarT vf    = Math::leadlag(vw, xfl, Tf1_, Tf2_);
        const ScalarT verr  = Math::clamp(vref + vs + vuel_on_ * vuel + voel_on_ * voel - vc - vf, -ViMax_, ViMax_);
        const ScalarT upi   = Kvp_ * verr + xv;
        const ScalarT vl1   = Math::leadlag(upi, x1, Tc1_, Tb1_);
        const ScalarT vl2   = Math::leadlag(vl1, x2, Tc2_, Tb2_);
        const ScalarT ei    = vr - Kh_ * ife;
        const ScalarT iterm = std::sqrt(ir * ir + ii * ii + ONE<RealT> - cmp_on_);
        const ScalarT vcmp  = cmp_on_ * Math::min(Xc_ * iterm, VcMax_);

        f[VE]   = -ve_dot + awmin<ScalarT>(ve, (vp + vcmp - ife) / Te_, ZERO<RealT>);
        f[VC]   = -vc_dot + (ec - vc) / Tr_;
        f[XP]   = -xp_dot + awmoving<ScalarT>(xp, (Kip_ * ei + xi - xp) / Tp_, flim * VfMin_, flim * VfMax_);
        f[XI]   = -xi_dot + Kii_ * ei;
        f[XA]   = -xa_dot + awmoving<ScalarT>(xa, (vl2 - xa) / Ta_, flim * Vrmin_, flim * Vrmax_);
        f[XV]   = -xv_dot + Kvi_ * verr;
        f[X1]   = -x1_dot + (upi - x1) / Tb1_;
        f[X2]   = -x2_dot + (vl1 - x2) / Tb2_;
        f[XF]   = -xf_dot + (vfb - xf) / Tf_;
        f[XFL]  = -xfl_dot + (vw - xfl) / Tf2_;
        f[FLIM] = -flim + (ONE<RealT> + lim_on_ * (ec - ONE<RealT>) ) * (Ke_ + Kd_ + SB_ * Math::qramp(ve - SA_) / ve);
        f[VR]   = -vr + Math::clamp(xa, flim * Vrmin_, flim * Vrmax_);
        f[VP]   = -vp + Math::clamp(xp, flim * VfMin_, flim * VfMax_);
        f[IFE]  = -ife + Ke_ * ve + SB_ * Math::qramp(ve - SA_) + Kd_ * ifd;
        f[EFD]  = -efd + ve * rectifier(Kc_ * ifd / ve);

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
      void Rexsy1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Rexsy1");
        const Model::ParameterReader    reader(data, "Rexsy1");

        efd_  = initial_values.requireReal(InitialValue::efd);
        ve_   = initial_values.requireReal(InitialValue::ve);
        ir_   = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_   = initial_values.readReal(InitialValue::ii).value_or(ii_);
        ifd_  = initial_values.readReal(InitialValue::ifd).value_or(ifd_);
        vref_ = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vs_   = initial_values.readReal(InitialValue::vs).value_or(vs_);
        vuel_ = initial_values.readReal(InitialValue::vuel).value_or(vuel_);
        voel_ = initial_values.readReal(InitialValue::voel).value_or(voel_);

        mva_   = reader.readReal(Params::mva).value_or(mva_);
        Tr_    = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Kvp_   = reader.readReal(Params::Kvp).value_or(Kvp_);
        Kvi_   = reader.readReal(Params::Kvi).value_or(Kvi_);
        ViMax_ = reader.readReal(Params::ViMax).value_or(ViMax_);
        Ta_    = reader.readNonNegative(Params::Ta).value_or(Ta_);
        Tb1_   = reader.readNonNegative(Params::Tb1).value_or(Tb1_);
        Tc1_   = reader.readNonNegative(Params::Tc1).value_or(Tc1_);
        Tb2_   = reader.readNonNegative(Params::Tb2).value_or(Tb2_);
        Tc2_   = reader.readNonNegative(Params::Tc2).value_or(Tc2_);
        Vrmax_ = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_ = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Kf_    = reader.readReal(Params::Kf).value_or(Kf_);
        Tf_    = reader.readNonNegative(Params::Tf).value_or(Tf_);
        Tf1_   = reader.readNonNegative(Params::Tf1).value_or(Tf1_);
        Tf2_   = reader.readNonNegative(Params::Tf2).value_or(Tf2_);
        Fbf_   = reader.readInteger(Params::Fbf).value_or(Fbf_);
        Kip_   = reader.readReal(Params::Kip).value_or(Kip_);
        Kii_   = reader.readReal(Params::Kii).value_or(Kii_);
        Tp_    = reader.readNonNegative(Params::Tp).value_or(Tp_);
        VfMax_ = reader.readReal(Params::VfMax).value_or(VfMax_);
        VfMin_ = reader.readReal(Params::VfMin).value_or(VfMin_);
        Kh_    = reader.readReal(Params::Kh).value_or(Kh_);
        Ke_    = reader.readReal(Params::Ke).value_or(Ke_);
        Te_    = reader.readNonNegative(Params::Te).value_or(Te_);
        Kc_    = reader.readNonNegative(Params::Kc).value_or(Kc_);
        Kd_    = reader.readReal(Params::Kd).value_or(Kd_);
        E1_    = reader.readReal(Params::E1).value_or(E1_);
        SE1_   = reader.readReal(Params::SE1).value_or(SE1_);
        E2_    = reader.readReal(Params::E2).value_or(E2_);
        SE2_   = reader.readReal(Params::SE2).value_or(SE2_);
        Flimf_ = reader.readBool(Params::Flimf).value_or(Flimf_);
        Xc_    = reader.readNonNegative(Params::Xc).value_or(Xc_);
        VcMax_ = reader.readNonNegative(Params::VcMax).value_or(VcMax_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Rexsy1<scalar_type, index_type>::initializeMonitor()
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
      void Rexsy1<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<REXSY1_MANIFEST>({&Tr_, &Ta_, &Tb1_, &Tb2_, &Tf_, &Tf2_, &Tp_, &Te_});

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
