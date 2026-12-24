/**
 * @file Ac6cImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the AC6C exciter model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/AC6C/Ac6c.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/AC6C/Ac6cData.hpp>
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
       * @brief Construct a AC6C exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Ac6c<scalar_type, index_type>::Ac6c(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Ac6cInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Ac6cExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Ac6cCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Ac6c<scalar_type, index_type>::~Ac6c() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Ac6c<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Ac6cSignalOutputs::efd>())
        {
          port.link(&y[EFD], &indices[EFD]);
        }
        return 0;
      }

      /**
       * @brief Validate the AC6C configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Ac6c<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Ac6c");

        bus_ports_.verify(checks, this->parent_);

        checks.check(Ka_ > ZERO<RealT>, "Ka must be positive");
        checks.check(VaMin_ < VaMax_, "VaMin must be less than VaMax");
        checks.check(Eefmin_ < Eefmax_, "Eefmin must be less than Eefmax");
        checks.check(Vhmax_ > ZERO<RealT>, "Vhmax must be positive");
        checks.check(OEL_ >= static_cast<IdxT>(0) && OEL_ <= static_cast<IdxT>(2), "OEL must be 0, 1, or 2");
        checks.check(UEL_ >= static_cast<IdxT>(0) && UEL_ <= static_cast<IdxT>(2), "UEL must be 0, 1, or 2");
        checks.check(SCL_ >= static_cast<IdxT>(0) && SCL_ <= static_cast<IdxT>(2), "SCL must be 0, 1, or 2");
        checks.check((Kc_ == ZERO<RealT> && Kd_ == ZERO<RealT>) || ports_.in.template get<Ac6cSignalInputs::ifd>().connected(), "ifd signal is required when Kc or Kd is nonzero");
        checks.check(!Spdmlt_ || ports_.in.template get<Ac6cSignalInputs::speed>().connected(), "speed signal is required when Spdmlt is enabled");

        const bool sb_disabled = SE1_ == ZERO<RealT> && SE2_ == ZERO<RealT>;
        const bool sb_ordered  = (E2_ > E1_ && SE2_ > SE1_) || (E2_ < E1_ && SE2_ < SE1_);
        checks.check(SE1_ >= ZERO<RealT> && SE2_ >= ZERO<RealT>, "SE1 and SE2 must be non-negative");
        checks.check(sb_disabled || (E1_ > ZERO<RealT> && E2_ > ZERO<RealT> && sb_ordered), "E1/E2 must be positive and ordered consistently with SE1/SE2");
        checks.check(ports_.out.template get<Ac6cSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Ac6c<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Ac6c: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto*       y   = y_.getData();
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();

        const ScalarT ec = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);
        const ScalarT ve{ve_};
        const ScalarT ifd{ifd_};
        const ScalarT vref{vref_};
        const ScalarT vs{vs_};
        const ScalarT vuel{vuel_};
        const ScalarT voel{voel_};
        const ScalarT vscl{vscl_};
        const ScalarT vscluel{vscluel_};
        const ScalarT vscloel{vscloel_};

        if (ports_.in.template get<Ac6cSignalInputs::vuel>().connected())
        {
          vuel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Ac6cSignalInputs::voel>().connected())
        {
          voel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Ac6cSignalInputs::vscluel>().connected())
        {
          vscluel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Ac6cSignalInputs::vscloel>().connected())
        {
          vscloel_on_ = ONE<RealT>;
        }

        const ScalarT vfe = Ke_ * ve + SB_ * Math::qramp(ve - SA_) + Kd_ * ifd;
        const ScalarT vh1 = Math::clamp(Kh_ * (vfe - Vfelim_), ZERO<RealT>, Vhmax_);
        const ScalarT ev  = vref + vs + uel1_ * vuel + oel1_ * voel + scl1_ * vscl - ec;
        const ScalarT xa  = Ka_ * ev;
        const ScalarT xll{std::clamp(static_cast<RealT>(xa), VaMin_, VaMax_)};
        const ScalarT va  = Math::clamp(Math::leadlag(xa, xll, Tc_, Tb_), VaMin_, VaMax_);
        const ScalarT vh  = va + uel2_ * vuel_on_ * (Math::max(va, vuel) - va);
        const ScalarT vhv = vh + scl2_ * vscluel_on_ * (Math::max(vh, vscluel) - vh);
        const ScalarT vl  = vhv + oel2_ * voel_on_ * (Math::min(vhv, voel) - vhv);
        const ScalarT vlv = vl + scl2_ * vscloel_on_ * (Math::min(vl, vscloel) - vl);

        y[VE]    = ve_;
        y[VC]    = ec;
        y[XA]    = xa;
        y[XLL]   = xll;
        y[XH]    = vh1;
        y[EV]    = ev;
        y[VA]    = va;
        y[VHV]   = vhv;
        y[EFE]   = Math::clamp(vlv - vh1, ec * Eefmin_, ec * Eefmax_);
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
      int Ac6c<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VE]  = true;
        tag_[VC]  = true;
        tag_[XA]  = true;
        tag_[XLL] = true;
        tag_[XH]  = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Ac6c<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VR]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Ac6c<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Ac6c<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Ac6c<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Ac6c<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT ve    = y[VE];
        const ScalarT vc    = y[VC];
        const ScalarT xa    = y[XA];
        const ScalarT xll   = y[XLL];
        const ScalarT xh    = y[XH];
        const ScalarT ev    = y[EV];
        const ScalarT va    = y[VA];
        const ScalarT vhv   = y[VHV];
        const ScalarT efe   = y[EFE];
        const ScalarT vfe   = y[VFE];
        const ScalarT vrect = y[VRECT];
        const ScalarT efd   = y[EFD];

        const ScalarT ve_dot  = yp[VE];
        const ScalarT vc_dot  = yp[VC];
        const ScalarT xa_dot  = yp[XA];
        const ScalarT xll_dot = yp[XLL];
        const ScalarT xh_dot  = yp[XH];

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

        const ScalarT u1  = Math::leadlag(Ka_ * ev, xa, Tk_, Ta_);
        const ScalarT vh  = va + uel2_ * vuel_on_ * (Math::max(va, vuel) - va);
        const ScalarT vl  = vhv + oel2_ * voel_on_ * (Math::min(vhv, voel) - vhv);
        const ScalarT vlv = vl + scl2_ * vscloel_on_ * (Math::min(vl, vscloel) - vl);
        const ScalarT vh1 = Math::clamp(Kh_ * (vfe - Vfelim_), ZERO<RealT>, Vhmax_);
        const ScalarT vf  = Math::leadlag(vh1, xh, Tj_, Th_);

        f[VE]    = -ve_dot + awfe<ScalarT>(ve, vfe, (efe - vfe) / Te_, Vemin_, Vfemax_);
        f[VC]    = -vc_dot + (ec - vc) / Tr_;
        f[XA]    = -xa_dot + (Ka_ * ev - xa) / Ta_;
        f[XLL]   = -xll_dot + Math::antiwindup(xll, (u1 - xll) / Tb_, VaMin_, VaMax_);
        f[XH]    = -xh_dot + (vh1 - xh) / Th_;
        f[EV]    = -ev + vref + vs + uel1_ * vuel + oel1_ * voel + scl1_ * vscl - vc;
        f[VA]    = -va + Math::clamp(Math::leadlag(u1, xll, Tc_, Tb_), VaMin_, VaMax_);
        f[VHV]   = -vhv + vh + scl2_ * vscluel_on_ * (Math::max(vh, vscluel) - vh);
        f[EFE]   = -efe + Math::clamp(vlv - vf, ec * Eefmin_, ec * Eefmax_);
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
      void Ac6c<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Ac6c");
        const Model::ParameterReader    reader(data, "Ac6c");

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

        OEL_    = reader.readInteger(Params::OEL).value_or(OEL_);
        UEL_    = reader.readInteger(Params::UEL).value_or(UEL_);
        SCL_    = reader.readInteger(Params::SCL).value_or(SCL_);
        Tr_     = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Ka_     = reader.readReal(Params::Ka).value_or(Ka_);
        Ta_     = reader.readNonNegative(Params::Ta).value_or(Ta_);
        Tk_     = reader.readNonNegative(Params::Tk).value_or(Tk_);
        Tb_     = reader.readNonNegative(Params::Tb).value_or(Tb_);
        Tc_     = reader.readNonNegative(Params::Tc).value_or(Tc_);
        VaMax_  = reader.readReal(Params::VaMax).value_or(VaMax_);
        VaMin_  = reader.readReal(Params::VaMin).value_or(VaMin_);
        Eefmax_ = reader.readReal(Params::Eefmax).value_or(Eefmax_);
        Eefmin_ = reader.readReal(Params::Eefmin).value_or(Eefmin_);
        Te_     = reader.readNonNegative(Params::Te).value_or(Te_);
        Vfelim_ = reader.readReal(Params::Vfelim).value_or(Vfelim_);
        Kh_     = reader.readNonNegative(Params::Kh).value_or(Kh_);
        Vhmax_  = reader.readReal(Params::Vhmax).value_or(Vhmax_);
        Th_     = reader.readNonNegative(Params::Th).value_or(Th_);
        Tj_     = reader.readNonNegative(Params::Tj).value_or(Tj_);
        Kc_     = reader.readNonNegative(Params::Kc).value_or(Kc_);
        Kd_     = reader.readReal(Params::Kd).value_or(Kd_);
        Ke_     = reader.readReal(Params::Ke).value_or(Ke_);
        E1_     = reader.readReal(Params::E1).value_or(E1_);
        SE1_    = reader.readReal(Params::SE1).value_or(SE1_);
        E2_     = reader.readReal(Params::E2).value_or(E2_);
        SE2_    = reader.readReal(Params::SE2).value_or(SE2_);
        Vfemax_ = reader.readReal(Params::Vfemax).value_or(Vfemax_);
        Vemin_  = reader.readReal(Params::Vemin).value_or(Vemin_);
        Spdmlt_ = reader.readBool(Params::Spdmlt).value_or(Spdmlt_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Ac6c<scalar_type, index_type>::initializeMonitor()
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
        monitor_->set(Variable::va, [this]
                      { return y_.getData()[VA]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Ac6c<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<AC6C_MANIFEST>({&Tr_, &Ta_, &Tb_, &Te_, &Th_});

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
