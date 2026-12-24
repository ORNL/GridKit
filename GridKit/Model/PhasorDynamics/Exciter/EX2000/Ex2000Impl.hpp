/**
 * @file Ex2000Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the EX2000 exciter model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EX2000/Ex2000.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EX2000/Ex2000Data.hpp>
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
       * @brief Construct a EX2000 exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Ex2000<scalar_type, index_type>::Ex2000(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Ex2000InternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Ex2000ExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Ex2000CouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Ex2000<scalar_type, index_type>::~Ex2000() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Ex2000<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Ex2000SignalOutputs::efd>())
        {
          port.link(&y[EFD], &indices[EFD]);
        }
        return 0;
      }

      /**
       * @brief Validate the EX2000 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Ex2000<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Ex2000");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(!FCL_, "the field-current limiter is not modeled; FCL must be false");
        checks.check(Kpr_ != ZERO<RealT> || Kir_ != ZERO<RealT>, "Kpr and Kir must not both be zero");
        checks.check(Kpa_ != ZERO<RealT> || Kia_ != ZERO<RealT>, "Kpa and Kia must not both be zero");
        checks.check(Kp_ > ZERO<RealT>, "Kp must be positive");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(VaMin_ < VaMax_, "VaMin must be less than VaMax");
        checks.check((Kc_ == ZERO<RealT> && Kd_ == ZERO<RealT>) || ports_.in.template get<Ex2000SignalInputs::ifd>().connected(), "ifd signal is required when Kc or Kd is nonzero");
        checks.check(Krcc_ == ZERO<RealT> || (ports_.in.template get<Ex2000SignalInputs::ir>().connected() && ports_.in.template get<Ex2000SignalInputs::ii>().connected()), "ir and ii signals are required when Krcc is nonzero");
        checks.check(!MinGate2_ || ports_.in.template get<Ex2000SignalInputs::freq>().connected(), "freq signal is required when MinGate2 is enabled");

        const bool sb_disabled = SE1_ == ZERO<RealT> && SE2_ == ZERO<RealT>;
        const bool sb_ordered  = (E2_ > E1_ && SE2_ > SE1_) || (E2_ < E1_ && SE2_ < SE1_);
        checks.check(SE1_ >= ZERO<RealT> && SE2_ >= ZERO<RealT>, "SE1 and SE2 must be non-negative");
        checks.check(sb_disabled || (E1_ > ZERO<RealT> && E2_ > ZERO<RealT> && sb_ordered), "E1/E2 must be positive and ordered consistently with SE1/SE2");
        checks.check(ports_.out.template get<Ex2000SignalOutputs::efd>().connected(), "efd output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Ex2000<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Ex2000: cannot initialize with invalid configuration\n";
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
        const ScalarT freq{freq_};
        const ScalarT vref{vref_};
        const ScalarT vs{vs_};
        const ScalarT vuel{vuel_};
        const ScalarT voel{voel_};

        if (ports_.in.template get<Ex2000SignalInputs::vuel>().connected())
        {
          vuel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Ex2000SignalInputs::voel>().connected())
        {
          voel_on_ = ONE<RealT>;
        }

        const ScalarT vfe  = Ke_ * ve + SB_ * Math::qramp(ve - SA_) + Kd_ * ifd;
        const ScalarT iq   = (vti * ir - vtr * ii) / ec;
        const ScalarT vsum = vref + vs + vuel_on_ * vuel - Krcc_ * iq;
        const ScalarT vg   = vsum + vhz_on_ * (Math::min(vsum, Kvhz_ * freq) - vsum);
        const ScalarT vrl  = Math::min(vg, Reflimp_);
        const ScalarT ev   = vrl + voel_on_ * voel - ec;
        const ScalarT va   = vfe / (Kp_ * ec);

        ScalarT amplifier_error{ZERO<RealT>};
        if (Kia_ == ZERO<RealT>)
        {
          amplifier_error = va / Kpa_;
        }

        const ScalarT vpi = amplifier_error + KF1_ * efd + KF2_ * vfe;

        y[VE]   = ve_;
        y[VC]   = ec;
        y[XA]   = va - Kpa_ * amplifier_error;
        y[XR]   = vpi - Kpr_ * ev;
        y[IQ]   = iq;
        y[VSUM] = vsum;
        y[VRL]  = vrl;
        y[EV]   = ev;
        y[VPI]  = vpi;
        y[EA]   = amplifier_error;
        y[VA]   = va;
        y[VR]   = vfe;
        y[VFE]  = vfe;
        y[EFD]  = efd_;

        w[IFD]  = ScalarT{ifd_};
        w[IR]   = ScalarT{ir_};
        w[II]   = ScalarT{ii_};
        w[FREQ] = ScalarT{freq_};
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
      int Ex2000<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VE] = true;
        tag_[VC] = true;
        tag_[XA] = true;
        tag_[XR] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Ex2000<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VREAL]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Ex2000<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VREAL]        = bus->Vr();
        w[VIMAG]        = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Ex2000<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Ex2000<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Ex2000<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT ve   = y[VE];
        const ScalarT vc   = y[VC];
        const ScalarT xa   = y[XA];
        const ScalarT xr   = y[XR];
        const ScalarT iq   = y[IQ];
        const ScalarT vsum = y[VSUM];
        const ScalarT vrl  = y[VRL];
        const ScalarT ev   = y[EV];
        const ScalarT vpi  = y[VPI];
        const ScalarT ea   = y[EA];
        const ScalarT va   = y[VA];
        const ScalarT vr   = y[VR];
        const ScalarT vfe  = y[VFE];
        const ScalarT efd  = y[EFD];

        const ScalarT ve_dot = yp[VE];
        const ScalarT vc_dot = yp[VC];
        const ScalarT xa_dot = yp[XA];
        const ScalarT xr_dot = yp[XR];

        const ScalarT ifd  = w[IFD];
        const ScalarT ir   = this->toComponentBase(w[IR]);
        const ScalarT ii   = this->toComponentBase(w[II]);
        const ScalarT freq = w[FREQ];
        const ScalarT vref = w[VREF];
        const ScalarT vs   = w[VS];
        const ScalarT vuel = w[VUEL];
        const ScalarT voel = w[VOEL];

        const ScalarT ec  = std::sqrt(w[VREAL] * w[VREAL] + w[VIMAG] * w[VIMAG]);
        const ScalarT vtr = w[VREAL];
        const ScalarT vti = w[VIMAG];

        const ScalarT vg  = vsum + vhz_on_ * (Math::min(vsum, Kvhz_ * freq) - vsum);
        const ScalarT upi = Kpr_ * ev + xr;
        const ScalarT ua  = Kpa_ * ea + xa;

        f[VE]   = -ve_dot + awfe<ScalarT>(ve, vfe, (vr - vfe) / Te_, Vemin_, Vfemax_);
        f[VC]   = -vc_dot + (ec - vc) / Tr_;
        f[XA]   = -xa_dot + Math::antiwindup(ua, Kia_ * ea, VaMin_, VaMax_);
        f[XR]   = -xr_dot + Math::antiwindup(upi, Kir_ * ev, Vrmin_, Vrmax_);
        f[IQ]   = -iq + (vti * ir - vtr * ii) / ec;
        f[VSUM] = -vsum + vref + vs + vuel_on_ * vuel - Krcc_ * iq;
        f[VRL]  = -vrl + Math::min(vg, Reflimp_);
        f[EV]   = -ev + vrl + voel_on_ * voel - vc;
        f[VPI]  = -vpi + Math::clamp(upi, Vrmin_, Vrmax_);
        f[EA]   = -ea + vpi - KF1_ * efd - KF2_ * vfe;
        f[VA]   = -va + Math::clamp(ua, VaMin_, VaMax_);
        f[VR]   = -vr + Math::max(Kp_ * ec * va, -Kl_ * vfe);
        f[VFE]  = -vfe + Ke_ * ve + SB_ * Math::qramp(ve - SA_) + Kd_ * ifd;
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
      void Ex2000<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Ex2000");
        const Model::ParameterReader    reader(data, "Ex2000");

        efd_  = initial_values.requireReal(InitialValue::efd);
        ve_   = initial_values.requireReal(InitialValue::ve);
        ifd_  = initial_values.readReal(InitialValue::ifd).value_or(ifd_);
        ir_   = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_   = initial_values.readReal(InitialValue::ii).value_or(ii_);
        freq_ = initial_values.readReal(InitialValue::freq).value_or(freq_);
        vref_ = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vs_   = initial_values.readReal(InitialValue::vs).value_or(vs_);
        vuel_ = initial_values.readReal(InitialValue::vuel).value_or(vuel_);
        voel_ = initial_values.readReal(InitialValue::voel).value_or(voel_);

        mva_      = reader.readReal(Params::mva).value_or(mva_);
        FCL_      = reader.readBool(Params::FCL).value_or(FCL_);
        MinGate2_ = reader.readBool(Params::MinGate2).value_or(MinGate2_);
        Kpr_      = reader.readReal(Params::Kpr).value_or(Kpr_);
        Kir_      = reader.readReal(Params::Kir).value_or(Kir_);
        Vrmax_    = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_    = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Kpa_      = reader.readReal(Params::Kpa).value_or(Kpa_);
        Kia_      = reader.readReal(Params::Kia).value_or(Kia_);
        VaMax_    = reader.readReal(Params::VaMax).value_or(VaMax_);
        VaMin_    = reader.readReal(Params::VaMin).value_or(VaMin_);
        Kp_       = reader.readReal(Params::Kp).value_or(Kp_);
        Kl_       = reader.readNonNegative(Params::Kl).value_or(Kl_);
        Te_       = reader.readNonNegative(Params::Te).value_or(Te_);
        Vfemax_   = reader.readReal(Params::Vfemax).value_or(Vfemax_);
        Ke_       = reader.readReal(Params::Ke).value_or(Ke_);
        Kc_       = reader.readNonNegative(Params::Kc).value_or(Kc_);
        Kd_       = reader.readReal(Params::Kd).value_or(Kd_);
        KF1_      = reader.readReal(Params::KF1).value_or(KF1_);
        KF2_      = reader.readReal(Params::KF2).value_or(KF2_);
        E1_       = reader.readReal(Params::E1).value_or(E1_);
        SE1_      = reader.readReal(Params::SE1).value_or(SE1_);
        E2_       = reader.readReal(Params::E2).value_or(E2_);
        SE2_      = reader.readReal(Params::SE2).value_or(SE2_);
        Kvhz_     = reader.readReal(Params::Kvhz).value_or(Kvhz_);
        Krcc_     = reader.readReal(Params::Krcc).value_or(Krcc_);
        Tr_       = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Vemin_    = reader.readReal(Params::Vemin).value_or(Vemin_);
        Reflimp_  = reader.readReal(Params::Reflimp).value_or(Reflimp_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Ex2000<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[EFD]; });
        monitor_->set(Variable::ve, [this]
                      { return y_.getData()[VE]; });
        monitor_->set(Variable::va, [this]
                      { return y_.getData()[VA]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[VR]; });
        monitor_->set(Variable::vfe, [this]
                      { return y_.getData()[VFE]; });
        monitor_->set(Variable::vrefl, [this]
                      { return y_.getData()[VRL]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Ex2000<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<EX2000_MANIFEST>({&Te_, &Tr_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        std::tie(SA_, SB_) = saturationCoefficients(E1_, SE1_, E2_, SE2_);

        if (MinGate2_)
        {
          vhz_on_ = ONE<RealT>;
        }
      }

    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
