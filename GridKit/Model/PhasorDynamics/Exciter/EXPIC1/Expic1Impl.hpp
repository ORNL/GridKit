/**
 * @file Expic1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the EXPIC1 exciter model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <limits>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXPIC1/Expic1.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXPIC1/Expic1Data.hpp>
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
       * @brief Construct a EXPIC1 exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Expic1<scalar_type, index_type>::Expic1(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Expic1InternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Expic1ExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Expic1CouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Expic1<scalar_type, index_type>::~Expic1() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Expic1<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Expic1SignalOutputs::efd>())
        {
          port.link(&y[EFD], &indices[EFD]);
        }
        return 0;
      }

      /**
       * @brief Validate the EXPIC1 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Expic1<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Expic1");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Ka_ > ZERO<RealT>, "Ka must be positive");
        checks.check(Vr2_ < Vr1_, "Vr2 must be less than Vr1");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(Efdmin_ < Efdmax_, "Efdmin must be less than Efdmax");
        checks.check(src_on_ * Kc_ == ZERO<RealT> || ports_.in.template get<Expic1SignalInputs::ifd>().connected(), "ifd signal is required when Kc is nonzero");
        checks.check(Ki_ == ZERO<RealT> || (ports_.in.template get<Expic1SignalInputs::ir>().connected() && ports_.in.template get<Expic1SignalInputs::ii>().connected()), "ir and ii signals are required when Ki is nonzero");

        const bool sb_disabled = SE1_ == ZERO<RealT> && SE2_ == ZERO<RealT>;
        const bool sb_ordered  = (E2_ > E1_ && SE2_ > SE1_) || (E2_ < E1_ && SE2_ < SE1_);
        checks.check(SE1_ >= ZERO<RealT> && SE2_ >= ZERO<RealT>, "SE1 and SE2 must be non-negative");
        checks.check(sb_disabled || (E1_ > ZERO<RealT> && E2_ > ZERO<RealT> && sb_ordered), "E1/E2 must be positive and ordered consistently with SE1/SE2");
        checks.check(ports_.out.template get<Expic1SignalOutputs::efd>().connected(), "efd output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Expic1<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Expic1: cannot initialize with invalid configuration\n";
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
        const ScalarT vref{vref_};
        const ScalarT vuel{vuel_};
        const ScalarT vs{vs_};
        const ScalarT voel{voel_};
        const ScalarT ir{this->toComponentBase(ir_)};
        const ScalarT ii{this->toComponentBase(ii_)};
        const ScalarT ifd{ifd_};

        if (ports_.in.template get<Expic1SignalInputs::vuel>().connected())
        {
          vuel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Expic1SignalInputs::voel>().connected())
        {
          voel_on_ = ONE<RealT>;
        }

        const ScalarT srci = Kp_ * vti + Ki_ * ir;
        const ScalarT srcr = Kp_ * vtr - Ki_ * ii;
        const ScalarT vsrc = std::sqrt(srcr * srcr + srci * srci + std::numeric_limits<RealT>::epsilon());
        const ScalarT fex  = rectifier(src_on_ * Kc_ * ifd / vsrc);
        const ScalarT vb   = src_on_ * vsrc * fex + ONE<RealT> - src_on_;
        const ScalarT se   = SB_ * Math::qramp(efd - SA_);
        const ScalarT e0   = exc_on_ * (Ke_ * efd + se) + (ONE<RealT> - exc_on_) * efd;
        const ScalarT vr   = e0 / vb;

        y[EFD]  = efd_;
        y[ET]   = ec;
        y[XA]   = vr;
        y[XR1]  = vr;
        y[XR2]  = vr;
        y[VF1]  = vr;
        y[XF2]  = vr;
        y[EV]   = vref + vs + vuel_on_ * vuel + voel_on_ * voel - ec;
        y[VA]   = vr;
        y[VR]   = vr;
        y[SE]   = se;
        y[VSRC] = vsrc;
        y[FEX]  = fex;
        y[VB]   = vb;

        w[VREF] = ScalarT{vref_};
        w[VUEL] = ScalarT{vuel_};
        w[VS]   = ScalarT{vs_};
        w[VOEL] = ScalarT{voel_};
        w[IR]   = ScalarT{ir_};
        w[II]   = ScalarT{ii_};
        w[IFD]  = ScalarT{ifd_};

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
      int Expic1<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[EFD] = true;
        tag_[ET]  = true;
        tag_[XA]  = true;
        tag_[XR1] = true;
        tag_[XR2] = true;
        tag_[VF1] = true;
        tag_[XF2] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Expic1<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VREAL]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Expic1<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VREAL]        = bus->Vr();
        w[VIMAG]        = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Expic1<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Expic1<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Expic1<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT efd  = y[EFD];
        const ScalarT et   = y[ET];
        const ScalarT xa   = y[XA];
        const ScalarT xr1  = y[XR1];
        const ScalarT xr2  = y[XR2];
        const ScalarT vf1  = y[VF1];
        const ScalarT xf2  = y[XF2];
        const ScalarT ev   = y[EV];
        const ScalarT va   = y[VA];
        const ScalarT vr   = y[VR];
        const ScalarT se   = y[SE];
        const ScalarT vsrc = y[VSRC];
        const ScalarT fex  = y[FEX];
        const ScalarT vb   = y[VB];

        const ScalarT efd_dot = yp[EFD];
        const ScalarT et_dot  = yp[ET];
        const ScalarT xa_dot  = yp[XA];
        const ScalarT xr1_dot = yp[XR1];
        const ScalarT xr2_dot = yp[XR2];
        const ScalarT vf1_dot = yp[VF1];
        const ScalarT xf2_dot = yp[XF2];

        const ScalarT vref = w[VREF];
        const ScalarT vuel = w[VUEL];
        const ScalarT vs   = w[VS];
        const ScalarT voel = w[VOEL];
        const ScalarT ir   = this->toComponentBase(w[IR]);
        const ScalarT ii   = this->toComponentBase(w[II]);
        const ScalarT ifd  = w[IFD];

        const ScalarT ec  = std::sqrt(w[VREAL] * w[VREAL] + w[VIMAG] * w[VIMAG]);
        const ScalarT vtr = w[VREAL];
        const ScalarT vti = w[VIMAG];

        const ScalarT upi  = Ka_ * Ta1_ * ev + xa;
        const ScalarT vf   = Kf_ / Tf2_ * (vf1 - xf2);
        const ScalarT srcr = Kp_ * vtr - Ki_ * ii;
        const ScalarT srci = Kp_ * vti + Ki_ * ir;
        const ScalarT e0   = Math::clamp(vb * vr, Efdmin_, Efdmax_);

        f[EFD]  = -efd_dot + (e0 - exc_on_ * (Ke_ * efd + se) - (ONE<RealT> - exc_on_) * efd) / Tex_;
        f[ET]   = -et_dot + (ec - et) / Tr_;
        f[XA]   = -xa_dot + Math::antiwindup(upi, Ka_ * ev, Vr2_, Vr1_);
        f[XR1]  = -xr1_dot + (va - xr1) / Ta2_;
        f[XR2]  = -xr2_dot + (xr1 - xr2) / Ta4_;
        f[VF1]  = -vf1_dot + (vr - vf1) / Tf1_;
        f[XF2]  = -xf2_dot + (vf1 - xf2) / Tf2_;
        f[EV]   = -ev + vref + vs + vuel_on_ * vuel + voel_on_ * voel - et - vf;
        f[VA]   = -va + Math::clamp(upi, Vr2_, Vr1_);
        f[VR]   = -vr + Math::clamp(Math::leadlag(xr1, xr2, Ta3_, Ta4_), Vrmin_, Vrmax_);
        f[SE]   = -se + SB_ * Math::qramp(efd - SA_);
        f[VSRC] = -vsrc + std::sqrt(srcr * srcr + srci * srci + std::numeric_limits<RealT>::epsilon());
        f[FEX]  = -fex + rectifier(src_on_ * Kc_ * ifd / vsrc);
        f[VB]   = -vb + src_on_ * vsrc * fex + ONE<RealT> - src_on_;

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
      void Expic1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Expic1");
        const Model::ParameterReader    reader(data, "Expic1");

        efd_  = initial_values.requireReal(InitialValue::efd);
        vref_ = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vuel_ = initial_values.readReal(InitialValue::vuel).value_or(vuel_);
        vs_   = initial_values.readReal(InitialValue::vs).value_or(vs_);
        voel_ = initial_values.readReal(InitialValue::voel).value_or(voel_);
        ir_   = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_   = initial_values.readReal(InitialValue::ii).value_or(ii_);
        ifd_  = initial_values.readReal(InitialValue::ifd).value_or(ifd_);

        mva_    = reader.readReal(Params::mva).value_or(mva_);
        Tr_     = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Ka_     = reader.readReal(Params::Ka).value_or(Ka_);
        Ta1_    = reader.readNonNegative(Params::Ta1).value_or(Ta1_);
        Vr1_    = reader.readReal(Params::Vr1).value_or(Vr1_);
        Vr2_    = reader.readReal(Params::Vr2).value_or(Vr2_);
        Ta2_    = reader.readNonNegative(Params::Ta2).value_or(Ta2_);
        Ta3_    = reader.readNonNegative(Params::Ta3).value_or(Ta3_);
        Ta4_    = reader.readNonNegative(Params::Ta4).value_or(Ta4_);
        Vrmax_  = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_  = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Kf_     = reader.readReal(Params::Kf).value_or(Kf_);
        Tf1_    = reader.readNonNegative(Params::Tf1).value_or(Tf1_);
        Tf2_    = reader.readNonNegative(Params::Tf2).value_or(Tf2_);
        Efdmax_ = reader.readReal(Params::Efdmax).value_or(Efdmax_);
        Efdmin_ = reader.readReal(Params::Efdmin).value_or(Efdmin_);
        Ke_     = reader.readReal(Params::Ke).value_or(Ke_);
        Te_     = reader.readNonNegative(Params::Te).value_or(Te_);
        E1_     = reader.readReal(Params::E1).value_or(E1_);
        SE1_    = reader.readReal(Params::SE1).value_or(SE1_);
        E2_     = reader.readReal(Params::E2).value_or(E2_);
        SE2_    = reader.readReal(Params::SE2).value_or(SE2_);
        Kp_     = reader.readNonNegative(Params::Kp).value_or(Kp_);
        Ki_     = reader.readNonNegative(Params::Ki).value_or(Ki_);
        Kc_     = reader.readNonNegative(Params::Kc).value_or(Kc_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Expic1<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[EFD]; });
        monitor_->set(Variable::et, [this]
                      { return y_.getData()[ET]; });
        monitor_->set(Variable::va, [this]
                      { return y_.getData()[VA]; });
        monitor_->set(Variable::vr1, [this]
                      { return y_.getData()[XR1]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[VR]; });
        monitor_->set(Variable::vf1, [this]
                      { return y_.getData()[VF1]; });
        monitor_->set(Variable::vf, [this]
                      { return Kf_ / Tf2_ * (y_.getData()[VF1] - y_.getData()[XF2]); });
        monitor_->set(Variable::vb, [this]
                      { return y_.getData()[VB]; });
        monitor_->set(Variable::in, [this]
                      { return src_on_ * Kc_ * w_.getData()[IFD] / y_.getData()[VSRC]; });
        monitor_->set(Variable::fex, [this]
                      { return y_.getData()[FEX]; });
        monitor_->set(Variable::se, [this]
                      { return y_.getData()[SE]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Expic1<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<EXPIC1_MANIFEST>({&Tr_, &Ta2_, &Ta4_, &Tf1_, &Tf2_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        std::tie(SA_, SB_) = saturationCoefficients(E1_, SE1_, E2_, SE2_);

        if (Kp_ != ZERO<RealT> || Ki_ != ZERO<RealT>)
        {
          src_on_ = ONE<RealT>;
        }
        if (Te_ > ZERO<RealT>)
        {
          exc_on_ = ONE<RealT>;
        }
        Tex_ = std::max(Te_, TIME_CONSTANT_MINIMUM<RealT>);
      }

    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
