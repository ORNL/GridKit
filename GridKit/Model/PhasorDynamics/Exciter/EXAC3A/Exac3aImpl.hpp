/**
 * @file Exac3aImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the EXAC3A exciter model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXAC3A/Exac3a.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXAC3A/Exac3aData.hpp>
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
       * @brief Construct a EXAC3A exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Exac3a<scalar_type, index_type>::Exac3a(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Exac3aInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Exac3aExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Exac3aCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Exac3a<scalar_type, index_type>::~Exac3a() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Exac3a<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Exac3aSignalOutputs::efd>())
        {
          port.link(&y[EFD], &indices[EFD]);
        }
        return 0;
      }

      /**
       * @brief Validate the EXAC3A configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Exac3a<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Exac3a");

        bus_ports_.verify(checks, this->parent_);

        checks.check(Ka_ > ZERO<RealT>, "Ka must be positive");
        checks.check(Kr_ > ZERO<RealT>, "Kr must be positive");
        checks.check(Kl1_ > ZERO<RealT>, "Kl1 must be positive");
        checks.check(Kfa_ > ZERO<RealT>, "Kfa must be positive");
        checks.check(VaMin_ < VaMax_, "VaMin must be less than VaMax");
        checks.check((Kc_ == ZERO<RealT> && Kd_ == ZERO<RealT>) || ports_.in.template get<Exac3aSignalInputs::ifd>().connected(), "ifd signal is required when Kc or Kd is nonzero");

        const bool sb_disabled = SE1_ == ZERO<RealT> && SE2_ == ZERO<RealT>;
        const bool sb_ordered  = (E2_ > E1_ && SE2_ > SE1_) || (E2_ < E1_ && SE2_ < SE1_);
        checks.check(SE1_ >= ZERO<RealT> && SE2_ >= ZERO<RealT>, "SE1 and SE2 must be non-negative");
        checks.check(sb_disabled || (E1_ > ZERO<RealT> && E2_ > ZERO<RealT> && sb_ordered), "E1/E2 must be positive and ordered consistently with SE1/SE2");
        checks.check(ports_.out.template get<Exac3aSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Exac3a<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Exac3a: cannot initialize with invalid configuration\n";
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
        const ScalarT ifd{ifd_};
        const ScalarT vref{vref_};
        const ScalarT vs{vs_};
        const ScalarT vuel{vuel_};
        const ScalarT voel{voel_};

        if (ports_.in.template get<Exac3aSignalInputs::vuel>().connected())
        {
          vuel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Exac3aSignalInputs::voel>().connected())
        {
          voel_on_ = ONE<RealT>;
        }

        const ScalarT ev = vref + vs + vuel_on_ * vuel + voel_on_ * voel - ec;
        const ScalarT vn = Kf_ * efd + (Kn_ - Kf_) * Math::ramp(efd - Efdn_);
        const ScalarT va{std::clamp(static_cast<RealT>(Ka_ * ev), VaMin_, VaMax_)};

        y[VE]     = ve_;
        y[VC]     = ec;
        y[VA]     = va;
        y[XLL]    = ev;
        y[XF]     = vn;
        y[EV]     = ev;
        y[VR]     = Kr_ * efd * va;
        y[VFE]    = Ke_ * ve + SB_ * Math::qramp(ve - SA_) + Kd_ * ifd;
        y[VFEMAX] = (Kl1_ * ec + vs + vref - ec) / (Kfa_ * Kl1_);
        y[VRECT]  = ve * rectifier(Kc_ * ifd / ve);
        y[EFD]    = efd_;

        w[OMEGA] = ScalarT{speed_};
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
      int Exac3a<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VE]  = true;
        tag_[VC]  = true;
        tag_[VA]  = true;
        tag_[XLL] = true;
        tag_[XF]  = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Exac3a<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VREAL]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Exac3a<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VREAL]        = bus->Vr();
        w[VIMAG]        = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Exac3a<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Exac3a<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Exac3a<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT ve     = y[VE];
        const ScalarT vc     = y[VC];
        const ScalarT va     = y[VA];
        const ScalarT xll    = y[XLL];
        const ScalarT xf     = y[XF];
        const ScalarT ev     = y[EV];
        const ScalarT vr     = y[VR];
        const ScalarT vfe    = y[VFE];
        const ScalarT vfemax = y[VFEMAX];
        const ScalarT vrect  = y[VRECT];
        const ScalarT efd    = y[EFD];

        const ScalarT ve_dot  = yp[VE];
        const ScalarT vc_dot  = yp[VC];
        const ScalarT va_dot  = yp[VA];
        const ScalarT xll_dot = yp[XLL];
        const ScalarT xf_dot  = yp[XF];

        const ScalarT omega = w[OMEGA];
        const ScalarT ifd   = w[IFD];
        const ScalarT vref  = w[VREF];
        const ScalarT vs    = w[VS];
        const ScalarT vuel  = w[VUEL];
        const ScalarT voel  = w[VOEL];

        const ScalarT ec = std::sqrt(w[VREAL] * w[VREAL] + w[VIMAG] * w[VIMAG]);

        const ScalarT vn = Kf_ * efd + (Kn_ - Kf_) * Math::ramp(efd - Efdn_);
        const ScalarT vf = (vn - xf) / Tf_;

        f[VE]     = -ve_dot + awve(vrect, vfe, (vr - vfe) / Te_, Vlv_, vfemax);
        f[VC]     = -vc_dot + (ec - vc) / Tr_;
        f[VA]     = -va_dot + Math::antiwindup(va, (Ka_ * (Math::leadlag(ev, xll, Tc_, Tb_) - vf) - va) / Ta_, VaMin_, VaMax_);
        f[XLL]    = -xll_dot + (ev - xll) / Tb_;
        f[XF]     = -xf_dot + (vn - xf) / Tf_;
        f[EV]     = -ev + vref + vs + vuel_on_ * vuel + voel_on_ * voel - vc;
        f[VR]     = -vr + Kr_ * efd * va;
        f[VFE]    = -vfe + Ke_ * ve + SB_ * Math::qramp(ve - SA_) + Kd_ * ifd;
        f[VFEMAX] = -vfemax + (Kl1_ * vc + vs + vref - vc - vf) / (Kfa_ * Kl1_);
        f[VRECT]  = -vrect + ve * rectifier(Kc_ * ifd / ve);
        f[EFD]    = -efd + vrect + omega * vrect;

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Smooth anti-windup derivative of the limited alternator voltage
       *
       * The lower limit blocks decay when the rectifier output @p vrect is below @p vlv, and the field-current limit blocks growth when the feedback @p vfe exceeds @p vfemax.
       *
       * @param[in] vrect Rectifier output voltage.
       * @param[in] vfe Exciter field-current feedback.
       * @param[in] f Unconstrained derivative of the alternator voltage.
       * @param[in] vlv Lower limit of @p vrect.
       * @param[in] vfemax Upper limit of @p vfe.
       * @return Anti-windup-limited derivative.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Exac3a<scalar_type, index_type>::awve(ScalarT vrect, ScalarT vfe, ScalarT f, RealT vlv, ScalarT vfemax)
      {
        const ScalarT above = Math::above(vrect, vlv);
        const ScalarT below = Math::below(vfe - vfemax, ZERO<RealT>);
        return (above * below + (ONE<RealT> - below) * Math::sigmoid(-f) + (ONE<RealT> - above) * Math::sigmoid(f)) * f;
      }

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. The operating point supplies the required values.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Exac3a<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Exac3a");
        const Model::ParameterReader    reader(data, "Exac3a");

        efd_   = initial_values.requireReal(InitialValue::efd);
        ve_    = initial_values.requireReal(InitialValue::ve);
        speed_ = initial_values.readReal(InitialValue::speed).value_or(speed_);
        ifd_   = initial_values.readReal(InitialValue::ifd).value_or(ifd_);
        vref_  = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vs_    = initial_values.readReal(InitialValue::vs).value_or(vs_);
        vuel_  = initial_values.readReal(InitialValue::vuel).value_or(vuel_);
        voel_  = initial_values.readReal(InitialValue::voel).value_or(voel_);

        Tr_    = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Tb_    = reader.readNonNegative(Params::Tb).value_or(Tb_);
        Tc_    = reader.readNonNegative(Params::Tc).value_or(Tc_);
        Ka_    = reader.readReal(Params::Ka).value_or(Ka_);
        Ta_    = reader.readNonNegative(Params::Ta).value_or(Ta_);
        VaMax_ = reader.readReal(Params::VaMax).value_or(VaMax_);
        VaMin_ = reader.readReal(Params::VaMin).value_or(VaMin_);
        Te_    = reader.readNonNegative(Params::Te).value_or(Te_);
        Klv_   = reader.readNonNegative(Params::Klv).value_or(Klv_);
        Kr_    = reader.readReal(Params::Kr).value_or(Kr_);
        Kf_    = reader.readReal(Params::Kf).value_or(Kf_);
        Tf_    = reader.readNonNegative(Params::Tf).value_or(Tf_);
        Kn_    = reader.readReal(Params::Kn).value_or(Kn_);
        Efdn_  = reader.readReal(Params::Efdn).value_or(Efdn_);
        Kc_    = reader.readNonNegative(Params::Kc).value_or(Kc_);
        Kd_    = reader.readReal(Params::Kd).value_or(Kd_);
        Ke_    = reader.readReal(Params::Ke).value_or(Ke_);
        Vlv_   = reader.readReal(Params::Vlv).value_or(Vlv_);
        E1_    = reader.readReal(Params::E1).value_or(E1_);
        SE1_   = reader.readReal(Params::SE1).value_or(SE1_);
        E2_    = reader.readReal(Params::E2).value_or(E2_);
        SE2_   = reader.readReal(Params::SE2).value_or(SE2_);
        Kl1_   = reader.readReal(Params::Kl1).value_or(Kl1_);
        Kfa_   = reader.readReal(Params::Kfa).value_or(Kfa_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Exac3a<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[EFD]; });
        monitor_->set(Variable::ve, [this]
                      { return y_.getData()[VE]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[VR]; });
        monitor_->set(Variable::vfe, [this]
                      { return y_.getData()[VFE]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Exac3a<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<EXAC3A_MANIFEST>({&Tr_, &Tb_, &Ta_, &Te_, &Tf_});

        std::tie(SA_, SB_) = saturationCoefficients(E1_, SE1_, E2_, SE2_);
      }

    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
