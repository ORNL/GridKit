/**
 * @file ExbasImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the EXBAS exciter model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXBAS/Exbas.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXBAS/ExbasData.hpp>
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
       * @brief Construct a EXBAS exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Exbas<scalar_type, index_type>::Exbas(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<ExbasInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<ExbasExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<ExbasCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Exbas<scalar_type, index_type>::~Exbas() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Exbas<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<ExbasSignalOutputs::efd>())
        {
          port.link(&y[EFD], &indices[EFD]);
        }
        return 0;
      }

      /**
       * @brief Validate the EXBAS configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Exbas<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Exbas");

        bus_ports_.verify(checks, this->parent_);

        checks.check(Kp_ != ZERO<RealT> || Ki_ != ZERO<RealT>, "Kp and Ki must not both be zero");
        checks.check(Ka_ > ZERO<RealT>, "Ka must be positive");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check((Kc_ == ZERO<RealT> && Kd_ == ZERO<RealT>) || ports_.in.template get<ExbasSignalInputs::ifd>().connected(), "ifd signal is required when Kc or Kd is nonzero");

        const bool sb_disabled = SE1_ == ZERO<RealT> && SE2_ == ZERO<RealT>;
        const bool sb_ordered  = (E2_ > E1_ && SE2_ > SE1_) || (E2_ < E1_ && SE2_ < SE1_);
        checks.check(SE1_ >= ZERO<RealT> && SE2_ >= ZERO<RealT>, "SE1 and SE2 must be non-negative");
        checks.check(sb_disabled || (E1_ > ZERO<RealT> && E2_ > ZERO<RealT> && sb_ordered), "E1/E2 must be positive and ordered consistently with SE1/SE2");
        checks.check(ports_.out.template get<ExbasSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Exbas<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Exbas: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto*       y   = y_.getData();
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VREAL]        = bus->Vr();
        w[VIMAG]        = bus->Vi();

        const ScalarT ec = std::sqrt(w[VREAL] * w[VREAL] + w[VIMAG] * w[VIMAG]);
        const ScalarT ve{ve_};
        const ScalarT ifd{ifd_};
        const ScalarT vref{vref_};
        const ScalarT vs{vs_};
        const ScalarT vuel{vuel_};
        const ScalarT voel{voel_};

        if (ports_.in.template get<ExbasSignalInputs::vuel>().connected())
        {
          vuel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<ExbasSignalInputs::voel>().connected())
        {
          voel_on_ = ONE<RealT>;
        }

        const ScalarT vfe = Ke_ * ve + SB_ * Math::qramp(ve - SA_) + Kd_ * ifd;
        const ScalarT ev  = vref + vuel_on_ * vuel + voel_on_ * voel - ec;
        const ScalarT ei  = ev + vs;
        const ScalarT vpi = vfe / Ka_;

        y[VE]  = ve_;
        y[VC]  = ec;
        y[VR]  = vfe;
        y[XI]  = vpi - Kp_ * ei;
        y[XLL] = vpi;
        y[XFL] = vfe;
        y[XF]  = vfe;
        y[EV]  = ev;
        y[EI]  = ei;
        y[VPI] = vpi;
        y[VFE] = vfe;
        y[EFD] = efd_;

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
      int Exbas<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VE]  = true;
        tag_[VC]  = true;
        tag_[VR]  = true;
        tag_[XI]  = true;
        tag_[XLL] = true;
        tag_[XFL] = true;
        tag_[XF]  = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Exbas<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VREAL]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Exbas<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VREAL]        = bus->Vr();
        w[VIMAG]        = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Exbas<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Exbas<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Exbas<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT ve  = y[VE];
        const ScalarT vc  = y[VC];
        const ScalarT vr  = y[VR];
        const ScalarT xi  = y[XI];
        const ScalarT xll = y[XLL];
        const ScalarT xfl = y[XFL];
        const ScalarT xf  = y[XF];
        const ScalarT ev  = y[EV];
        const ScalarT ei  = y[EI];
        const ScalarT vpi = y[VPI];
        const ScalarT vfe = y[VFE];
        const ScalarT efd = y[EFD];

        const ScalarT ve_dot  = yp[VE];
        const ScalarT vc_dot  = yp[VC];
        const ScalarT vr_dot  = yp[VR];
        const ScalarT xi_dot  = yp[XI];
        const ScalarT xll_dot = yp[XLL];
        const ScalarT xfl_dot = yp[XFL];
        const ScalarT xf_dot  = yp[XF];

        const ScalarT ifd  = w[IFD];
        const ScalarT vref = w[VREF];
        const ScalarT vs   = w[VS];
        const ScalarT vuel = w[VUEL];
        const ScalarT voel = w[VOEL];

        const ScalarT ec = std::sqrt(w[VREAL] * w[VREAL] + w[VIMAG] * w[VIMAG]);

        const ScalarT vfl = Math::leadlag(vr, xfl, Tf1_, Tf2_);
        const ScalarT vf  = Kf_ / Tf_ * (vfl - xf);

        f[VE]  = -ve_dot + (vr - vfe) / Te_;
        f[VC]  = -vc_dot + (ec - vc) / Tr_;
        f[VR]  = -vr_dot + Math::antiwindup(vr, (Ka_ * Math::leadlag(vpi, xll, Tc_, Tb_) - vr) / Ta_, Vrmin_, Vrmax_);
        f[XI]  = -xi_dot + Ki_ * ei;
        f[XLL] = -xll_dot + (vpi - xll) / Tb_;
        f[XFL] = -xfl_dot + (vr - xfl) / Tf2_;
        f[XF]  = -xf_dot + (vfl - xf) / Tf_;
        f[EV]  = -ev + vref + vuel_on_ * vuel + voel_on_ * voel - vc;
        f[EI]  = -ei + ev + vs - vf;
        f[VPI] = -vpi + Kp_ * ei + xi;
        f[VFE] = -vfe + Ke_ * ve + SB_ * Math::qramp(ve - SA_) + Kd_ * ifd;
        f[EFD] = -efd + ve * rectifier(Kc_ * ifd / ve);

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
      void Exbas<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Exbas");
        const Model::ParameterReader    reader(data, "Exbas");

        efd_  = initial_values.requireReal(InitialValue::efd);
        ve_   = initial_values.requireReal(InitialValue::ve);
        ifd_  = initial_values.readReal(InitialValue::ifd).value_or(ifd_);
        vref_ = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vs_   = initial_values.readReal(InitialValue::vs).value_or(vs_);
        vuel_ = initial_values.readReal(InitialValue::vuel).value_or(vuel_);
        voel_ = initial_values.readReal(InitialValue::voel).value_or(voel_);

        Tr_    = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Kp_    = reader.readReal(Params::Kp).value_or(Kp_);
        Ki_    = reader.readReal(Params::Ki).value_or(Ki_);
        Ka_    = reader.readReal(Params::Ka).value_or(Ka_);
        Ta_    = reader.readNonNegative(Params::Ta).value_or(Ta_);
        Tb_    = reader.readNonNegative(Params::Tb).value_or(Tb_);
        Tc_    = reader.readNonNegative(Params::Tc).value_or(Tc_);
        Vrmax_ = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_ = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Kf_    = reader.readReal(Params::Kf).value_or(Kf_);
        Tf_    = reader.readNonNegative(Params::Tf).value_or(Tf_);
        Tf1_   = reader.readNonNegative(Params::Tf1).value_or(Tf1_);
        Tf2_   = reader.readNonNegative(Params::Tf2).value_or(Tf2_);
        Ke_    = reader.readReal(Params::Ke).value_or(Ke_);
        Te_    = reader.readNonNegative(Params::Te).value_or(Te_);
        Kc_    = reader.readNonNegative(Params::Kc).value_or(Kc_);
        Kd_    = reader.readReal(Params::Kd).value_or(Kd_);
        E1_    = reader.readReal(Params::E1).value_or(E1_);
        SE1_   = reader.readReal(Params::SE1).value_or(SE1_);
        E2_    = reader.readReal(Params::E2).value_or(E2_);
        SE2_   = reader.readReal(Params::SE2).value_or(SE2_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Exbas<scalar_type, index_type>::initializeMonitor()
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
      void Exbas<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<EXBAS_MANIFEST>({&Tr_, &Ta_, &Tb_, &Tf_, &Tf2_, &Te_});

        std::tie(SA_, SB_) = saturationCoefficients(E1_, SE1_, E2_, SE2_);
      }

    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
