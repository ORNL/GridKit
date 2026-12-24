/**
 * @file Regfma1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the REGFMA1 converter model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <numbers>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/REGFMA1/Regfma1.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/REGFMA1/Regfma1Data.hpp>
#include <GridKit/Model/PhasorDynamics/TimeConstants.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Construct a REGFMA1 converter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Regfma1<scalar_type, index_type>::Regfma1(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Regfma1InternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Regfma1ExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Regfma1CouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Regfma1<scalar_type, index_type>::~Regfma1() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Regfma1<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Regfma1SignalOutputs::speed>())
        {
          port.link(&y[OMEGA], &indices[OMEGA]);
        }
        if (auto port = ports_.out.template get<Regfma1SignalOutputs::ir>())
        {
          port.link(&y[Y_IR], &indices[Y_IR]);
        }
        if (auto port = ports_.out.template get<Regfma1SignalOutputs::ii>())
        {
          port.link(&y[Y_II], &indices[Y_II]);
        }
        if (auto port = ports_.out.template get<Regfma1SignalOutputs::pbranch>())
        {
          port.link(&y[PBR], &indices[PBR]);
        }
        if (auto port = ports_.out.template get<Regfma1SignalOutputs::qbranch>())
        {
          port.link(&y[QBR], &indices[QBR]);
        }
        return 0;
      }

      /**
       * @brief Validate the REGFMA1 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Regfma1<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Regfma1");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Xe_ >= static_cast<RealT>(1.0e-4), "Xe must be at least 1e-4");
        checks.check(Emin_ < Emax_, "Emin must be less than Emax");
        checks.check(Pmin_ < Pmax_, "Pmin must be less than Pmax");
        checks.check(Qmin_ < Qmax_, "Qmin must be less than Qmax");
        checks.check(Mp_ > ZERO<RealT>, "Mp must be positive");
        checks.check(Kiv_ > ZERO<RealT>, "Kiv must be positive");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Regfma1<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Regfma1: cannot initialize with invalid configuration\n";
          return 1;
        }
        if (!in_service_)
        {
          return this->initializeOutOfService();
        }

        auto*       y   = y_.getData();
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();

        const ScalarT vr = w[VR];
        const ScalarT vi = w[VI];
        const ScalarT ec = std::sqrt(vr * vr + vi * vi);
        const ScalarT ir{ir_};
        const ScalarT ii{ii_};
        const ScalarT pbr{pbranch_};
        const ScalarT qbr{qbranch_};

        const ScalarT iiu = this->toComponentBase(ii);
        const ScalarT iru = this->toComponentBase(ir);
        const ScalarT evi = vi + Xe_ * iru + Re_ * iiu;
        const ScalarT evr = vr + Re_ * iru - Xe_ * iiu;
        const ScalarT e   = std::sqrt(evr * evr + evi * evi);

        y[DELTA] = std::atan2(evi, evr);
        y[XE]    = e;
        y[PM]    = this->toComponentBase(pbr);
        y[QM]    = this->toComponentBase(qbr);
        y[VM]    = ec;
        y[XPMAX] = ZERO<RealT>;
        y[XPMIN] = ZERO<RealT>;
        y[XQMAX] = ZERO<RealT>;
        y[XQMIN] = ZERO<RealT>;
        y[OMEGA] = speed_;
        y[E]     = e;
        y[Y_IR]  = ir_;
        y[Y_II]  = ii_;
        y[PBR]   = pbranch_;
        y[QBR]   = qbranch_;

        w[PREF] = ScalarT{pref_};
        w[VREF] = ScalarT{vref_};
        w[QREF] = ScalarT{qref_};

        w_.setDataUpdated();
        auto* h = h_.getData();
        h[H_IR] = y[Y_IR];
        h[H_II] = y[Y_II];
        h_.setDataUpdated();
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
      int Regfma1<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[DELTA] = in_service_;
        tag_[XE]    = in_service_;
        tag_[PM]    = in_service_;
        tag_[QM]    = in_service_;
        tag_[VM]    = in_service_;
        tag_[XPMAX] = in_service_;
        tag_[XPMIN] = in_service_;
        tag_[XQMAX] = in_service_;
        tag_[XQMIN] = in_service_;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Regfma1<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        auto*       h_indices = h_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VR]);
        bus.setCurrentIndices(&h_indices[H_IR], &h_.getData()[H_IR]);
        h_indices_.setDataUpdated();
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Regfma1<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Regfma1<scalar_type, index_type>::scatter()
      {
        const auto* h   = h_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        if (bus.canScatter())
        {
          bus->Ir() += h[H_IR];
          bus->Ii() += h[H_II];
        }
      }

      template <typename scalar_type, typename index_type>
      int Regfma1<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Regfma1<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Regfma1<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        if (!in_service_)
        {
          return this->evaluateOutOfService(y, f);
        }

        const ScalarT delta = y[DELTA];
        const ScalarT xe    = y[XE];
        const ScalarT pm    = y[PM];
        const ScalarT qm    = y[QM];
        const ScalarT vm    = y[VM];
        const ScalarT xpmax = y[XPMAX];
        const ScalarT xpmin = y[XPMIN];
        const ScalarT xqmax = y[XQMAX];
        const ScalarT xqmin = y[XQMIN];
        const ScalarT omega = y[OMEGA];
        const ScalarT e     = y[E];
        const ScalarT ir    = y[Y_IR];
        const ScalarT ii    = y[Y_II];
        const ScalarT pbr   = y[PBR];
        const ScalarT qbr   = y[QBR];

        const ScalarT delta_dot = yp[DELTA];
        const ScalarT xe_dot    = yp[XE];
        const ScalarT pm_dot    = yp[PM];
        const ScalarT qm_dot    = yp[QM];
        const ScalarT vm_dot    = yp[VM];
        const ScalarT xpmax_dot = yp[XPMAX];
        const ScalarT xpmin_dot = yp[XPMIN];
        const ScalarT xqmax_dot = yp[XQMAX];
        const ScalarT xqmin_dot = yp[XQMIN];

        const ScalarT pref = this->toComponentBase(w[PREF]);
        const ScalarT vref = w[VREF];
        const ScalarT qref = this->toComponentBase(w[QREF]);

        const ScalarT ec = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);
        const ScalarT vr = w[VR];
        const ScalarT vi = w[VI];

        const ScalarT upmax = SP_ * Math::min((Kppmax_ * (Pmax_ - pm) + xpmax) / SP_, ZERO<RealT>);
        const ScalarT upmin = SP_ * Math::max((Kppmax_ * (Pmin_ - pm) + xpmin) / SP_, ZERO<RealT>);
        const ScalarT uqmax = SQ_ * Math::min((Kpqmax_ * (Qmax_ - qm) + xqmax) / SQ_, ZERO<RealT>);
        const ScalarT uqmin = SQ_ * Math::max((Kpqmax_ * (Qmin_ - qm) + xqmin) / SQ_, ZERO<RealT>);
        const ScalarT vcmd  = vref + Mq_ * (qref - qm) + uqmax + uqmin;
        const ScalarT er    = e * std::cos(delta) - vr;
        const ScalarT ei    = e * std::sin(delta) - vi;
        const ScalarT iur   = G_ * er - B_ * ei;
        const ScalarT iui   = B_ * er + G_ * ei;
        const ScalarT scale = ONE<RealT> + limit_on_ * (Imax_ / std::sqrt(Imax_ * Imax_ + Math::ramp(iur * iur + iui * iui - Imax_ * Imax_)) - ONE<RealT>);

        f[DELTA] = -delta_dot + TWO<RealT> * std::numbers::pi_v<RealT> * freq_system_base_ * omega;
        f[XE]    = -xe_dot + vpi_on_ * Math::antiwindup(xe, Kiv_ * (vcmd - vm), Emin_, Emax_);
        f[PM]    = -pm_dot + (this->toComponentBase(pbr) - pm) / TPf_;
        f[QM]    = -qm_dot + (this->toComponentBase(qbr) - qm) / TQf_;
        f[VM]    = -vm_dot + (ec - vm) / TVf_;
        f[XPMAX] = -xpmax_dot + Kipmax_ * Math::min(Pmax_ - pm, -xpmax / (TIME_CONSTANT_MINIMUM<RealT> * RP_));
        f[XPMIN] = -xpmin_dot + Kipmax_ * Math::max(Pmin_ - pm, -xpmin / (TIME_CONSTANT_MINIMUM<RealT> * RP_));
        f[XQMAX] = -xqmax_dot + Kiqmax_ * Math::min(Qmax_ - qm, -xqmax / (TIME_CONSTANT_MINIMUM<RealT> * RQ_));
        f[XQMIN] = -xqmin_dot + Kiqmax_ * Math::max(Qmin_ - qm, -xqmin / (TIME_CONSTANT_MINIMUM<RealT> * RQ_));
        f[OMEGA] = -omega + Mp_ * (pref - pm) + upmax + upmin;
        f[E]     = -e + Math::clamp(vcmd + vpi_on_ * (Kpv_ * (vcmd - vm) + xe - vcmd), Emin_, Emax_);
        f[Y_IR]  = -this->toComponentBase(ir) + scale * iur;
        f[Y_II]  = -this->toComponentBase(ii) + scale * iui;
        f[PBR]   = -pbr + vr * ir + vi * ii;
        f[QBR]   = -qbr + vi * ir - vr * ii;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Regfma1<scalar_type, index_type>::evaluateCouplingResidual(
          const ScalarT* y,
          const ScalarT*,
          const ScalarT*,
          ScalarT* h)
      {
        h[H_IR] = in_service_ ? y[Y_IR] : ScalarT{0};
        h[H_II] = in_service_ ? y[Y_II] : ScalarT{0};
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
      void Regfma1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Regfma1");
        in_service_ = initial_values.readBool(InitialValue::in_service).value_or(true);
        const Model::ParameterReader reader(data, "Regfma1");

        ir_      = in_service_ ? initial_values.requireReal(InitialValue::ir) : ZERO<RealT>;
        ii_      = in_service_ ? initial_values.requireReal(InitialValue::ii) : ZERO<RealT>;
        speed_   = initial_values.requireReal(InitialValue::speed);
        pbranch_ = initial_values.requireReal(InitialValue::pbranch);
        qbranch_ = initial_values.requireReal(InitialValue::qbranch);
        pref_    = initial_values.readReal(InitialValue::pref).value_or(pref_);
        vref_    = initial_values.readReal(InitialValue::vref).value_or(vref_);
        qref_    = initial_values.readReal(InitialValue::qref).value_or(qref_);

        mva_    = reader.readReal(Params::mva).value_or(mva_);
        TPf_    = reader.readNonNegative(Params::TPf).value_or(TPf_);
        TQf_    = reader.readNonNegative(Params::TQf).value_or(TQf_);
        TVf_    = reader.readNonNegative(Params::TVf).value_or(TVf_);
        Re_     = reader.readNonNegative(Params::Re).value_or(Re_);
        Xe_     = reader.readReal(Params::Xe).value_or(Xe_);
        Imax_   = reader.readNonNegative(Params::Imax).value_or(Imax_);
        Emax_   = reader.readReal(Params::Emax).value_or(Emax_);
        Emin_   = reader.readReal(Params::Emin).value_or(Emin_);
        Pmax_   = reader.readReal(Params::Pmax).value_or(Pmax_);
        Pmin_   = reader.readReal(Params::Pmin).value_or(Pmin_);
        Qmax_   = reader.readReal(Params::Qmax).value_or(Qmax_);
        Qmin_   = reader.readReal(Params::Qmin).value_or(Qmin_);
        Mp_     = reader.readReal(Params::Mp).value_or(Mp_);
        Mq_     = reader.readReal(Params::Mq).value_or(Mq_);
        Kpv_    = reader.readReal(Params::Kpv).value_or(Kpv_);
        Kiv_    = reader.readReal(Params::Kiv).value_or(Kiv_);
        Kppmax_ = reader.readNonNegative(Params::Kppmax).value_or(Kppmax_);
        Kipmax_ = reader.readNonNegative(Params::Kipmax).value_or(Kipmax_);
        Kpqmax_ = reader.readNonNegative(Params::Kpqmax).value_or(Kpqmax_);
        Kiqmax_ = reader.readNonNegative(Params::Kiqmax).value_or(Kiqmax_);
        Vflag_  = reader.readBool(Params::Vflag).value_or(Vflag_);
        QVflag_ = reader.readBool(Params::QVflag).value_or(QVflag_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Regfma1<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::ir, [this]
                      { return y_.getData()[Y_IR]; });
        monitor_->set(Variable::ii, [this]
                      { return y_.getData()[Y_II]; });
        monitor_->set(Variable::p, [this]
                      { return y_.getData()[PBR]; });
        monitor_->set(Variable::q, [this]
                      { return y_.getData()[QBR]; });
        monitor_->set(Variable::speed, [this]
                      { return y_.getData()[OMEGA]; });
        monitor_->set(Variable::delta, [this]
                      { return y_.getData()[DELTA]; });
        monitor_->set(Variable::e, [this]
                      { return y_.getData()[E]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Regfma1<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<REGFMA1_MANIFEST>({&TPf_, &TQf_, &TVf_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        G_    = Re_ / (Re_ * Re_ + Xe_ * Xe_);
        B_    = -Xe_ / (Re_ * Re_ + Xe_ * Xe_);
        Kmin_ = static_cast<RealT>(1.0e-6);
        SP_   = std::max(Kppmax_, Kmin_);
        SQ_   = std::max(Kpqmax_, Kmin_);
        RP_   = std::max(Kipmax_, Kmin_);
        RQ_   = std::max(Kiqmax_, Kmin_);
        if (Imax_ > ZERO<RealT>)
        {
          limit_on_ = ONE<RealT>;
        }
        if (Vflag_)
        {
          vpi_on_ = ONE<RealT>;
        }
      }

    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
