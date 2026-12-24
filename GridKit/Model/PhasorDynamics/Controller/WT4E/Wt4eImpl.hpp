/**
 * @file Wt4eImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the WT4E electrical control model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WT4E/Wt4e.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WT4E/Wt4eData.hpp>
#include <GridKit/Model/PhasorDynamics/ModelMath.hpp>
#include <GridKit/Model/PhasorDynamics/TimeConstants.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Construct a WT4E electrical control from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Wt4e<scalar_type, index_type>::Wt4e(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Wt4eInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Wt4eExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Wt4eCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Wt4e<scalar_type, index_type>::~Wt4e() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Wt4e<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Wt4eSignalOutputs::iqcmd>())
        {
          port.link(&y[IQCMD], &indices[IQCMD]);
        }
        if (auto port = ports_.out.template get<Wt4eSignalOutputs::ipcmd>())
        {
          port.link(&y[IPCMD], &indices[IPCMD]);
        }
        return 0;
      }

      /**
       * @brief Validate the WT4E configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Wt4e<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Wt4e");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(varflg_ == 0 || varflg_ == 1 || varflg_ == static_cast<IdxT>(-1), "varflg must be -1, 0 or 1");
        checks.check(Kvi_ > ZERO<RealT>, "Kvi must be positive");
        checks.check(Fn_ > ZERO<RealT>, "Fn must be positive");
        checks.check(Vmin_ < Vmax_, "Vmin must be less than Vmax");
        checks.check(Qmin_ < Qmax_ && Qmax_ > ZERO<RealT>, "Qmax must be positive and exceed Qmin");
        checks.check(Iphl_ > ZERO<RealT> && Iqhl_ > ZERO<RealT>, "Iphl and Iqhl must be positive");
        checks.check(ImaxTD_ > ZERO<RealT> && Viqlim_ > ZERO<RealT>, "ImaxTD and Viqlim must be positive");
        checks.check(ports_.out.template get<Wt4eSignalOutputs::iqcmd>().connected(), "iqcmd output signal must be assigned");
        checks.check(ports_.out.template get<Wt4eSignalOutputs::ipcmd>().connected(), "ipcmd output signal must be assigned");
        checks.check(ports_.in.template get<Wt4eSignalInputs::pelec>().connected(), "pelec input signal must be assigned");
        checks.check(ports_.in.template get<Wt4eSignalInputs::qelec>().connected(), "qelec input signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Wt4e<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Wt4e: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto*       y   = y_.getData();
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();

        const ScalarT ec = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);
        const ScalarT iqcmd{iqcmd_};
        const ScalarT ipcmd{ipcmd_};
        const ScalarT pelec{this->toComponentBase(pelec_)};
        const ScalarT qelec{this->toComponentBase(qelec_)};
        const ScalarT vref{vref_};

        const ScalarT ev  = (vref - ec) / Fn_;
        const ScalarT xpv = Kpv_ * ev;

        ScalarT angle{ZERO<RealT>};
        if (pelec > ZERO<RealT>)
        {
          angle = std::atan(qelec / pelec);
        }

        const ScalarT iq    = this->toComponentBase(iqcmd);
        const ScalarT ih    = pq_on_ * this->toComponentBase(ipcmd) + (ONE<RealT> - pq_on_) * iq;
        const ScalarT icirc = sqrtramp((ImaxTD_ - ih) * (ImaxTD_ + ih));
        const ScalarT iqv   = Viqlim_ + Math::linseg(ec, ZERO<RealT>, ONE<RealT>, Qmax_ - Viqlim_);

        y[VQ]    = ec;
        y[IQ]    = iq;
        y[XPV]   = xpv;
        y[VM]    = ec;
        y[XIV]   = qelec;
        y[QORD]  = Math::clamp(xpv + qelec, Qmin_, Qmax_);
        y[PM]    = pelec;
        y[QCMD]  = qelec;
        y[ICIRC] = icirc;
        y[IQMAX] = Math::min(Math::min(pq_on_ * icirc + (ONE<RealT> - pq_on_) * ImaxTD_, Iqhl_), iqv);
        y[IPMAX] = Math::min(pq_on_ * ImaxTD_ + (ONE<RealT> - pq_on_) * icirc, Iphl_);
        y[IQCMD] = iqcmd_;
        y[IPCMD] = ipcmd_;

        w[PELEC]  = ScalarT{pelec_};
        w[QELEC]  = ScalarT{qelec_};
        w[VREF]   = ScalarT{vref_};
        w[QREF]   = ScalarT{qref_};
        w[PFAREF] = ScalarT{pfaref_};
        w[QEXT]   = ScalarT{qext_};
        w[PORD]   = ScalarT{pord_};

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
      int Wt4e<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VQ]   = true;
        tag_[IQ]   = true;
        tag_[XPV]  = true;
        tag_[VM]   = true;
        tag_[XIV]  = true;
        tag_[QORD] = true;
        tag_[PM]   = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Wt4e<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VR]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Wt4e<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Wt4e<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Wt4e<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Wt4e<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT vq    = y[VQ];
        const ScalarT iq    = y[IQ];
        const ScalarT xpv   = y[XPV];
        const ScalarT vm    = y[VM];
        const ScalarT xiv   = y[XIV];
        const ScalarT qord  = y[QORD];
        const ScalarT pm    = y[PM];
        const ScalarT qcmd  = y[QCMD];
        const ScalarT icirc = y[ICIRC];
        const ScalarT iqmax = y[IQMAX];
        const ScalarT ipmax = y[IPMAX];
        const ScalarT iqcmd = y[IQCMD];
        const ScalarT ipcmd = y[IPCMD];

        const ScalarT vq_dot   = yp[VQ];
        const ScalarT iq_dot   = yp[IQ];
        const ScalarT xpv_dot  = yp[XPV];
        const ScalarT vm_dot   = yp[VM];
        const ScalarT xiv_dot  = yp[XIV];
        const ScalarT qord_dot = yp[QORD];
        const ScalarT pm_dot   = yp[PM];

        const ScalarT pelec  = this->toComponentBase(w[PELEC]);
        const ScalarT qelec  = this->toComponentBase(w[QELEC]);
        const ScalarT vref   = w[VREF];
        const ScalarT qref   = this->toComponentBase(w[QREF]);
        const ScalarT pfaref = w[PFAREF];
        const ScalarT qext   = this->toComponentBase(w[QEXT]);
        const ScalarT pord   = this->toComponentBase(w[PORD]);

        const ScalarT ec = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);

        const ScalarT ev  = (vref - vm) / Fn_;
        const ScalarT ih  = pq_on_ * this->toComponentBase(ipcmd) + (ONE<RealT> - pq_on_) * iq;
        const ScalarT iqv = Viqlim_ + Math::linseg(ec, ZERO<RealT>, ONE<RealT>, Qmax_ - Viqlim_);

        f[VQ]    = -vq_dot + Math::antiwindup(vq, Kqi_ * (qcmd - qelec), Vmin_, Vmax_);
        f[IQ]    = -iq_dot + Math::max(Math::min(Kvi_ * (vq - ec), (iqmax - iq) / TIME_CONSTANT_MINIMUM<RealT>), (-iqmax - iq) / TIME_CONSTANT_MINIMUM<RealT>);
        f[XPV]   = -xpv_dot + (Kpv_ * ev - xpv) / Tv_;
        f[VM]    = -vm_dot + (ec - vm) / Tr_;
        f[XIV]   = -xiv_dot + plant_on_ * Kiv_ * ev;
        f[QORD]  = -qord_dot + (Math::clamp(xpv + xiv, Qmin_, Qmax_) - qord) / Tc_;
        f[PM]    = -pm_dot + (pelec - pm) / Tpwr_;
        f[QCMD]  = -qcmd + Math::clamp(qset_on_ * qref + plant_on_ * qord + pf_on_ * pm * std::tan(pfaref) + ext_on_ * qext, Qmin_, Qmax_);
        f[ICIRC] = -icirc + sqrtramp((ImaxTD_ - ih) * (ImaxTD_ + ih));
        f[IQMAX] = -iqmax + Math::min(Math::min(pq_on_ * icirc + (ONE<RealT> - pq_on_) * ImaxTD_, Iqhl_), iqv);
        f[IPMAX] = -ipmax + Math::min(pq_on_ * ImaxTD_ + (ONE<RealT> - pq_on_) * icirc, Iphl_);
        f[IQCMD] = -this->toComponentBase(iqcmd) + iq;
        f[IPCMD] = -this->toComponentBase(ipcmd) + Math::min(pord / Math::max(ec, Vdiv_), ipmax);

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
      void Wt4e<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Wt4e");
        const Model::ParameterReader    reader(data, "Wt4e");

        iqcmd_  = initial_values.requireReal(InitialValue::iqcmd);
        ipcmd_  = initial_values.requireReal(InitialValue::ipcmd);
        pelec_  = initial_values.readReal(InitialValue::pelec).value_or(pelec_);
        qelec_  = initial_values.readReal(InitialValue::qelec).value_or(qelec_);
        vref_   = initial_values.readReal(InitialValue::vref).value_or(vref_);
        qref_   = initial_values.readReal(InitialValue::qref).value_or(qref_);
        pfaref_ = initial_values.readReal(InitialValue::pfaref).value_or(pfaref_);
        qext_   = initial_values.readReal(InitialValue::qext).value_or(qext_);
        pord_   = initial_values.readReal(InitialValue::pord).value_or(pord_);

        mva_    = reader.readReal(Params::mva).value_or(mva_);
        varflg_ = reader.readInteger(Params::varflg).value_or(varflg_);
        Kqi_    = reader.readNonNegative(Params::Kqi).value_or(Kqi_);
        Kvi_    = reader.readReal(Params::Kvi).value_or(Kvi_);
        Vmax_   = reader.readReal(Params::Vmax).value_or(Vmax_);
        Vmin_   = reader.readReal(Params::Vmin).value_or(Vmin_);
        Qmax_   = reader.readReal(Params::Qmax).value_or(Qmax_);
        Qmin_   = reader.readReal(Params::Qmin).value_or(Qmin_);
        Tr_     = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Tc_     = reader.readNonNegative(Params::Tc).value_or(Tc_);
        Kpv_    = reader.readNonNegative(Params::Kpv).value_or(Kpv_);
        Kiv_    = reader.readNonNegative(Params::Kiv).value_or(Kiv_);
        pfaflg_ = reader.readBool(Params::pfaflg).value_or(pfaflg_);
        Fn_     = reader.readReal(Params::Fn).value_or(Fn_);
        Tv_     = reader.readNonNegative(Params::Tv).value_or(Tv_);
        Tpwr_   = reader.readNonNegative(Params::Tpwr).value_or(Tpwr_);
        Iphl_   = reader.readReal(Params::Iphl).value_or(Iphl_);
        Iqhl_   = reader.readReal(Params::Iqhl).value_or(Iqhl_);
        Pqflag_ = reader.readBool(Params::Pqflag).value_or(Pqflag_);
        ImaxTD_ = reader.readReal(Params::ImaxTD).value_or(ImaxTD_);
        Viqlim_ = reader.readReal(Params::Viqlim).value_or(Viqlim_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Wt4e<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::iqcmd, [this]
                      { return y_.getData()[IQCMD]; });
        monitor_->set(Variable::ipcmd, [this]
                      { return y_.getData()[IPCMD]; });
        monitor_->set(Variable::qcmd, [this]
                      { return y_.getData()[QCMD]; });
        monitor_->set(Variable::vqref, [this]
                      { return y_.getData()[VQ]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Wt4e<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<WT4E_MANIFEST>({&Tr_, &Tc_, &Tv_, &Tpwr_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        if (varflg_ == 1)
        {
          plant_on_ = ONE<RealT>;
        }
        if (varflg_ == static_cast<IdxT>(-1))
        {
          ext_on_ = ONE<RealT>;
        }
        if (varflg_ == 0 && pfaflg_)
        {
          pf_on_ = ONE<RealT>;
        }
        if (varflg_ == 0 && !pfaflg_)
        {
          qset_on_ = ONE<RealT>;
        }
        if (Pqflag_)
        {
          pq_on_ = ONE<RealT>;
        }
        Vdiv_ = static_cast<RealT>(0.01);
      }

    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
