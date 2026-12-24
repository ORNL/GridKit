/**
 * @file Pv1eImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the PV1E electrical control model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/PV1E/Pv1e.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/PV1E/Pv1eData.hpp>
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
       * @brief Construct a PV1E electrical control from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Pv1e<scalar_type, index_type>::Pv1e(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Pv1eInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Pv1eExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Pv1eCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Pv1e<scalar_type, index_type>::~Pv1e() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Pv1e<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Pv1eSignalOutputs::ipcmd>())
        {
          port.link(&y[IPCMD], &indices[IPCMD]);
        }
        if (auto port = ports_.out.template get<Pv1eSignalOutputs::iqcmd>())
        {
          port.link(&y[IQCMD], &indices[IQCMD]);
        }
        return 0;
      }

      /**
       * @brief Validate the PV1E configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Pv1e<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Pv1e");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(varflg_ == 0 || varflg_ == 1 || varflg_ == static_cast<IdxT>(-1), "varflg must be -1, 0 or 1");
        checks.check(Vmin_ < Vmax_, "Vmin must be less than Vmax");
        checks.check(Qmin_ < Qmax_, "Qmin must be less than Qmax");
        checks.check(VerMn_ < ZERO<RealT> && VerMx_ > ZERO<RealT>, "VerMn must be negative and VerMx positive");
        checks.check(Iphl_ > ZERO<RealT> && Iqhl_ > ZERO<RealT> && ImaxTD_ > ZERO<RealT> && Viqlim_ > ZERO<RealT>, "Iphl, Iqhl, ImaxTD and Viqlim must be positive");
        checks.check(ports_.out.template get<Pv1eSignalOutputs::ipcmd>().connected(), "ipcmd output signal must be assigned");
        checks.check(ports_.out.template get<Pv1eSignalOutputs::iqcmd>().connected(), "iqcmd output signal must be assigned");
        checks.check(ports_.in.template get<Pv1eSignalInputs::pelec>().connected(), "pelec input signal must be assigned");
        checks.check(ports_.in.template get<Pv1eSignalInputs::qgen>().connected(), "qgen input signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Pv1e<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Pv1e: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto*       y   = y_.getData();
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();

        const ScalarT ec = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);
        const ScalarT ipcmd{ipcmd_};
        const ScalarT iqcmd{iqcmd_};
        const ScalarT pelec{this->toComponentBase(pelec_)};
        const ScalarT qgen{this->toComponentBase(qgen_)};
        const ScalarT vref{vref_};

        const ScalarT vqd    = Kqd_ * qgen;
        const ScalarT iq     = this->toComponentBase(iqcmd);
        const ScalarT ip     = this->toComponentBase(ipcmd);
        const ScalarT ifirst = Math::clamp(iq + pprio_ * (ip - iq), -ImaxTD_, ImaxTD_);
        const ScalarT irem   = std::sqrt(Math::max(ImaxTD_ * ImaxTD_ - ifirst * ifirst, ZERO<RealT>));

        y[VQ]    = ec;
        y[IQ]    = iq;
        y[XP]    = ZERO<RealT>;
        y[VM]    = ec;
        y[XI]    = qgen;
        y[QORD]  = qgen;
        y[PM]    = pelec;
        y[VQD]   = vqd;
        y[VERR]  = Math::clamp(vref - ec - vqd, VerMn_, VerMx_);
        y[QCMD]  = qgen;
        y[IREM]  = irem;
        y[IQMX]  = Iqlim_ + pprio_ * (Math::min(irem, Iqlim_) - Iqlim_);
        y[IPMX]  = Iplim_ + (ONE<RealT> - pprio_) * (Math::min(irem, Iplim_) - Iplim_);
        y[IPCMD] = ipcmd_;
        y[IQCMD] = iqcmd_;

        w[PELEC]  = ScalarT{pelec_};
        w[QGEN]   = ScalarT{qgen_};
        w[VREF]   = ScalarT{vref_};
        w[QREF]   = ScalarT{qref_};
        w[PFAREF] = ScalarT{pfaref_};
        w[PREF]   = ScalarT{pref_};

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
      int Pv1e<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VQ]   = true;
        tag_[IQ]   = true;
        tag_[XP]   = true;
        tag_[VM]   = true;
        tag_[XI]   = true;
        tag_[QORD] = true;
        tag_[PM]   = true;
        tag_[VQD]  = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Pv1e<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VR]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Pv1e<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Pv1e<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Pv1e<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Pv1e<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT vq    = y[VQ];
        const ScalarT iq    = y[IQ];
        const ScalarT xp    = y[XP];
        const ScalarT vm    = y[VM];
        const ScalarT xi    = y[XI];
        const ScalarT qord  = y[QORD];
        const ScalarT pm    = y[PM];
        const ScalarT vqd   = y[VQD];
        const ScalarT verr  = y[VERR];
        const ScalarT qcmd  = y[QCMD];
        const ScalarT irem  = y[IREM];
        const ScalarT iqmx  = y[IQMX];
        const ScalarT ipmx  = y[IPMX];
        const ScalarT ipcmd = y[IPCMD];
        const ScalarT iqcmd = y[IQCMD];

        const ScalarT vq_dot   = yp[VQ];
        const ScalarT iq_dot   = yp[IQ];
        const ScalarT xp_dot   = yp[XP];
        const ScalarT vm_dot   = yp[VM];
        const ScalarT xi_dot   = yp[XI];
        const ScalarT qord_dot = yp[QORD];
        const ScalarT pm_dot   = yp[PM];
        const ScalarT vqd_dot  = yp[VQD];

        const ScalarT pelec  = this->toComponentBase(w[PELEC]);
        const ScalarT qgen   = this->toComponentBase(w[QGEN]);
        const ScalarT vref   = w[VREF];
        const ScalarT qref   = this->toComponentBase(w[QREF]);
        const ScalarT pfaref = w[PFAREF];
        const ScalarT pref   = this->toComponentBase(w[PREF]);

        const ScalarT ec = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);

        const ScalarT ip     = this->toComponentBase(ipcmd);
        const ScalarT ifirst = Math::clamp(iq + pprio_ * (ip - iq), -ImaxTD_, ImaxTD_);
        const ScalarT awake  = Math::above(ec, Vfrz_);

        f[VQ]    = -vq_dot + Math::antiwindup(vq, Kqi_ * (qcmd - qgen), Vmin_, Vmax_);
        f[IQ]    = -iq_dot + Math::min(Math::max(Kvi_ * (vq - ec), (-iqmx - iq) / TIME_CONSTANT_MINIMUM<RealT>), (iqmx - iq) / TIME_CONSTANT_MINIMUM<RealT>);
        f[XP]    = -xp_dot + awake * (Kpv_ * Fn_ * verr - xp) / Tv_;
        f[VM]    = -vm_dot + (ec - vm) / Tr_;
        f[XI]    = -xi_dot + var_on_ * awake * Kiv_ * Fn_ * verr;
        f[QORD]  = -qord_dot + (Math::clamp(xi + xp, Qmin_, Qmax_) - qord) / Tc_;
        f[PM]    = -pm_dot + (pelec - pm) / Tpwr_;
        f[VQD]   = -vqd_dot + (Kqd_ * qgen - vqd) / Tlpqd_;
        f[VERR]  = -verr + Math::clamp(vref - vm - vqd, VerMn_, VerMx_);
        f[QCMD]  = -qcmd + Math::clamp(var_on_ * qord + pfa_on_ * pm * std::tan(pfaref) + qref_on_ * qref, Qmin_, Qmax_);
        f[IREM]  = -irem + std::sqrt(Math::max(ImaxTD_ * ImaxTD_ - ifirst * ifirst, ZERO<RealT>));
        f[IQMX]  = -iqmx + Iqlim_ + pprio_ * (Math::min(irem, Iqlim_) - Iqlim_);
        f[IPMX]  = -ipmx + Iplim_ + (ONE<RealT> - pprio_) * (Math::min(irem, Iplim_) - Iplim_);
        f[IPCMD] = -this->toComponentBase(ipcmd) + Math::min(pref / Math::max(ec, Vtmin_), ipmx);
        f[IQCMD] = -this->toComponentBase(iqcmd) + iq;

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
      void Pv1e<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Pv1e");
        const Model::ParameterReader    reader(data, "Pv1e");

        ipcmd_  = initial_values.requireReal(InitialValue::ipcmd);
        iqcmd_  = initial_values.requireReal(InitialValue::iqcmd);
        pelec_  = initial_values.readReal(InitialValue::pelec).value_or(pelec_);
        qgen_   = initial_values.readReal(InitialValue::qgen).value_or(qgen_);
        vref_   = initial_values.readReal(InitialValue::vref).value_or(vref_);
        qref_   = initial_values.readReal(InitialValue::qref).value_or(qref_);
        pfaref_ = initial_values.readReal(InitialValue::pfaref).value_or(pfaref_);
        pref_   = initial_values.readReal(InitialValue::pref).value_or(pref_);

        mva_    = reader.readReal(Params::mva).value_or(mva_);
        varflg_ = reader.readInteger(Params::varflg).value_or(varflg_);
        Kqi_    = reader.readReal(Params::Kqi).value_or(Kqi_);
        Kvi_    = reader.readReal(Params::Kvi).value_or(Kvi_);
        Vmax_   = reader.readReal(Params::Vmax).value_or(Vmax_);
        Vmin_   = reader.readReal(Params::Vmin).value_or(Vmin_);
        Qmax_   = reader.readReal(Params::Qmax).value_or(Qmax_);
        Qmin_   = reader.readReal(Params::Qmin).value_or(Qmin_);
        Tr_     = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Tc_     = reader.readNonNegative(Params::Tc).value_or(Tc_);
        Kpv_    = reader.readReal(Params::Kpv).value_or(Kpv_);
        Kiv_    = reader.readReal(Params::Kiv).value_or(Kiv_);
        pfaflg_ = reader.readBool(Params::pfaflg).value_or(pfaflg_);
        Fn_     = reader.readReal(Params::Fn).value_or(Fn_);
        Tv_     = reader.readNonNegative(Params::Tv).value_or(Tv_);
        Tpwr_   = reader.readNonNegative(Params::Tpwr).value_or(Tpwr_);
        Iphl_   = reader.readReal(Params::Iphl).value_or(Iphl_);
        Iqhl_   = reader.readReal(Params::Iqhl).value_or(Iqhl_);
        Pqflag_ = reader.readBool(Params::Pqflag).value_or(Pqflag_);
        Kqd_    = reader.readReal(Params::Kqd).value_or(Kqd_);
        Tlpqd_  = reader.readNonNegative(Params::Tlpqd).value_or(Tlpqd_);
        VerMn_  = reader.readReal(Params::VerMn).value_or(VerMn_);
        VerMx_  = reader.readReal(Params::VerMx).value_or(VerMx_);
        Vfrz_   = reader.readNonNegative(Params::Vfrz).value_or(Vfrz_);
        ImaxTD_ = reader.readReal(Params::ImaxTD).value_or(ImaxTD_);
        Viqlim_ = reader.readReal(Params::Viqlim).value_or(Viqlim_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Pv1e<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::ipcmd, [this]
                      { return y_.getData()[IPCMD]; });
        monitor_->set(Variable::iqcmd, [this]
                      { return y_.getData()[IQCMD]; });
        monitor_->set(Variable::qcmd, [this]
                      { return y_.getData()[QCMD]; });
        monitor_->set(Variable::vmeas, [this]
                      { return y_.getData()[VM]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Pv1e<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<PV1E_MANIFEST>({&Tr_, &Tc_, &Tv_, &Tpwr_, &Tlpqd_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        if (varflg_ == 1)
        {
          var_on_ = ONE<RealT>;
        }
        if (varflg_ == 0 && pfaflg_)
        {
          pfa_on_ = ONE<RealT>;
        }
        qref_on_ = ONE<RealT> - var_on_ - pfa_on_;
        if (Pqflag_)
        {
          pprio_ = ONE<RealT>;
        }
        Iqlim_ = std::min(std::min(Iqhl_, Viqlim_), ImaxTD_);
        Iplim_ = std::min(Iphl_, ImaxTD_);
        Vtmin_ = static_cast<RealT>(0.01);
      }

    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
