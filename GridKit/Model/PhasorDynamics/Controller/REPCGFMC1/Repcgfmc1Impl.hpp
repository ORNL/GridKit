/**
 * @file Repcgfmc1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the REPCGFMC1 plant control model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <numbers>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REPCGFMC1/Repcgfmc1.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REPCGFMC1/Repcgfmc1Data.hpp>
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
       * @brief Construct a REPCGFMC1 plant control from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Repcgfmc1<scalar_type, index_type>::Repcgfmc1(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Repcgfmc1InternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Repcgfmc1ExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Repcgfmc1CouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Repcgfmc1<scalar_type, index_type>::~Repcgfmc1() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Repcgfmc1<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Repcgfmc1SignalOutputs::vrefgfm>())
        {
          port.link(&y[VGFM], &indices[VGFM]);
        }
        if (auto port = ports_.out.template get<Repcgfmc1SignalOutputs::wrefgfm>())
        {
          port.link(&y[WGFM], &indices[WGFM]);
        }
        if (auto port = ports_.out.template get<Repcgfmc1SignalOutputs::pcmdgfl>())
        {
          port.link(&y[PGFL], &indices[PGFL]);
        }
        if (auto port = ports_.out.template get<Repcgfmc1SignalOutputs::qcmdgfl>())
        {
          port.link(&y[QGFL], &indices[QGFL]);
        }
        return 0;
      }

      /**
       * @brief Validate the REPCGFMC1 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Repcgfmc1<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Repcgfmc1");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "MVABase must be positive");
        checks.check(!FFRFlag_, "FFRFlag must be 0; the timed fast frequency response is not modeled");
        checks.check(VrefFlag_ || ports_.in.template get<Repcgfmc1SignalInputs::vinv>().connected(), "VrefFlag = 0 needs the vinv input signal");
        checks.check(FRmin_ < ZERO<RealT> && FRmax_ > ZERO<RealT>, "FRmin must be negative and FRmax positive");
        checks.check(Frefmin_ < Frefmax_, "Frefmin must be less than Frefmax");
        checks.check(Vrefmin_ < Vrefmax_, "Vrefmin must be less than Vrefmax");
        checks.check(dbfL1_ <= ZERO<RealT> && dbVSL1_ <= ZERO<RealT>, "dbfL1 and dbVSL1 must not be positive");
        checks.check(Pfreqmin_ < ZERO<RealT> && Pfreqmax_ > ZERO<RealT>, "Pfreqmin must be negative and Pfreqmax positive");
        checks.check(Prefmin_ < ZERO<RealT> && Prefmax_ > ZERO<RealT>, "Prefmin must be negative and Prefmax positive");
        checks.check(PerrRmin_ < ZERO<RealT> && PerrRmax_ > ZERO<RealT>, "PerrRmin must be negative and PerrRmax positive");
        checks.check(Perrmin_ < ZERO<RealT> && Perrmax_ > ZERO<RealT>, "Perrmin must be negative and Perrmax positive");
        checks.check(Qrefmin_ < Qrefmax_, "Qrefmin must be less than Qrefmax");
        checks.check(QerrRmin_ < ZERO<RealT> && QerrRmax_ > ZERO<RealT>, "QerrRmin must be negative and QerrRmax positive");
        checks.check(Qerrmin_ < ZERO<RealT> && Qerrmax_ > ZERO<RealT>, "Qerrmin must be negative and Qerrmax positive");
        checks.check(Verrmin_ < ZERO<RealT> && Verrmax_ > ZERO<RealT>, "Verrmin must be negative and Verrmax positive");
        checks.check(Qvcmin_ < ZERO<RealT> && Qvcmax_ > ZERO<RealT>, "Qvcmin must be negative and Qvcmax positive");
        checks.check(!VFlag_ || Kivc_ > ZERO<RealT> || Kpvc_ > ZERO<RealT>, "VFlag needs a positive Kpvc or Kivc");
        checks.check(ports_.out.template get<Repcgfmc1SignalOutputs::vrefgfm>().connected(), "vrefgfm output signal must be assigned");
        checks.check(ports_.out.template get<Repcgfmc1SignalOutputs::wrefgfm>().connected(), "wrefgfm output signal must be assigned");
        checks.check(ports_.out.template get<Repcgfmc1SignalOutputs::pcmdgfl>().connected(), "pcmdgfl output signal must be assigned");
        checks.check(ports_.out.template get<Repcgfmc1SignalOutputs::qcmdgfl>().connected(), "qcmdgfl output signal must be assigned");
        checks.check(ports_.in.template get<Repcgfmc1SignalInputs::p>().connected(), "p input signal must be assigned");
        checks.check(ports_.in.template get<Repcgfmc1SignalInputs::q>().connected(), "q input signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Repcgfmc1<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Repcgfmc1: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto*       y   = y_.getData();
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();

        const ScalarT ec = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);
        const ScalarT vgfm{vrefgfm_};
        const ScalarT pgfl{pcmdgfl_};
        const ScalarT qgfl{qcmdgfl_};
        const ScalarT pmw{this->toComponentBase(p_)};
        const ScalarT qmv{this->toComponentBase(q_)};
        const ScalarT freq{freq_};
        const ScalarT vinv{vinv_};
        const ScalarT paux{this->toComponentBase(paux_)};
        const ScalarT qaux{this->toComponentBase(qaux_)};
        const ScalarT vref{vref_};
        const ScalarT qref{this->toComponentBase(qref_)};
        const ScalarT pref{this->toComponentBase(pref_)};
        const ScalarT freqref{freqref_};

        const ScalarT ev = v_on_ * Math::clamp(vref - ec, Verrmin_, Verrmax_);
        const ScalarT xpv{std::clamp(static_cast<RealT>(Kpvc_ * Math::deadband2(ev, dbVSL1_, dbVSH1_)), Qvcmin_, Qvcmax_)};

        ScalarT xiv{ZERO<RealT>};
        if (VFlag_ && Kivc_ > ZERO<RealT>)
        {
          xiv = qmv - qaux - xpv;
        }

        const ScalarT qtarget = Math::clamp(v_on_ * Math::clamp(xpv + xiv, Qvcmin_, Qvcmax_) + (ONE<RealT> - v_on_) * qref + qaux, Qrefmin_, Qrefmax_);
        W0_                   = TWO<RealT> * std::numbers::pi_v<RealT> * static_cast<RealT>(freq_system_base_);
        const ScalarT sf      = Math::above(ec, Vfth_);
        const ScalarT dw      = sf * W0_ * (freqref - freq);
        const ScalarT pdroop  = Math::clamp(droop(Math::deadband2(dw, W0_ * dbfL1_, W0_ * dbfH1_), Ddn_, Dup_) / W0_, Pfreqmin_, Pfreqmax_);
        const ScalarT ptarget = Math::clamp(pdroop + pref + paux, Prefmin_, Prefmax_);

        const ScalarT ploss = this->toComponentBase(pgfl) - ptarget;
        const ScalarT qloss = this->toComponentBase(qgfl) - qtarget;
        const ScalarT ssq   = ptarget * ptarget + qtarget * qtarget;
        Rl_                 = Rloss_;
        Xl_                 = Xloss_;
        if (Rloss_ <= ZERO<RealT>)
        {
          Rl_ = ZERO<RealT>;
          if (ssq > static_cast<RealT>(1.0e-6))
          {
            Rl_ = static_cast<RealT>(ploss / ssq);
          }
        }
        if (Xloss_ <= ZERO<RealT>)
        {
          Xl_ = ZERO<RealT>;
          if (ssq > static_cast<RealT>(1.0e-6))
          {
            Xl_ = static_cast<RealT>(qloss / ssq);
          }
        }

        const ScalarT vimag = Xl_ * ptarget - Rl_ * qtarget;
        const ScalarT vre   = ec + Rl_ * ptarget + Xl_ * qtarget;
        const ScalarT vsel  = vinv + vref_on_ * (std::sqrt(vre * vre + vimag * vimag) - vinv);
        DVerr_              = static_cast<RealT>(vgfm - vsel);

        y[VGFM]    = vrefgfm_;
        y[WGFM]    = wrefgfm_;
        y[PGFL]    = pcmdgfl_;
        y[QGFL]    = qcmdgfl_;
        y[XIP]     = ploss - Rl_ * ssq;
        y[XIQ]     = qloss - Xl_ * ssq;
        y[XIV]     = xiv;
        y[XPV]     = xpv;
        y[VLOC]    = vinv;
        y[VIM]     = vinv;
        y[VSITE]   = ec;
        y[FMEAS]   = freq;
        y[PMEAS]   = pmw;
        y[QMEAS]   = qmv;
        y[PTARGET] = ptarget;
        y[QTARGET] = qtarget;

        w[PMW]     = ScalarT{p_};
        w[QMV]     = ScalarT{q_};
        w[FREQ]    = ScalarT{freq_};
        w[VINV]    = ScalarT{vinv_};
        w[PAUX]    = ScalarT{paux_};
        w[QAUX]    = ScalarT{qaux_};
        w[VREF]    = ScalarT{vref_};
        w[QREF]    = ScalarT{qref_};
        w[PREF]    = ScalarT{pref_};
        w[FREQREF] = ScalarT{freqref_};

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
      int Repcgfmc1<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VGFM]  = true;
        tag_[WGFM]  = true;
        tag_[PGFL]  = true;
        tag_[QGFL]  = true;
        tag_[XIP]   = true;
        tag_[XIQ]   = true;
        tag_[XIV]   = true;
        tag_[XPV]   = true;
        tag_[VLOC]  = true;
        tag_[VIM]   = true;
        tag_[VSITE] = true;
        tag_[FMEAS] = true;
        tag_[PMEAS] = true;
        tag_[QMEAS] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Repcgfmc1<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VR]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Repcgfmc1<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Repcgfmc1<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Repcgfmc1<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Repcgfmc1<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT vgfm    = y[VGFM];
        const ScalarT wgfm    = y[WGFM];
        const ScalarT pgfl    = y[PGFL];
        const ScalarT qgfl    = y[QGFL];
        const ScalarT xip     = y[XIP];
        const ScalarT xiq     = y[XIQ];
        const ScalarT xiv     = y[XIV];
        const ScalarT xpv     = y[XPV];
        const ScalarT vloc    = y[VLOC];
        const ScalarT vim     = y[VIM];
        const ScalarT vsite   = y[VSITE];
        const ScalarT fmeas   = y[FMEAS];
        const ScalarT pmeas   = y[PMEAS];
        const ScalarT qmeas   = y[QMEAS];
        const ScalarT ptarget = y[PTARGET];
        const ScalarT qtarget = y[QTARGET];

        const ScalarT vgfm_dot  = yp[VGFM];
        const ScalarT wgfm_dot  = yp[WGFM];
        const ScalarT pgfl_dot  = yp[PGFL];
        const ScalarT qgfl_dot  = yp[QGFL];
        const ScalarT xip_dot   = yp[XIP];
        const ScalarT xiq_dot   = yp[XIQ];
        const ScalarT xiv_dot   = yp[XIV];
        const ScalarT xpv_dot   = yp[XPV];
        const ScalarT vloc_dot  = yp[VLOC];
        const ScalarT vim_dot   = yp[VIM];
        const ScalarT vsite_dot = yp[VSITE];
        const ScalarT fmeas_dot = yp[FMEAS];
        const ScalarT pmeas_dot = yp[PMEAS];
        const ScalarT qmeas_dot = yp[QMEAS];

        const ScalarT pmw     = this->toComponentBase(w[PMW]);
        const ScalarT qmv     = this->toComponentBase(w[QMV]);
        const ScalarT freq    = w[FREQ];
        const ScalarT vinv    = w[VINV];
        const ScalarT paux    = this->toComponentBase(w[PAUX]);
        const ScalarT qaux    = this->toComponentBase(w[QAUX]);
        const ScalarT vref    = w[VREF];
        const ScalarT qref    = this->toComponentBase(w[QREF]);
        const ScalarT pref    = this->toComponentBase(w[PREF]);
        const ScalarT freqref = w[FREQREF];

        const ScalarT ec = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);

        const ScalarT sf     = Math::above(vsite, Vfth_);
        const ScalarT dw     = sf * W0_ * (freqref - fmeas);
        const ScalarT pdroop = Math::clamp(droop(Math::deadband2(dw, W0_ * dbfL1_, W0_ * dbfH1_), Ddn_, Dup_) / W0_, Pfreqmin_, Pfreqmax_);
        const ScalarT ev     = v_on_ * Math::clamp(vref - vsite, Verrmin_, Verrmax_);
        const ScalarT vre    = vsite + Rl_ * ptarget + Xl_ * qtarget;
        const ScalarT vimag  = Xl_ * ptarget - Rl_ * qtarget;
        const ScalarT vsel   = vloc + vref_on_ * (std::sqrt(vre * vre + vimag * vimag) - vloc);
        const ScalarT ssq    = ptarget * ptarget + qtarget * qtarget;

        f[VGFM]    = -vgfm_dot + (Math::clamp(vsel + DVerr_, Vrefmin_, Vrefmax_) - vgfm) / TVref_;
        f[WGFM]    = -wgfm_dot + (Math::clamp(W0_ * freqref - dw, W0_ * Frefmin_, W0_ * Frefmax_) / W0_ - wgfm) / Tfref_;
        f[PGFL]    = -pgfl_dot + (this->toSystemBase(ptarget + xip + Rl_ * ssq) - pgfl) / TPlag_;
        f[QGFL]    = -qgfl_dot + (this->toSystemBase(qtarget + xiq + Xl_ * ssq) - qgfl) / TQlag_;
        f[XIP]     = -xip_dot + Math::antiwindup(xip, Kip_ * Math::clamp(ptarget - pmeas, PerrRmin_, PerrRmax_), Perrmin_, Perrmax_);
        f[XIQ]     = -xiq_dot + Math::antiwindup(xiq, Kiq_ * Math::clamp(qtarget - qmeas, QerrRmin_, QerrRmax_), Qerrmin_, Qerrmax_);
        f[XIV]     = -xiv_dot + Math::antiwindup(xiv, Kivc_ * ev, Qvcmin_, Qvcmax_);
        f[XPV]     = -xpv_dot + Math::antiwindup(xpv, (Kpvc_ * Math::deadband2(ev, dbVSL1_, dbVSH1_) - xpv) / Tvc_, Qvcmin_, Qvcmax_);
        f[VLOC]    = -vloc_dot + (vim - vloc) / TVlag_;
        f[VIM]     = -vim_dot + (vinv - vim) / TVmeas_;
        f[VSITE]   = -vsite_dot + (ec - vsite) / TVmeas_;
        f[FMEAS]   = -fmeas_dot + Math::clamp(W0_ * (freq - fmeas) / Tfrq_, W0_ * FRmin_, W0_ * FRmax_) / W0_;
        f[PMEAS]   = -pmeas_dot + (pmw - pmeas) / TPmeas_;
        f[QMEAS]   = -qmeas_dot + (qmv - qmeas) / TQmeas_;
        f[PTARGET] = -ptarget + Math::clamp(pdroop + pref + paux, Prefmin_, Prefmax_);
        f[QTARGET] = -qtarget + Math::clamp(v_on_ * Math::clamp(xpv + xiv, Qvcmin_, Qvcmax_) + (ONE<RealT> - v_on_) * qref + qaux, Qrefmin_, Qrefmax_);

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
      void Repcgfmc1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Repcgfmc1");
        const Model::ParameterReader    reader(data, "Repcgfmc1");

        vrefgfm_ = initial_values.requireReal(InitialValue::vrefgfm);
        wrefgfm_ = initial_values.requireReal(InitialValue::wrefgfm);
        pcmdgfl_ = initial_values.requireReal(InitialValue::pcmdgfl);
        qcmdgfl_ = initial_values.requireReal(InitialValue::qcmdgfl);
        p_       = initial_values.readReal(InitialValue::p).value_or(p_);
        q_       = initial_values.readReal(InitialValue::q).value_or(q_);
        freq_    = initial_values.readReal(InitialValue::freq).value_or(freq_);
        vinv_    = initial_values.readReal(InitialValue::vinv).value_or(vinv_);
        paux_    = initial_values.readReal(InitialValue::paux).value_or(paux_);
        qaux_    = initial_values.readReal(InitialValue::qaux).value_or(qaux_);
        vref_    = initial_values.readReal(InitialValue::vref).value_or(vref_);
        qref_    = initial_values.readReal(InitialValue::qref).value_or(qref_);
        pref_    = initial_values.readReal(InitialValue::pref).value_or(pref_);
        freqref_ = initial_values.readReal(InitialValue::freqref).value_or(freqref_);

        VFlag_    = reader.readBool(Params::VFlag).value_or(VFlag_);
        VrefFlag_ = reader.readBool(Params::VrefFlag).value_or(VrefFlag_);
        FFRFlag_  = reader.readBool(Params::FFRFlag).value_or(FFRFlag_);
        FRmax_    = reader.readReal(Params::FRmax).value_or(FRmax_);
        FRmin_    = reader.readReal(Params::FRmin).value_or(FRmin_);
        Tfrq_     = reader.readNonNegative(Params::Tfrq).value_or(Tfrq_);
        Vfth_     = reader.readNonNegative(Params::Vfth).value_or(Vfth_);
        Frefmax_  = reader.readReal(Params::Frefmax).value_or(Frefmax_);
        Frefmin_  = reader.readReal(Params::Frefmin).value_or(Frefmin_);
        Tfref_    = reader.readNonNegative(Params::Tfref).value_or(Tfref_);
        TVmeas_   = reader.readNonNegative(Params::TVmeas).value_or(TVmeas_);
        TVlag_    = reader.readNonNegative(Params::TVlag).value_or(TVlag_);
        Rloss_    = reader.readReal(Params::Rloss).value_or(Rloss_);
        Xloss_    = reader.readReal(Params::Xloss).value_or(Xloss_);
        Vrefmax_  = reader.readReal(Params::Vrefmax).value_or(Vrefmax_);
        Vrefmin_  = reader.readReal(Params::Vrefmin).value_or(Vrefmin_);
        TVref_    = reader.readNonNegative(Params::TVref).value_or(TVref_);
        dbfL1_    = reader.readReal(Params::dbfL1).value_or(dbfL1_);
        dbfH1_    = reader.readNonNegative(Params::dbfH1).value_or(dbfH1_);
        Ddn_      = reader.readNonNegative(Params::Ddn).value_or(Ddn_);
        Dup_      = reader.readNonNegative(Params::Dup).value_or(Dup_);
        Pfreqmax_ = reader.readReal(Params::Pfreqmax).value_or(Pfreqmax_);
        Pfreqmin_ = reader.readReal(Params::Pfreqmin).value_or(Pfreqmin_);
        Prefmax_  = reader.readReal(Params::Prefmax).value_or(Prefmax_);
        Prefmin_  = reader.readReal(Params::Prefmin).value_or(Prefmin_);
        TPmeas_   = reader.readNonNegative(Params::TPmeas).value_or(TPmeas_);
        Kip_      = reader.readNonNegative(Params::Kip).value_or(Kip_);
        PerrRmax_ = reader.readReal(Params::PerrRmax).value_or(PerrRmax_);
        PerrRmin_ = reader.readReal(Params::PerrRmin).value_or(PerrRmin_);
        Perrmax_  = reader.readReal(Params::Perrmax).value_or(Perrmax_);
        Perrmin_  = reader.readReal(Params::Perrmin).value_or(Perrmin_);
        TPlag_    = reader.readNonNegative(Params::TPlag).value_or(TPlag_);
        Qrefmax_  = reader.readReal(Params::Qrefmax).value_or(Qrefmax_);
        Qrefmin_  = reader.readReal(Params::Qrefmin).value_or(Qrefmin_);
        TQmeas_   = reader.readNonNegative(Params::TQmeas).value_or(TQmeas_);
        Kiq_      = reader.readNonNegative(Params::Kiq).value_or(Kiq_);
        QerrRmax_ = reader.readReal(Params::QerrRmax).value_or(QerrRmax_);
        QerrRmin_ = reader.readReal(Params::QerrRmin).value_or(QerrRmin_);
        Qerrmax_  = reader.readReal(Params::Qerrmax).value_or(Qerrmax_);
        Qerrmin_  = reader.readReal(Params::Qerrmin).value_or(Qerrmin_);
        TQlag_    = reader.readNonNegative(Params::TQlag).value_or(TQlag_);
        Verrmax_  = reader.readReal(Params::Verrmax).value_or(Verrmax_);
        Verrmin_  = reader.readReal(Params::Verrmin).value_or(Verrmin_);
        dbVSL1_   = reader.readReal(Params::dbVSL1).value_or(dbVSL1_);
        dbVSH1_   = reader.readNonNegative(Params::dbVSH1).value_or(dbVSH1_);
        Kpvc_     = reader.readNonNegative(Params::Kpvc).value_or(Kpvc_);
        Kivc_     = reader.readNonNegative(Params::Kivc).value_or(Kivc_);
        Qvcmax_   = reader.readReal(Params::Qvcmax).value_or(Qvcmax_);
        Qvcmin_   = reader.readReal(Params::Qvcmin).value_or(Qvcmin_);
        Tvc_      = reader.readNonNegative(Params::Tvc).value_or(Tvc_);
        MVABase_  = reader.readReal(Params::MVABase).value_or(MVABase_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Repcgfmc1<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::vrefgfm, [this]
                      { return y_.getData()[VGFM]; });
        monitor_->set(Variable::wrefgfm, [this]
                      { return y_.getData()[WGFM]; });
        monitor_->set(Variable::pcmdgfl, [this]
                      { return y_.getData()[PGFL]; });
        monitor_->set(Variable::qcmdgfl, [this]
                      { return y_.getData()[QGFL]; });
        monitor_->set(Variable::ptarget, [this]
                      { return y_.getData()[PTARGET]; });
        monitor_->set(Variable::qtarget, [this]
                      { return y_.getData()[QTARGET]; });
        monitor_->set(Variable::vsite, [this]
                      { return y_.getData()[VSITE]; });
        monitor_->set(Variable::fmeas, [this]
                      { return y_.getData()[FMEAS]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Repcgfmc1<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<REPCGFMC1_MANIFEST>({&Tfrq_, &Tfref_, &TVmeas_, &TVlag_, &TVref_, &TPmeas_, &TPlag_, &TQmeas_, &TQlag_, &Tvc_});

        this->setComponentBase(MVABase_ * static_cast<RealT>(1.0e6));

        if (VFlag_)
        {
          v_on_ = ONE<RealT>;
        }
        if (VrefFlag_)
        {
          vref_on_ = ONE<RealT>;
        }
      }

    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
