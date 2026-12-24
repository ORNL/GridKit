/**
 * @file Regfmc1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the REGFMC1 converter model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <numbers>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/REGFMC1/Regfmc1.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/REGFMC1/Regfmc1Data.hpp>
#include <GridKit/Model/PhasorDynamics/ModelMath.hpp>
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
       * @brief Construct a REGFMC1 converter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Regfmc1<scalar_type, index_type>::Regfmc1(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Regfmc1InternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Regfmc1ExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Regfmc1CouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Regfmc1<scalar_type, index_type>::~Regfmc1() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Regfmc1<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Regfmc1SignalOutputs::ir>())
        {
          port.link(&y[Y_IR], &indices[Y_IR]);
        }
        if (auto port = ports_.out.template get<Regfmc1SignalOutputs::ii>())
        {
          port.link(&y[Y_II], &indices[Y_II]);
        }
        if (auto port = ports_.out.template get<Regfmc1SignalOutputs::pbranch>())
        {
          port.link(&y[PBR], &indices[PBR]);
        }
        if (auto port = ports_.out.template get<Regfmc1SignalOutputs::qbranch>())
        {
          port.link(&y[QBR], &indices[QBR]);
        }
        if (auto port = ports_.out.template get<Regfmc1SignalOutputs::vterm>())
        {
          port.link(&y[VTERM], &indices[VTERM]);
        }
        if (auto port = ports_.out.template get<Regfmc1SignalOutputs::speed>())
        {
          port.link(&y[DWM], &indices[DWM]);
        }
        return 0;
      }

      /**
       * @brief Validate the REGFMC1 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Regfmc1<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Regfmc1");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Xe_ >= static_cast<RealT>(0.04) && Xe_ <= static_cast<RealT>(0.4), "Xe must be from 0.04 to 0.4");
        checks.check(Re_ <= static_cast<RealT>(0.25) * Xe_, "Re must not exceed 0.25 Xe");
        checks.check(H_ >= static_cast<RealT>(0.1), "H must be at least 0.1");
        checks.check(!FFlag_ || Mp_ > ZERO<RealT>, "Mp must be positive with FFlag");
        checks.check(!Vflag_ || Mq_ > ZERO<RealT>, "Mq must be positive with Vflag");
        checks.check(DEmin_ < ZERO<RealT> && DEmax_ > ZERO<RealT>, "DEmin must be negative and DEmax positive");
        checks.check(DPDmin_ < ZERO<RealT> && DPDmax_ > ZERO<RealT>, "DPDmin must be negative and DPDmax positive");
        checks.check(DPGFMmin_ < ZERO<RealT> && DPGFMmax_ > ZERO<RealT>, "DPGFMmin must be negative and DPGFMmax positive");
        checks.check(Dwmin_ < ZERO<RealT> && Dwmax_ > ZERO<RealT>, "Dwmin must be negative and Dwmax positive");
        checks.check(dbVL1_ <= ZERO<RealT>, "dbVL1 must not be positive");
        checks.check(Kf_ > ZERO<RealT> && Kf_ <= ONE<RealT>, "Kf must be positive and at most 1");
        checks.check(PcmdGFLmin_ < PcmdGFLmax_, "PcmdGFLmin must be less than PcmdGFLmax");
        checks.check(QcmdGFLmin_ < QcmdGFLmax_, "QcmdGFLmin must be less than QcmdGFLmax");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Regfmc1<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Regfmc1: cannot initialize with invalid configuration\n";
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
        const ScalarT dwm{speed_};
        const ScalarT vref{vref_};
        const ScalarT wref{wref_};
        const ScalarT pcmdgfl{this->toComponentBase(pcmdgfl_)};
        const ScalarT qcmdgfl{this->toComponentBase(qcmdgfl_)};

        const ScalarT ipcmd  = Math::clamp(pcmdgfl, PcmdGFLmin_, PcmdGFLmax_) / Math::max(ec, Vmin_);
        const ScalarT iqcmd  = Math::clamp(qcmdgfl, QcmdGFLmin_, QcmdGFLmax_) / Math::max(ec, Vmin_) + Kqv_ * Math::deadband2(Vref0_ - ec, dbVL1_, dbVH1_);
        const ScalarT ih     = pprio_ * ipcmd + (ONE<RealT> - pprio_) * iqcmd;
        const ScalarT circle = sqrtramp((Ilim_ - ih) * (Ilim_ + ih));
        const ScalarT ipmax  = pprio_ * Kf_ * Ilim_ + (ONE<RealT> - pprio_) * circle;
        const ScalarT iqmax  = (ONE<RealT> - pprio_) * Kf_ * Ilim_ + pprio_ * circle;
        W0_                  = TWO<RealT> * std::numbers::pi_v<RealT> * static_cast<RealT>(freq_system_base_);
        const ScalarT iqerr  = Kv_ * (vref - ec);
        const ScalarT e      = vref + Math::clamp(KpE_ * iqerr, DEmin_, DEmax_);
        const ScalarT delta  = std::atan2(vi, vr);
        const ScalarT ei     = e * std::sin(delta) - vi;
        const ScalarT er     = e * std::cos(delta) - vr;
        const ScalarT iim    = B_ * er + G_ * ei;
        const ScalarT irm    = G_ * er - B_ * ei;

        y[DELTA] = delta;
        y[E]     = e;
        y[XD]    = ZERO<RealT>;
        y[DWM]   = speed_;
        y[XE]    = ZERO<RealT>;
        y[WMEAS] = ONE<RealT> + dwm;
        y[PINV]  = vr * irm + vi * iim;
        y[WREFM] = wref;
        y[VREFM] = vref;
        y[VINV]  = ec;
        y[IQINV] = ZERO<RealT>;
        y[IPCMD] = ipcmd;
        y[IQCMD] = iqcmd;
        y[IPGFL] = Math::clamp(ipcmd, -ipmax, ipmax);
        y[IQGFL] = Math::clamp(iqcmd, -iqmax, iqmax);
        y[Y_IR]  = ir_;
        y[Y_II]  = ii_;
        y[PBR]   = pbranch_;
        y[QBR]   = qbranch_;
        y[VTERM] = vterm_;

        w[VREF]    = ScalarT{vref_};
        w[WREF]    = ScalarT{wref_};
        w[PCMDGFL] = ScalarT{pcmdgfl_};
        w[QCMDGFL] = ScalarT{qcmdgfl_};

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
      int Regfmc1<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[DELTA] = in_service_;
        tag_[E]     = in_service_;
        tag_[XD]    = in_service_;
        tag_[DWM]   = in_service_;
        tag_[XE]    = in_service_;
        tag_[WMEAS] = in_service_;
        tag_[PINV]  = in_service_;
        tag_[WREFM] = in_service_;
        tag_[VREFM] = in_service_;
        tag_[VINV]  = in_service_;
        tag_[IQINV] = in_service_;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Regfmc1<scalar_type, index_type>::setIndices()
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
      void Regfmc1<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Regfmc1<scalar_type, index_type>::scatter()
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
      int Regfmc1<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Regfmc1<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Regfmc1<scalar_type, index_type>::evaluateInternalResidual(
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
        const ScalarT e     = y[E];
        const ScalarT xd    = y[XD];
        const ScalarT dwm   = y[DWM];
        const ScalarT xe    = y[XE];
        const ScalarT wmeas = y[WMEAS];
        const ScalarT pinv  = y[PINV];
        const ScalarT wrefm = y[WREFM];
        const ScalarT vrefm = y[VREFM];
        const ScalarT vinv  = y[VINV];
        const ScalarT iqinv = y[IQINV];
        const ScalarT ipcmd = y[IPCMD];
        const ScalarT iqcmd = y[IQCMD];
        const ScalarT ipgfl = y[IPGFL];
        const ScalarT iqgfl = y[IQGFL];
        const ScalarT ir    = y[Y_IR];
        const ScalarT ii    = y[Y_II];
        const ScalarT pbr   = y[PBR];
        const ScalarT qbr   = y[QBR];
        const ScalarT vterm = y[VTERM];

        const ScalarT delta_dot = yp[DELTA];
        const ScalarT e_dot     = yp[E];
        const ScalarT xd_dot    = yp[XD];
        const ScalarT dwm_dot   = yp[DWM];
        const ScalarT xe_dot    = yp[XE];
        const ScalarT wmeas_dot = yp[WMEAS];
        const ScalarT pinv_dot  = yp[PINV];
        const ScalarT wrefm_dot = yp[WREFM];
        const ScalarT vrefm_dot = yp[VREFM];
        const ScalarT vinv_dot  = yp[VINV];
        const ScalarT iqinv_dot = yp[IQINV];

        const ScalarT vref    = w[VREF];
        const ScalarT wref    = w[WREF];
        const ScalarT pcmdgfl = this->toComponentBase(w[PCMDGFL]);
        const ScalarT qcmdgfl = this->toComponentBase(w[QCMDGFL]);

        const ScalarT ec = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);
        const ScalarT vr = w[VR];
        const ScalarT vi = w[VI];

        const ScalarT er     = e * std::cos(delta) - vr;
        const ScalarT ei     = e * std::sin(delta) - vi;
        const ScalarT irm    = G_ * er - B_ * ei;
        const ScalarT iim    = B_ * er + G_ * ei;
        const ScalarT iur    = irm + (vr * ipgfl + vi * iqgfl) / ec;
        const ScalarT iui    = iim + (vi * ipgfl - vr * iqgfl) / ec;
        const ScalarT scale  = Ilim_ / std::sqrt(Ilim_ * Ilim_ + Math::ramp(iur * iur + iui * iui - Ilim_ * Ilim_));
        const ScalarT pdamp  = Math::clamp(D1_ * dwm + D2_ * (dwm - xd), DPDmin_, DPDmax_);
        const ScalarT pcmd   = Math::clamp(Kw_ * (wrefm - wmeas), DPGFMmin_, DPGFMmax_);
        const ScalarT iqerr  = Kv_ * (vrefm - vinv) - iqinv;
        const ScalarT ih     = pprio_ * ipcmd + (ONE<RealT> - pprio_) * iqcmd;
        const ScalarT circle = sqrtramp((Ilim_ - ih) * (Ilim_ + ih));
        const ScalarT ipmax  = pprio_ * Kf_ * Ilim_ + (ONE<RealT> - pprio_) * circle;
        const ScalarT iqmax  = (ONE<RealT> - pprio_) * Kf_ * Ilim_ + pprio_ * circle;

        f[DELTA] = -delta_dot + W0_ * dwm;
        f[E]     = -e_dot + (vrefm + Math::clamp(KpE_ * iqerr + xe, DEmin_, DEmax_) - e) / TVSM_;
        f[XD]    = -xd_dot + wD_ * (dwm - xd);
        f[DWM]   = -dwm_dot + Math::antiwindup(W0_ * dwm, (pcmd - pinv - pdamp) / (TWO<RealT> * H_), W0_ * Dwmin_, W0_ * Dwmax_);
        f[XE]    = -xe_dot + Math::antiwindup(xe, KiE_ * iqerr, DEmin_, DEmax_);
        f[WMEAS] = -wmeas_dot + (ONE<RealT> + dwm - wmeas) / Twm_;
        f[PINV]  = -pinv_dot + (vr * irm + vi * iim - pinv) / TPf_;
        f[WREFM] = -wrefm_dot + (wref - wrefm) / Twr_;
        f[VREFM] = -vrefm_dot + (vref - vrefm) / TVr_;
        f[VINV]  = -vinv_dot + (ec - vinv) / TVf_;
        f[IQINV] = -iqinv_dot + ((vi * irm - vr * iim) / ec - iqinv) / TIf_;
        f[IPCMD] = -ipcmd + Math::clamp(pcmdgfl, PcmdGFLmin_, PcmdGFLmax_) / Math::max(vinv, Vmin_);
        f[IQCMD] = -iqcmd + Math::clamp(qcmdgfl, QcmdGFLmin_, QcmdGFLmax_) / Math::max(vinv, Vmin_) + Kqv_ * Math::deadband2(Vref0_ - vinv, dbVL1_, dbVH1_);
        f[IPGFL] = -ipgfl + Math::clamp(ipcmd, -ipmax, ipmax);
        f[IQGFL] = -iqgfl + Math::clamp(iqcmd, -iqmax, iqmax);
        f[Y_IR]  = -this->toComponentBase(ir) + scale * iur;
        f[Y_II]  = -this->toComponentBase(ii) + scale * iui;
        f[PBR]   = -pbr + vr * ir + vi * ii;
        f[QBR]   = -qbr + vi * ir - vr * ii;
        f[VTERM] = -vterm + ec;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Regfmc1<scalar_type, index_type>::evaluateCouplingResidual(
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
      void Regfmc1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Regfmc1");
        in_service_ = initial_values.readBool(InitialValue::in_service).value_or(true);
        const Model::ParameterReader reader(data, "Regfmc1");

        ir_      = in_service_ ? initial_values.requireReal(InitialValue::ir) : ZERO<RealT>;
        ii_      = in_service_ ? initial_values.requireReal(InitialValue::ii) : ZERO<RealT>;
        pbranch_ = initial_values.requireReal(InitialValue::pbranch);
        qbranch_ = initial_values.requireReal(InitialValue::qbranch);
        vterm_   = initial_values.requireReal(InitialValue::vterm);
        speed_   = initial_values.requireReal(InitialValue::speed);
        vref_    = initial_values.readReal(InitialValue::vref).value_or(vref_);
        wref_    = initial_values.readReal(InitialValue::wref).value_or(wref_);
        pcmdgfl_ = initial_values.readReal(InitialValue::pcmdgfl).value_or(pcmdgfl_);
        qcmdgfl_ = initial_values.readReal(InitialValue::qcmdgfl).value_or(qcmdgfl_);

        mva_        = reader.readReal(Params::mva).value_or(mva_);
        FFlag_      = reader.readBool(Params::FFlag).value_or(FFlag_);
        Vflag_      = reader.readBool(Params::Vflag).value_or(Vflag_);
        PQFlag_     = reader.readBool(Params::PQFlag).value_or(PQFlag_);
        Re_         = reader.readNonNegative(Params::Re).value_or(Re_);
        Xe_         = reader.readReal(Params::Xe).value_or(Xe_);
        Mq_         = reader.readReal(Params::Mq).value_or(Mq_);
        KpE_        = reader.readNonNegative(Params::KpE).value_or(KpE_);
        KiE_        = reader.readNonNegative(Params::KiE).value_or(KiE_);
        DEmax_      = reader.readReal(Params::DEmax).value_or(DEmax_);
        DEmin_      = reader.readReal(Params::DEmin).value_or(DEmin_);
        DPDmax_     = reader.readReal(Params::DPDmax).value_or(DPDmax_);
        DPDmin_     = reader.readReal(Params::DPDmin).value_or(DPDmin_);
        TVr_        = reader.readNonNegative(Params::TVr).value_or(TVr_);
        TVSM_       = reader.readNonNegative(Params::TVSM).value_or(TVSM_);
        DPGFMmax_   = reader.readReal(Params::DPGFMmax).value_or(DPGFMmax_);
        DPGFMmin_   = reader.readReal(Params::DPGFMmin).value_or(DPGFMmin_);
        Twr_        = reader.readNonNegative(Params::Twr).value_or(Twr_);
        Twm_        = reader.readNonNegative(Params::Twm).value_or(Twm_);
        Mp_         = reader.readReal(Params::Mp).value_or(Mp_);
        Dwmax_      = reader.readReal(Params::Dwmax).value_or(Dwmax_);
        Dwmin_      = reader.readReal(Params::Dwmin).value_or(Dwmin_);
        H_          = reader.readReal(Params::H).value_or(H_);
        D1_         = reader.readNonNegative(Params::D1).value_or(D1_);
        D2_         = reader.readNonNegative(Params::D2).value_or(D2_);
        wD_         = reader.readNonNegative(Params::wD).value_or(wD_);
        TVf_        = reader.readNonNegative(Params::TVf).value_or(TVf_);
        TPf_        = reader.readNonNegative(Params::TPf).value_or(TPf_);
        TIf_        = reader.readNonNegative(Params::TIf).value_or(TIf_);
        Vmin_       = reader.readNonNegative(Params::Vmin).value_or(Vmin_);
        Vref0_      = reader.readReal(Params::Vref0).value_or(Vref0_);
        dbVL1_      = reader.readReal(Params::dbVL1).value_or(dbVL1_);
        dbVH1_      = reader.readNonNegative(Params::dbVH1).value_or(dbVH1_);
        Kqv_        = reader.readNonNegative(Params::Kqv).value_or(Kqv_);
        Imax_       = reader.readReal(Params::Imax).value_or(Imax_);
        Kf_         = reader.readReal(Params::Kf).value_or(Kf_);
        PcmdGFLmax_ = reader.readReal(Params::PcmdGFLmax).value_or(PcmdGFLmax_);
        PcmdGFLmin_ = reader.readReal(Params::PcmdGFLmin).value_or(PcmdGFLmin_);
        QcmdGFLmax_ = reader.readReal(Params::QcmdGFLmax).value_or(QcmdGFLmax_);
        QcmdGFLmin_ = reader.readReal(Params::QcmdGFLmin).value_or(QcmdGFLmin_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Regfmc1<scalar_type, index_type>::initializeMonitor()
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
        monitor_->set(Variable::vterm, [this]
                      { return y_.getData()[VTERM]; });
        monitor_->set(Variable::speed, [this]
                      { return y_.getData()[DWM]; });
        monitor_->set(Variable::delta, [this]
                      { return y_.getData()[DELTA]; });
        monitor_->set(Variable::e, [this]
                      { return y_.getData()[E]; });
        monitor_->set(Variable::ipgfl, [this]
                      { return y_.getData()[IPGFL]; });
        monitor_->set(Variable::iqgfl, [this]
                      { return y_.getData()[IQGFL]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Regfmc1<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<REGFMC1_MANIFEST>({&TVr_, &TVSM_, &Twr_, &Twm_, &TVf_, &TPf_, &TIf_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        G_    = Re_ / (Re_ * Re_ + Xe_ * Xe_);
        B_    = -Xe_ / (Re_ * Re_ + Xe_ * Xe_);
        Ilim_ = static_cast<RealT>(1000.0);
        if (Imax_ > ZERO<RealT>)
        {
          Ilim_ = Imax_;
        }
        if (FFlag_)
        {
          Kw_ = ONE<RealT> / Mp_;
        }
        if (Vflag_)
        {
          Kv_ = ONE<RealT> / Mq_;
        }
        if (PQFlag_)
        {
          pprio_ = ONE<RealT>;
        }
      }

    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
