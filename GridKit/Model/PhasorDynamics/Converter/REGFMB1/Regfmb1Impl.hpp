/**
 * @file Regfmb1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the REGFMB1 converter model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <numbers>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/REGFMB1/Regfmb1.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/REGFMB1/Regfmb1Data.hpp>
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
       * @brief Construct a REGFMB1 converter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Regfmb1<scalar_type, index_type>::Regfmb1(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Regfmb1InternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Regfmb1ExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Regfmb1CouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Regfmb1<scalar_type, index_type>::~Regfmb1() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Regfmb1<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Regfmb1SignalOutputs::speed>())
        {
          port.link(&y[OMEGA], &indices[OMEGA]);
        }
        if (auto port = ports_.out.template get<Regfmb1SignalOutputs::ir>())
        {
          port.link(&y[Y_IR], &indices[Y_IR]);
        }
        if (auto port = ports_.out.template get<Regfmb1SignalOutputs::ii>())
        {
          port.link(&y[Y_II], &indices[Y_II]);
        }
        if (auto port = ports_.out.template get<Regfmb1SignalOutputs::pbranch>())
        {
          port.link(&y[PBR], &indices[PBR]);
        }
        if (auto port = ports_.out.template get<Regfmb1SignalOutputs::qbranch>())
        {
          port.link(&y[QBR], &indices[QBR]);
        }
        return 0;
      }

      /**
       * @brief Validate the REGFMB1 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Regfmb1<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Regfmb1");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Xe_ >= static_cast<RealT>(1.0e-4), "Xe must be at least 1e-4");
        checks.check(kiv_ > ZERO<RealT>, "kiv must be positive");
        checks.check(mp_ > ZERO<RealT>, "mp must be positive");
        checks.check(Dwmin_ < ZERO<RealT> && Dwmax_ > ZERO<RealT>, "Dwmin must be negative and Dwmax positive");
        checks.check(kiPLL_ > ZERO<RealT>, "kiPLL must be positive");
        checks.check(DwPLLmin_ < ZERO<RealT> && DwPLLmax_ > ZERO<RealT>, "DwPLLmin must be negative and DwPLLmax positive");
        checks.check(H_ > ZERO<RealT>, "H must be positive");
        checks.check(Xe_ * Issmax_ <= ONE<RealT>, "Issmax must not exceed 1/Xe");
        checks.check(Ifaultmax_ <= ZERO<RealT> || Issmax_ <= Ifaultmax_, "Issmax must not exceed Ifaultmax");
        checks.check(Ke_ <= ONE<RealT>, "Ke must not exceed 1");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Regfmb1<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Regfmb1: cannot initialize with invalid configuration\n";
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
        const ScalarT omega{speed_};
        const ScalarT pbr{pbranch_};
        const ScalarT qbr{qbranch_};
        const ScalarT wref{wref_};

        const ScalarT iiu    = this->toComponentBase(ii);
        const ScalarT iru    = this->toComponentBase(ir);
        const ScalarT evi    = vi + Xe_ * iru + Re_ * iiu;
        const ScalarT evr    = vr + Re_ * iru - Xe_ * iiu;
        const ScalarT e      = std::sqrt(evr * evr + evi * evi);
        const ScalarT odrp   = omega + pll_on_ * (-omega);
        W0_                  = TWO<RealT> * std::numbers::pi_v<RealT> * static_cast<RealT>(freq_system_base_);
        const ScalarT dpll   = std::atan2(vi, vr);
        const ScalarT cosd   = std::cos(dpll);
        const ScalarT sind   = std::sin(dpll);
        const ScalarT idm    = this->toComponentBase(ir * cosd + ii * sind);
        const ScalarT iqm    = this->toComponentBase(ir * sind - ii * cosd);
        const ScalarT iother = Math::clamp(iqm + pprio_ * (idm - iqm), -Iss_, Iss_);
        const ScalarT irem   = std::sqrt(Math::max(Iss_ * Iss_ - iother * iother, ZERO<RealT>));
        const ScalarT iqmax  = Iprio_ + pprio_ * (irem - Iprio_);

        y[DIT]   = std::atan2(evi * vr - evr * vi, evr * vr + evi * vi);
        y[XE]    = e;
        y[XD]    = ZERO<RealT>;
        y[OMEGA] = speed_;
        y[PD]    = (ONE<RealT> + odrp - wref) / mp_;
        y[VM]    = ec;
        y[PM]    = this->toComponentBase(pbr);
        y[QM]    = this->toComponentBase(qbr);
        y[IDM]   = idm;
        y[IQM]   = iqm;
        y[DHI]   = Dmax_;
        y[DLO]   = -Dmax_;
        y[XPLL]  = ZERO<RealT>;
        y[DPLL]  = dpll;
        y[OMPLL] = ZERO<RealT>;
        y[IREM]  = irem;
        y[EMIN]  = std::sqrt((ec - iqmax * Xe_) * (ec - iqmax * Xe_) + idm * idm * Xe_ * Xe_);
        y[EMAX]  = std::sqrt((ec + iqmax * Xe_) * (ec + iqmax * Xe_) + idm * idm * Xe_ * Xe_);
        y[E]     = e;
        y[Y_IR]  = ir_;
        y[Y_II]  = ii_;
        y[PBR]   = pbranch_;
        y[QBR]   = qbranch_;

        w[WREF] = ScalarT{wref_};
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
      int Regfmb1<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[DIT]   = in_service_;
        tag_[XE]    = in_service_;
        tag_[XD]    = in_service_;
        tag_[OMEGA] = in_service_;
        tag_[PD]    = in_service_;
        tag_[VM]    = in_service_;
        tag_[PM]    = in_service_;
        tag_[QM]    = in_service_;
        tag_[IDM]   = in_service_;
        tag_[IQM]   = in_service_;
        tag_[DHI]   = in_service_;
        tag_[DLO]   = in_service_;
        tag_[XPLL]  = in_service_;
        tag_[DPLL]  = in_service_;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Regfmb1<scalar_type, index_type>::setIndices()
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
      void Regfmb1<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Regfmb1<scalar_type, index_type>::scatter()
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
      int Regfmb1<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Regfmb1<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Regfmb1<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        if (!in_service_)
        {
          return this->evaluateOutOfService(y, f);
        }

        const ScalarT dit   = y[DIT];
        const ScalarT xe    = y[XE];
        const ScalarT xd    = y[XD];
        const ScalarT omega = y[OMEGA];
        const ScalarT pd    = y[PD];
        const ScalarT vm    = y[VM];
        const ScalarT pm    = y[PM];
        const ScalarT qm    = y[QM];
        const ScalarT idm   = y[IDM];
        const ScalarT iqm   = y[IQM];
        const ScalarT dhi   = y[DHI];
        const ScalarT dlo   = y[DLO];
        const ScalarT xpll  = y[XPLL];
        const ScalarT dpll  = y[DPLL];
        const ScalarT ompll = y[OMPLL];
        const ScalarT irem  = y[IREM];
        const ScalarT emin  = y[EMIN];
        const ScalarT emax  = y[EMAX];
        const ScalarT e     = y[E];
        const ScalarT ir    = y[Y_IR];
        const ScalarT ii    = y[Y_II];
        const ScalarT pbr   = y[PBR];
        const ScalarT qbr   = y[QBR];

        const ScalarT dit_dot   = yp[DIT];
        const ScalarT xe_dot    = yp[XE];
        const ScalarT xd_dot    = yp[XD];
        const ScalarT omega_dot = yp[OMEGA];
        const ScalarT pd_dot    = yp[PD];
        const ScalarT vm_dot    = yp[VM];
        const ScalarT pm_dot    = yp[PM];
        const ScalarT qm_dot    = yp[QM];
        const ScalarT idm_dot   = yp[IDM];
        const ScalarT iqm_dot   = yp[IQM];
        const ScalarT dhi_dot   = yp[DHI];
        const ScalarT dlo_dot   = yp[DLO];
        const ScalarT xpll_dot  = yp[XPLL];
        const ScalarT dpll_dot  = yp[DPLL];

        const ScalarT wref = w[WREF];
        const ScalarT pref = this->toComponentBase(w[PREF]);
        const ScalarT vref = w[VREF];
        const ScalarT qref = this->toComponentBase(w[QREF]);

        const ScalarT ec = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);
        const ScalarT vr = w[VR];
        const ScalarT vi = w[VI];

        const ScalarT cosd   = std::cos(dpll);
        const ScalarT sind   = std::sin(dpll);
        const ScalarT awake  = Math::above(ec, Vpllfrz_);
        const ScalarT vq     = awake * (vi * cosd - vr * sind);
        const ScalarT odrp   = omega + pll_on_ * (ompll - omega);
        const ScalarT damp   = D1_ * omega + D2_ * (omega - xd);
        const ScalarT accel  = (pref - droop_on_ * pd - pm - damp) / (TWO<RealT> * H_);
        const ScalarT iother = Math::clamp(iqm + pprio_ * (idm - iqm), -Iss_, Iss_);
        const ScalarT idmax  = irem + pprio_ * (Iprio_ - irem);
        const ScalarT iqmax  = Iprio_ + pprio_ * (irem - Iprio_);
        const ScalarT vcmd   = vref + mq_ * (qref - qm - vdrp_on_ * (iqm - qm));
        const ScalarT delta  = dit + dpll;
        const ScalarT er     = e * std::cos(delta) - vr;
        const ScalarT ei     = e * std::sin(delta) - vi;
        const ScalarT iur    = G_ * er - B_ * ei;
        const ScalarT iui    = B_ * er + G_ * ei;
        const ScalarT scale  = ONE<RealT> + limit_on_ * (Ifaultmax_ / std::sqrt(Ifaultmax_ * Ifaultmax_ + Math::ramp(iur * iur + iui * iui - Ifaultmax_ * Ifaultmax_)) - ONE<RealT>);

        f[DIT]   = -dit_dot + Math::min(Math::max(W0_ * (omega - ompll), (storage_on_ * dlo - dit) / TIME_CONSTANT_MINIMUM<RealT>), (dhi - dit) / TIME_CONSTANT_MINIMUM<RealT>);
        f[XE]    = -xe_dot + Math::min(Math::max(kiv_ * (vcmd - vm), (emin - xe) / TIME_CONSTANT_MINIMUM<RealT>), (emax - xe) / TIME_CONSTANT_MINIMUM<RealT>);
        f[XD]    = -xd_dot + wD_ * (omega - xd);
        f[OMEGA] = -omega_dot + Math::antiwindup(W0_ * omega, W0_ * accel, W0_ * Dwmin_, W0_ * Dwmax_) / W0_;
        f[PD]    = -pd_dot + ((ONE<RealT> + odrp - wref) / mp_ - pd) / Tp_;
        f[VM]    = -vm_dot + (ec - vm) / TVf_;
        f[PM]    = -pm_dot + (this->toComponentBase(pbr) - pm) / Tpf_;
        f[QM]    = -qm_dot + (this->toComponentBase(qbr) - qm) / TQf_;
        f[IDM]   = -idm_dot + (this->toComponentBase(ir * cosd + ii * sind) - idm) / TIf_;
        f[IQM]   = -iqm_dot + (this->toComponentBase(ir * sind - ii * cosd) - iqm) / TIf_;
        f[DHI]   = -dhi_dot + kI_ * Math::min(Math::max(idmax - idm, -dhi / (TIME_CONSTANT_MINIMUM<RealT> * RI_)), (Dmax_ - dhi) / (TIME_CONSTANT_MINIMUM<RealT> * RI_));
        f[DLO]   = -dlo_dot + kI_ * Math::max(Math::min(-Ke_ * idmax - idm, -dlo / (TIME_CONSTANT_MINIMUM<RealT> * RI_)), (-Dmax_ - dlo) / (TIME_CONSTANT_MINIMUM<RealT> * RI_));
        f[XPLL]  = -xpll_dot + Math::antiwindup(W0_ * xpll, W0_ * kiPLL_ * vq, W0_ * DwPLLmin_, W0_ * DwPLLmax_) / W0_;
        f[DPLL]  = -dpll_dot + awake * W0_ * ompll;
        f[OMPLL] = -ompll + Math::clamp(W0_ * (kpPLL_ * vq + xpll), W0_ * DwPLLmin_, W0_ * DwPLLmax_) / W0_;
        f[IREM]  = -irem + std::sqrt(Math::max(Iss_ * Iss_ - iother * iother, ZERO<RealT>));
        f[EMIN]  = -emin + std::sqrt((vm - iqmax * Xe_) * (vm - iqmax * Xe_) + idm * idm * Xe_ * Xe_);
        f[EMAX]  = -emax + std::sqrt((vm + iqmax * Xe_) * (vm + iqmax * Xe_) + idm * idm * Xe_ * Xe_);
        f[E]     = -e + Math::min(Math::max(kpv_ * (vcmd - vm) + xe, emin), emax);
        f[Y_IR]  = -this->toComponentBase(ir) + scale * iur;
        f[Y_II]  = -this->toComponentBase(ii) + scale * iui;
        f[PBR]   = -pbr + vr * ir + vi * ii;
        f[QBR]   = -qbr + vi * ir - vr * ii;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Regfmb1<scalar_type, index_type>::evaluateCouplingResidual(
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
      void Regfmb1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Regfmb1");
        in_service_ = initial_values.readBool(InitialValue::in_service).value_or(true);
        const Model::ParameterReader reader(data, "Regfmb1");

        ir_      = in_service_ ? initial_values.requireReal(InitialValue::ir) : ZERO<RealT>;
        ii_      = in_service_ ? initial_values.requireReal(InitialValue::ii) : ZERO<RealT>;
        speed_   = initial_values.requireReal(InitialValue::speed);
        pbranch_ = initial_values.requireReal(InitialValue::pbranch);
        qbranch_ = initial_values.requireReal(InitialValue::qbranch);
        wref_    = initial_values.readReal(InitialValue::wref).value_or(wref_);
        pref_    = initial_values.readReal(InitialValue::pref).value_or(pref_);
        vref_    = initial_values.readReal(InitialValue::vref).value_or(vref_);
        qref_    = initial_values.readReal(InitialValue::qref).value_or(qref_);

        mva_       = reader.readReal(Params::mva).value_or(mva_);
        wFlag_     = reader.readBool(Params::wFlag).value_or(wFlag_);
        VdrpFlag_  = reader.readBool(Params::VdrpFlag).value_or(VdrpFlag_);
        QVflag_    = reader.readBool(Params::QVflag).value_or(QVflag_);
        PQflag_    = reader.readBool(Params::PQflag).value_or(PQflag_);
        FFlag_     = reader.readBool(Params::FFlag).value_or(FFlag_);
        ESFlag_    = reader.readBool(Params::ESFlag).value_or(ESFlag_);
        Re_        = reader.readNonNegative(Params::Re).value_or(Re_);
        Xe_        = reader.readReal(Params::Xe).value_or(Xe_);
        mq_        = reader.readReal(Params::mq).value_or(mq_);
        kpv_       = reader.readReal(Params::kpv).value_or(kpv_);
        kiv_       = reader.readReal(Params::kiv).value_or(kiv_);
        mp_        = reader.readReal(Params::mp).value_or(mp_);
        Dwmax_     = reader.readReal(Params::Dwmax).value_or(Dwmax_);
        Dwmin_     = reader.readReal(Params::Dwmin).value_or(Dwmin_);
        kpPLL_     = reader.readNonNegative(Params::kpPLL).value_or(kpPLL_);
        kiPLL_     = reader.readReal(Params::kiPLL).value_or(kiPLL_);
        DwPLLmax_  = reader.readReal(Params::DwPLLmax).value_or(DwPLLmax_);
        DwPLLmin_  = reader.readReal(Params::DwPLLmin).value_or(DwPLLmin_);
        Tp_        = reader.readNonNegative(Params::Tp).value_or(Tp_);
        H_         = reader.readReal(Params::H).value_or(H_);
        D1_        = reader.readReal(Params::D1).value_or(D1_);
        D2_        = reader.readReal(Params::D2).value_or(D2_);
        wD_        = reader.readNonNegative(Params::wD).value_or(wD_);
        Issmax_    = reader.readReal(Params::Issmax).value_or(Issmax_);
        Kf_        = reader.readReal(Params::Kf).value_or(Kf_);
        kI_        = reader.readNonNegative(Params::kI).value_or(kI_);
        Ifaultmax_ = reader.readReal(Params::Ifaultmax).value_or(Ifaultmax_);
        Tpf_       = reader.readNonNegative(Params::Tpf).value_or(Tpf_);
        TQf_       = reader.readNonNegative(Params::TQf).value_or(TQf_);
        TVf_       = reader.readNonNegative(Params::TVf).value_or(TVf_);
        TIf_       = reader.readNonNegative(Params::TIf).value_or(TIf_);
        Ke_        = reader.readNonNegative(Params::Ke).value_or(Ke_);
        Vpllfrz_   = reader.readNonNegative(Params::Vpllfrz).value_or(Vpllfrz_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Regfmb1<scalar_type, index_type>::initializeMonitor()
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
                      { return y_.getData()[DIT] + y_.getData()[DPLL]; });
        monitor_->set(Variable::e, [this]
                      { return y_.getData()[E]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Regfmb1<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<REGFMB1_MANIFEST>({&Tp_, &Tpf_, &TQf_, &TVf_, &TIf_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        G_   = Re_ / (Re_ * Re_ + Xe_ * Xe_);
        B_   = -Xe_ / (Re_ * Re_ + Xe_ * Xe_);
        Iss_ = Issmax_;
        if (Issmax_ <= ZERO<RealT>)
        {
          Iss_ = ONE<RealT> / Xe_;
        }
        Iprio_ = Iss_;
        if (Kf_ > ZERO<RealT>)
        {
          Iprio_ = Kf_ * Iss_;
        }
        Dmax_ = std::asin(std::min(Xe_ * Iss_, ONE<RealT>));
        RI_   = std::max(kI_, static_cast<RealT>(1.0e-6));
        if (Ifaultmax_ > ZERO<RealT>)
        {
          limit_on_ = ONE<RealT>;
        }
        if (QVflag_ && VdrpFlag_)
        {
          vdrp_on_ = ONE<RealT>;
        }
        if (PQflag_)
        {
          pprio_ = ONE<RealT>;
        }
        if (wFlag_)
        {
          pll_on_ = ONE<RealT>;
        }
        if (FFlag_)
        {
          droop_on_ = ONE<RealT>;
        }
        if (ESFlag_)
        {
          storage_on_ = ONE<RealT>;
        }
      }

    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
