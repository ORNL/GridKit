/**
 * @file DeraImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the DERA converter model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <numbers>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/DERA/Dera.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/DERA/DeraData.hpp>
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
       * @brief Construct a DERA converter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Dera<scalar_type, index_type>::Dera(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<DeraInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<DeraExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<DeraCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Dera<scalar_type, index_type>::~Dera() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Dera<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<DeraSignalOutputs::ir>())
        {
          port.link(&y[Y_IR], &indices[Y_IR]);
        }
        if (auto port = ports_.out.template get<DeraSignalOutputs::ii>())
        {
          port.link(&y[Y_II], &indices[Y_II]);
        }
        if (auto port = ports_.out.template get<DeraSignalOutputs::pbranch>())
        {
          port.link(&y[PBR], &indices[PBR]);
        }
        if (auto port = ports_.out.template get<DeraSignalOutputs::qbranch>())
        {
          port.link(&y[QBR], &indices[QBR]);
        }
        return 0;
      }

      /**
       * @brief Validate the DERA configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Dera<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Dera");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(!FtripFlag_, "FtripFlag must be 0; the timed frequency trip is not modeled");
        checks.check(Vrfrac_ == ONE<RealT>, "Vrfrac must be 1; permanent voltage cut-out is not modeled");
        checks.check(dbd1_ <= ZERO<RealT>, "dbd1 must not be positive");
        checks.check(fdbd1_ <= ZERO<RealT>, "fdbd1 must not be positive");
        checks.check(femin_ < ZERO<RealT> && femax_ > ZERO<RealT>, "femin must be negative and femax positive");
        checks.check(Pmin_ < Pmax_, "Pmin must be less than Pmax");
        checks.check(dPmin_ < ZERO<RealT> && dPmax_ > ZERO<RealT>, "dPmin must be negative and dPmax positive");
        checks.check(Imax_ > ZERO<RealT>, "Imax must be positive");
        checks.check(Vl0_ < Vl1_ && Vl1_ < Vh1_ && Vh1_ < Vh0_, "Vl0, Vl1, Vh1 and Vh0 must be increasing");
        checks.check(rrpwr_ > ZERO<RealT>, "rrpwr must be positive");
        checks.check(Iql1_ < ZERO<RealT> && Iqh1_ > ZERO<RealT>, "Iql1 must be negative and Iqh1 positive");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Dera<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Dera: cannot initialize with invalid configuration\n";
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

        const ScalarT ec = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);
        const ScalarT pbr{pbranch_};
        const ScalarT qbr{qbranch_};
        const ScalarT freq{freq_};
        const ScalarT freqref{freqref_};
        const ScalarT pref{this->toComponentBase(pref_)};
        const ScalarT qref{this->toComponentBase(qref_)};
        const ScalarT pfaref{pfaref_};

        const ScalarT ftrip = Math::linseg(ec, Vl0_, Vl1_, ONE<RealT>) * (ONE<RealT> - Math::linseg(ec, Vh1_, Vh0_, ONE<RealT>));
        const ScalarT mult  = ONE<RealT> + trip_on_ * (ftrip - ONE<RealT>);
        W0_                 = TWO<RealT> * std::numbers::pi_v<RealT> * static_cast<RealT>(freq_system_base_);
        const ScalarT ipt   = this->toComponentBase(pbr / ec);
        const ScalarT iqt   = this->toComponentBase(qbr / ec);
        const ScalarT ipcmd = ipt / mult;
        const ScalarT vdiv  = Math::max(ec, Vdmin_);
        const ScalarT pord  = vdiv * ipcmd;
        const ScalarT pdrp  = droop(Math::deadband2(W0_ * (freqref - freq), W0_ * fdbd1_, W0_ * fdbd2_), Ddn_, Dup_) / W0_;
        const ScalarT epl   = Math::clamp(pref - pord + pdrp, femin_, femax_);

        y[VMEAS] = ec;
        y[PMEAS] = pord;
        y[QV]    = (pf_on_ * pord * std::tan(pfaref) + (ONE<RealT> - pf_on_) * qref) / vdiv;
        y[IQ]    = iqt;
        y[MULT]  = mult;
        y[FMEAS] = freq;
        y[XPI]   = pord;
        y[DPORD] = pord;
        y[PORD]  = pord;
        y[IP]    = ipt;
        y[PPI]   = Math::clamp(Kpg_ * epl + pord, Pmin_, Pmax_);
        y[IPCMD] = ipcmd;
        y[IQCMD] = iqt / mult;
        y[Y_IR]  = ir_;
        y[Y_II]  = ii_;
        y[PBR]   = pbranch_;
        y[QBR]   = qbranch_;

        w[FREQ]    = ScalarT{freq_};
        w[FREQREF] = ScalarT{freqref_};
        w[PREF]    = ScalarT{pref_};
        w[QREF]    = ScalarT{qref_};
        w[PFAREF]  = ScalarT{pfaref_};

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
      int Dera<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VMEAS] = in_service_;
        tag_[PMEAS] = in_service_;
        tag_[QV]    = in_service_;
        tag_[IQ]    = in_service_;
        tag_[MULT]  = in_service_;
        tag_[FMEAS] = in_service_;
        tag_[XPI]   = in_service_;
        tag_[DPORD] = in_service_;
        tag_[PORD]  = in_service_;
        tag_[IP]    = in_service_;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Dera<scalar_type, index_type>::setIndices()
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
      void Dera<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Dera<scalar_type, index_type>::scatter()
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
      int Dera<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Dera<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Dera<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        if (!in_service_)
        {
          return this->evaluateOutOfService(y, f);
        }

        const ScalarT vmeas = y[VMEAS];
        const ScalarT pmeas = y[PMEAS];
        const ScalarT qv    = y[QV];
        const ScalarT iq    = y[IQ];
        const ScalarT mult  = y[MULT];
        const ScalarT fmeas = y[FMEAS];
        const ScalarT xpi   = y[XPI];
        const ScalarT dpord = y[DPORD];
        const ScalarT pord  = y[PORD];
        const ScalarT ip    = y[IP];
        const ScalarT ppi   = y[PPI];
        const ScalarT ipcmd = y[IPCMD];
        const ScalarT iqcmd = y[IQCMD];
        const ScalarT ir    = y[Y_IR];
        const ScalarT ii    = y[Y_II];
        const ScalarT pbr   = y[PBR];
        const ScalarT qbr   = y[QBR];

        const ScalarT vmeas_dot = yp[VMEAS];
        const ScalarT pmeas_dot = yp[PMEAS];
        const ScalarT qv_dot    = yp[QV];
        const ScalarT iq_dot    = yp[IQ];
        const ScalarT mult_dot  = yp[MULT];
        const ScalarT fmeas_dot = yp[FMEAS];
        const ScalarT xpi_dot   = yp[XPI];
        const ScalarT dpord_dot = yp[DPORD];
        const ScalarT pord_dot  = yp[PORD];
        const ScalarT ip_dot    = yp[IP];

        const ScalarT freq    = w[FREQ];
        const ScalarT freqref = w[FREQREF];
        const ScalarT pref    = this->toComponentBase(w[PREF]);
        const ScalarT qref    = this->toComponentBase(w[QREF]);
        const ScalarT pfaref  = w[PFAREF];

        const ScalarT ec = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);
        const ScalarT vr = w[VR];
        const ScalarT vi = w[VI];

        const ScalarT vdiv   = Math::max(vmeas, Vdmin_);
        const ScalarT iqv    = Math::clamp(Kqv_ * Math::deadband2(Vref0_ - vmeas, dbd1_, dbd2_), Iql1_, Iqh1_);
        const ScalarT ftrip  = Math::linseg(vmeas, Vl0_, Vl1_, ONE<RealT>) * (ONE<RealT> - Math::linseg(vmeas, Vh1_, Vh0_, ONE<RealT>));
        const ScalarT pdrp   = droop(Math::deadband2(W0_ * (freqref - fmeas), W0_ * fdbd1_, W0_ * fdbd2_), Ddn_, Dup_) / W0_;
        const ScalarT epl    = Math::clamp(pref - pmeas + pdrp, femin_, femax_);
        const ScalarT ih     = pprio_ * ipcmd + (ONE<RealT> - pprio_) * iqcmd;
        const ScalarT circle = sqrtramp((Imax_ - ih) * (Imax_ + ih));
        const ScalarT ipmax  = pprio_ * Imax_ + (ONE<RealT> - pprio_) * circle;
        const ScalarT iqmax  = (ONE<RealT> - pprio_) * Imax_ + pprio_ * circle;
        const ScalarT ipc    = Math::clamp(ip, -Imax_, Imax_);
        const ScalarT iqc    = Math::clamp(iq, -Imax_, Imax_);
        const ScalarT iptm   = pprio_ * Imax_ + (ONE<RealT> - pprio_) * sqrtramp((Imax_ - iqc) * (Imax_ + iqc));
        const ScalarT iqtm   = (ONE<RealT> - pprio_) * Imax_ + pprio_ * sqrtramp((Imax_ - ipc) * (Imax_ + ipc));
        const ScalarT ipt    = Math::clamp(ip, -iptm, iptm);
        const ScalarT iqt    = Math::clamp(iq, -iqtm, iqtm);

        f[VMEAS] = -vmeas_dot + (ec - vmeas) / Trv_;
        f[PMEAS] = -pmeas_dot + (pord - pmeas) / Tp_;
        f[QV]    = -qv_dot + ((pf_on_ * pmeas * std::tan(pfaref) + (ONE<RealT> - pf_on_) * qref) / vdiv - qv) / Tiq_;
        f[IQ]    = -iq_dot + (mult * iqcmd - iq) / Tg_;
        f[MULT]  = -mult_dot + (ONE<RealT> + trip_on_ * (ftrip - ONE<RealT>) -mult) / Tv_;
        f[FMEAS] = -fmeas_dot + (freq - fmeas) / Trf_;
        f[XPI]   = -xpi_dot + freq_on_ * (ratep_ * (ppi - Math::clamp(xpi, Pmin_, Pmax_)) + intp_ * Math::antiwindup(xpi, epl, Pmin_, Pmax_));
        f[DPORD] = -dpord_dot + Math::clamp((freq_on_ * ppi + (ONE<RealT> - freq_on_) * pref - dpord) / Trl_, dPmin_, dPmax_);
        f[PORD]  = -pord_dot + Math::antiwindup(pord, (dpord - pord) / Tpord_, Pmin_, Pmax_);
        f[IP]    = -ip_dot + rrpwr<ScalarT>(ip, (mult * ipcmd - ip) / Tg_, rrpwr_);
        f[PPI]   = -ppi + Math::clamp(Kpg_ * epl + xpi, Pmin_, Pmax_);
        f[IPCMD] = -ipcmd + Math::clamp(pord / vdiv, -store_on_ * ipmax, ipmax);
        f[IQCMD] = -iqcmd + Math::clamp(qv + iqv, -iqmax, iqmax);
        f[Y_IR]  = -this->toComponentBase(ec * ir) + vr * ipt + vi * iqt;
        f[Y_II]  = -this->toComponentBase(ec * ii) + vi * ipt - vr * iqt;
        f[PBR]   = -pbr + vr * ir + vi * ii;
        f[QBR]   = -qbr + vi * ir - vr * ii;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Dera<scalar_type, index_type>::evaluateCouplingResidual(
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
      void Dera<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Dera");
        in_service_ = initial_values.readBool(InitialValue::in_service).value_or(true);
        const Model::ParameterReader reader(data, "Dera");

        ir_      = in_service_ ? initial_values.requireReal(InitialValue::ir) : ZERO<RealT>;
        ii_      = in_service_ ? initial_values.requireReal(InitialValue::ii) : ZERO<RealT>;
        pbranch_ = initial_values.requireReal(InitialValue::pbranch);
        qbranch_ = initial_values.requireReal(InitialValue::qbranch);
        freq_    = initial_values.readReal(InitialValue::freq).value_or(freq_);
        freqref_ = initial_values.readReal(InitialValue::freqref).value_or(freqref_);
        pref_    = initial_values.readReal(InitialValue::pref).value_or(pref_);
        qref_    = initial_values.readReal(InitialValue::qref).value_or(qref_);
        pfaref_  = initial_values.readReal(InitialValue::pfaref).value_or(pfaref_);

        mva_       = reader.readReal(Params::mva).value_or(mva_);
        PfFlag_    = reader.readBool(Params::PfFlag).value_or(PfFlag_);
        FreqFlag_  = reader.readBool(Params::FreqFlag).value_or(FreqFlag_);
        PQFlag_    = reader.readBool(Params::PQFlag).value_or(PQFlag_);
        TypeFlag_  = reader.readBool(Params::TypeFlag).value_or(TypeFlag_);
        VtripFlag_ = reader.readBool(Params::VtripFlag).value_or(VtripFlag_);
        FtripFlag_ = reader.readBool(Params::FtripFlag).value_or(FtripFlag_);
        Trv_       = reader.readNonNegative(Params::Trv).value_or(Trv_);
        Trf_       = reader.readNonNegative(Params::Trf).value_or(Trf_);
        dbd1_      = reader.readReal(Params::dbd1).value_or(dbd1_);
        dbd2_      = reader.readNonNegative(Params::dbd2).value_or(dbd2_);
        Kqv_       = reader.readNonNegative(Params::Kqv).value_or(Kqv_);
        Vref0_     = reader.readReal(Params::Vref0).value_or(Vref0_);
        Tp_        = reader.readNonNegative(Params::Tp).value_or(Tp_);
        Tiq_       = reader.readNonNegative(Params::Tiq).value_or(Tiq_);
        Ddn_       = reader.readNonNegative(Params::Ddn).value_or(Ddn_);
        Dup_       = reader.readNonNegative(Params::Dup).value_or(Dup_);
        fdbd1_     = reader.readReal(Params::fdbd1).value_or(fdbd1_);
        fdbd2_     = reader.readNonNegative(Params::fdbd2).value_or(fdbd2_);
        femax_     = reader.readReal(Params::femax).value_or(femax_);
        femin_     = reader.readReal(Params::femin).value_or(femin_);
        Pmax_      = reader.readReal(Params::Pmax).value_or(Pmax_);
        Pmin_      = reader.readReal(Params::Pmin).value_or(Pmin_);
        dPmax_     = reader.readReal(Params::dPmax).value_or(dPmax_);
        dPmin_     = reader.readReal(Params::dPmin).value_or(dPmin_);
        Tpord_     = reader.readNonNegative(Params::Tpord).value_or(Tpord_);
        Kpg_       = reader.readNonNegative(Params::Kpg).value_or(Kpg_);
        Kig_       = reader.readNonNegative(Params::Kig).value_or(Kig_);
        Imax_      = reader.readReal(Params::Imax).value_or(Imax_);
        Vl0_       = reader.readNonNegative(Params::Vl0).value_or(Vl0_);
        Vl1_       = reader.readReal(Params::Vl1).value_or(Vl1_);
        Vh0_       = reader.readReal(Params::Vh0).value_or(Vh0_);
        Vh1_       = reader.readReal(Params::Vh1).value_or(Vh1_);
        Vrfrac_    = reader.readReal(Params::Vrfrac).value_or(Vrfrac_);
        Tv_        = reader.readNonNegative(Params::Tv).value_or(Tv_);
        Tg_        = reader.readNonNegative(Params::Tg).value_or(Tg_);
        rrpwr_     = reader.readReal(Params::rrpwr).value_or(rrpwr_);
        Iqh1_      = reader.readReal(Params::Iqh1).value_or(Iqh1_);
        Iql1_      = reader.readReal(Params::Iql1).value_or(Iql1_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Dera<scalar_type, index_type>::initializeMonitor()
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
        monitor_->set(Variable::ip, [this]
                      { return y_.getData()[IP]; });
        monitor_->set(Variable::iq, [this]
                      { return y_.getData()[IQ]; });
        monitor_->set(Variable::mult, [this]
                      { return y_.getData()[MULT]; });
        monitor_->set(Variable::pord, [this]
                      { return y_.getData()[PORD]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Dera<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<DERA_MANIFEST>({&Trv_, &Trf_, &Tp_, &Tiq_, &Tpord_, &Tv_, &Tg_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        if (PfFlag_)
        {
          pf_on_ = ONE<RealT>;
        }
        if (FreqFlag_)
        {
          freq_on_ = ONE<RealT>;
        }
        if (PQFlag_)
        {
          pprio_ = ONE<RealT>;
        }
        if (!TypeFlag_)
        {
          store_on_ = ONE<RealT>;
        }
        if (VtripFlag_)
        {
          trip_on_ = ONE<RealT>;
        }
        if (Kpg_ > ZERO<RealT>)
        {
          ratep_ = Kig_ / Kpg_;
        }
        else
        {
          intp_ = Kig_;
        }
        Vdmin_ = static_cast<RealT>(0.01);
        Trl_   = static_cast<RealT>(0.01);
      }

    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
