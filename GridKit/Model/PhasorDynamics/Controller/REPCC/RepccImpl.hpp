/**
 * @file RepccImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the REPCC plant control model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <numbers>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REPCC/Repcc.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REPCC/RepccData.hpp>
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
       * @brief Construct a REPCC plant control from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Repcc<scalar_type, index_type>::Repcc(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<RepccInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<RepccExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<RepccCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Repcc<scalar_type, index_type>::~Repcc() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Repcc<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<RepccSignalOutputs::qext>())
        {
          port.link(&y[QEXT], &indices[QEXT]);
        }
        if (auto port = ports_.out.template get<RepccSignalOutputs::pext>())
        {
          port.link(&y[PEXT], &indices[PEXT]);
        }
        return 0;
      }

      /**
       * @brief Validate the REPCC configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Repcc<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Repcc");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "MVABase must be positive");
        checks.check(RefFlag_ == 0 || RefFlag_ == 1 || RefFlag_ == 2, "RefFlag must be 0, 1 or 2");
        checks.check(MSSFlag_ == 0, "MSSFlag must be 0; shunt switching is not modeled");
        checks.check(Tfrz_ == ZERO<RealT>, "Tfrz must be 0; the release delay is not modeled");
        checks.check(Pefd_Flag_ || (Kig_ == ZERO<RealT> && Kpg_ > ZERO<RealT>), "Pefd_Flag = 0 needs a zero Kig and a positive Kpg");
        checks.check(!Ffwrd_Flag_ || (Pefd_Flag_ && Kig_ > ZERO<RealT>), "Ffwrd_Flag needs Pefd_Flag and a positive Kig");
        checks.check(emin_ < ZERO<RealT> && emax_ > ZERO<RealT>, "emin must be negative and emax positive");
        checks.check(Qvmin_ < Qvmax_, "Qvmin must be less than Qvmax");
        checks.check(fdbd1_ <= ZERO<RealT>, "fdbd1 must not be positive");
        checks.check(femin_ < ZERO<RealT> && femax_ > ZERO<RealT>, "femin must be negative and femax positive");
        checks.check(Pmin_ < Pmax_, "Pmin must be less than Pmax");
        checks.check(Vrefmin_ < Vrefmax_, "Vrefmin must be less than Vrefmax");
        checks.check(Qrefmin_ < Qrefmax_, "Qrefmin must be less than Qrefmax");
        checks.check(PImin_ < PImax_, "PImin must be less than PImax");
        checks.check(dqrefmin_ < ZERO<RealT> && dqrefmax_ > ZERO<RealT>, "dqrefmin must be negative and dqrefmax positive");
        checks.check(qvrmin_ < ZERO<RealT> && qvrmax_ > ZERO<RealT>, "qvrmin must be negative and qvrmax positive");
        checks.check(dprmin_ < ZERO<RealT> && dprmax_ > ZERO<RealT>, "dprmin must be negative and dprmax positive");
        checks.check(Prmin_ < ZERO<RealT> && Prmax_ > ZERO<RealT>, "Prmin must be negative and Prmax positive");
        checks.check(frmin_ < ZERO<RealT> && frmax_ > ZERO<RealT>, "frmin must be negative and frmax positive");
        checks.check(dfmin_ < ZERO<RealT> && dfmax_ > ZERO<RealT>, "dfmin must be negative and dfmax positive");
        checks.check(std::abs(pfmax_) > ZERO<RealT> && std::abs(pfmax_) <= ONE<RealT> && std::abs(pfmin_) > ZERO<RealT> && std::abs(pfmin_) <= ONE<RealT> && rmin_ < rmax_, "pfmax and pfmin must be nonzero with a magnitude of at most 1, and not both 1");
        checks.check(ports_.in.template get<RepccSignalInputs::ir>().connected(), "ir input signal must be assigned");
        checks.check(ports_.in.template get<RepccSignalInputs::ii>().connected(), "ii input signal must be assigned");
        checks.check(ports_.in.template get<RepccSignalInputs::p>().connected(), "p input signal must be assigned");
        checks.check(ports_.in.template get<RepccSignalInputs::q>().connected(), "q input signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Repcc<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Repcc: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto*       y   = y_.getData();
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();

        const ScalarT vtr = w[VR];
        const ScalarT vti = w[VI];
        const ScalarT ec  = std::sqrt(vtr * vtr + vti * vti);
        const ScalarT qext{qext_};
        const ScalarT pext{pext_};
        const ScalarT ir{this->toComponentBase(ir_)};
        const ScalarT ii{this->toComponentBase(ii_)};
        const ScalarT pmw{this->toComponentBase(p_)};
        const ScalarT qmv{this->toComponentBase(q_)};
        const ScalarT freq{freq_};
        const ScalarT vaux{vaux_};
        const ScalarT qaux{this->toComponentBase(qaux_)};
        const ScalarT vref{vref_};
        const ScalarT qref{this->toComponentBase(qref_)};
        const ScalarT qpratio{qpratio_};
        const ScalarT pref{this->toComponentBase(pref_)};

        const ScalarT vci   = vti - Rc_ * ii - Xc_ * ir;
        const ScalarT vcr   = vtr - Rc_ * ir + Xc_ * ii;
        const ScalarT vldc  = std::sqrt(vcr * vcr + vci * vci);
        const ScalarT qcomp = Kc_ * qmv;
        const ScalarT qset  = Math::clamp(qref, Qrefmin_, Qrefmax_);
        W0_                 = TWO<RealT> * std::numbers::pi_v<RealT> * static_cast<RealT>(freq_system_base_);
        const ScalarT qrl   = this->toComponentBase(qext);
        const ScalarT plag  = this->toComponentBase(pext);

        ScalarT xpiq = Math::clamp(qrl, Qvmin_, Qvmax_);
        if (QVFlag_)
        {
          xpiq = qrl;
        }

        const ScalarT vctrl = comp_on_ * vldc + (ONE<RealT> - comp_on_) * (ec + qcomp);
        const ScalarT erq   = v_on_ * (Math::clamp(vref, Vrefmin_, Vrefmax_) + vaux - vctrl) + q_on_ * (qset + qaux - qmv) + pf_on_ * (Math::clamp(qpratio, rmin_, rmax_) * std::abs(pmw) - qmv);
        const ScalarT eql   = qv_on_ * Math::clamp(Math::deadband2(erq, -dbd_, dbd_), emin_, emax_);
        const ScalarT qpi   = Math::clamp(Kp_ * eql + xpiq, Qvmin_, Qvmax_);

        ScalarT psum = pmw;
        ScalarT xpip = Math::clamp(pmw, Lmin_, Lmax_);
        if (Freqflag_)
        {
          ScalarT output = plag;
          if (Ffwrd_Flag_)
          {
            output = plag - psum;
          }
          xpip = output;
          if (!Pefd_Flag_)
          {
            const ScalarT error = xpip / Kpg_;
            psum                = error;
            xpip                = ZERO<RealT>;
          }
        }

        const ScalarT epl = freq_on_ * Math::clamp(psum - pe_on_ * pmw, femin_, femax_);

        y[VMEAS] = vldc;
        y[QMEAS] = qmv;
        y[XPIQ]  = xpiq;
        y[XQLAG] = qpi;
        y[PMEAS] = pmw;
        y[XPIP]  = xpip;
        y[PLAG]  = plag;
        y[QCOMP] = qcomp;
        y[VREG]  = ec;
        y[FMEAS] = freq;
        y[PSET]  = pref;
        y[QSET]  = qset;
        y[QRL]   = qrl;
        y[QPI]   = qpi;
        y[PPI]   = Math::clamp(Kpg_ * epl + xpip, Lmin_, Lmax_);
        y[QEXT]  = qext_;
        y[PEXT]  = pext_;

        w[IR]      = ScalarT{ir_};
        w[II]      = ScalarT{ii_};
        w[PMW]     = ScalarT{p_};
        w[QMV]     = ScalarT{q_};
        w[FREQ]    = ScalarT{freq_};
        w[VAUX]    = ScalarT{vaux_};
        w[QAUX]    = ScalarT{qaux_};
        w[PAUX]    = ScalarT{paux_};
        w[VREF]    = ScalarT{vref_};
        w[QREF]    = ScalarT{qref_};
        w[QPRATIO] = ScalarT{qpratio_};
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
      int Repcc<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VMEAS] = true;
        tag_[QMEAS] = true;
        tag_[XPIQ]  = true;
        tag_[XQLAG] = true;
        tag_[PMEAS] = true;
        tag_[XPIP]  = true;
        tag_[PLAG]  = true;
        tag_[QCOMP] = true;
        tag_[VREG]  = true;
        tag_[FMEAS] = true;
        tag_[PSET]  = true;
        tag_[QSET]  = true;
        tag_[QRL]   = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Repcc<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VR]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Repcc<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Repcc<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Repcc<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Repcc<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT vmeas = y[VMEAS];
        const ScalarT qmeas = y[QMEAS];
        const ScalarT xpiq  = y[XPIQ];
        const ScalarT xqlag = y[XQLAG];
        const ScalarT pmeas = y[PMEAS];
        const ScalarT xpip  = y[XPIP];
        const ScalarT plag  = y[PLAG];
        const ScalarT qcomp = y[QCOMP];
        const ScalarT vreg  = y[VREG];
        const ScalarT fmeas = y[FMEAS];
        const ScalarT pset  = y[PSET];
        const ScalarT qset  = y[QSET];
        const ScalarT qrl   = y[QRL];
        const ScalarT qpi   = y[QPI];
        const ScalarT ppi   = y[PPI];
        const ScalarT qext  = y[QEXT];
        const ScalarT pext  = y[PEXT];

        const ScalarT vmeas_dot = yp[VMEAS];
        const ScalarT qmeas_dot = yp[QMEAS];
        const ScalarT xpiq_dot  = yp[XPIQ];
        const ScalarT xqlag_dot = yp[XQLAG];
        const ScalarT pmeas_dot = yp[PMEAS];
        const ScalarT xpip_dot  = yp[XPIP];
        const ScalarT plag_dot  = yp[PLAG];
        const ScalarT qcomp_dot = yp[QCOMP];
        const ScalarT vreg_dot  = yp[VREG];
        const ScalarT fmeas_dot = yp[FMEAS];
        const ScalarT pset_dot  = yp[PSET];
        const ScalarT qset_dot  = yp[QSET];
        const ScalarT qrl_dot   = yp[QRL];

        const ScalarT ir      = this->toComponentBase(w[IR]);
        const ScalarT ii      = this->toComponentBase(w[II]);
        const ScalarT pmw     = this->toComponentBase(w[PMW]);
        const ScalarT qmv     = this->toComponentBase(w[QMV]);
        const ScalarT freq    = w[FREQ];
        const ScalarT vaux    = w[VAUX];
        const ScalarT qaux    = this->toComponentBase(w[QAUX]);
        const ScalarT paux    = this->toComponentBase(w[PAUX]);
        const ScalarT vref    = w[VREF];
        const ScalarT qref    = this->toComponentBase(w[QREF]);
        const ScalarT qpratio = w[QPRATIO];
        const ScalarT pref    = this->toComponentBase(w[PREF]);
        const ScalarT freqref = w[FREQREF];

        const ScalarT ec  = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);
        const ScalarT vtr = w[VR];
        const ScalarT vti = w[VI];

        const ScalarT vcr   = vtr - Rc_ * ir + Xc_ * ii;
        const ScalarT vci   = vti - Rc_ * ii - Xc_ * ir;
        const ScalarT vldc  = std::sqrt(vcr * vcr + vci * vci);
        const ScalarT sfrz  = Math::above(vreg, Vfrz_);
        const ScalarT vctrl = comp_on_ * vmeas + (ONE<RealT> - comp_on_) * (vreg + qcomp);
        const ScalarT erq   = v_on_ * (Math::clamp(vref, Vrefmin_, Vrefmax_) + vaux - vctrl) + q_on_ * (qset + qaux - qmeas) + pf_on_ * (Math::clamp(qpratio, rmin_, rmax_) * std::abs(pmeas) - qmeas);
        const ScalarT eql   = qv_on_ * Math::clamp(Math::deadband2(erq, -dbd_, dbd_), emin_, emax_);
        const ScalarT qll   = Math::leadlag(qpi, xqlag, Tft_, Tfv_);
        const ScalarT ef    = Math::above(vreg, Vfreq_) * Math::clamp(Math::deadband2(W0_ * (freqref - fmeas), W0_ * fdbd1_, W0_ * fdbd2_), W0_ * dfmin_, W0_ * dfmax_);
        const ScalarT psum  = pset + paux + droop(ef, Ddn_, Dup_) / W0_;
        const ScalarT epl   = freq_on_ * Math::clamp(psum - pe_on_ * pmeas, femin_, femax_);
        const ScalarT pcmd  = ppi + ff_on_ * (Math::clamp(ppi + psum, Pmin_, Pmax_) - ppi);

        f[VMEAS] = -vmeas_dot + (vldc - vmeas) / Tfltr_;
        f[QMEAS] = -qmeas_dot + (qmv - qmeas) / Tfltr_;
        f[XPIQ]  = -xpiq_dot + sfrz * (rateq_ * (qpi - Math::clamp(xpiq, Qvmin_, Qvmax_)) + intq_ * Math::antiwindup(xpiq, eql, Qvmin_, Qvmax_));
        f[XQLAG] = -xqlag_dot + sfrz * (qpi - xqlag) / Tfv_;
        f[PMEAS] = -pmeas_dot + (pmw - pmeas) / Tp_;
        f[XPIP]  = -xpip_dot + sfrz * (ratep_ * (ppi - Math::clamp(xpip, Lmin_, Lmax_)) + intp_ * Math::antiwindup(xpip, epl, Lmin_, Lmax_));
        f[PLAG]  = -plag_dot + freq_on_ * sfrz * Math::clamp((pcmd - plag) / Tlag_, Prmin_, Prmax_);
        f[QCOMP] = -qcomp_dot + (Kc_ * qmv - qcomp) / Tc_;
        f[VREG]  = -vreg_dot + (ec - vreg) / Tfltr_;
        f[FMEAS] = -fmeas_dot + Math::clamp(W0_ * (freq - fmeas) / Tfrq_, W0_ * frmin_, W0_ * frmax_) / W0_;
        f[PSET]  = -pset_dot + Math::clamp((pref - pset) / Trl_, dprmin_, dprmax_);
        f[QSET]  = -qset_dot + Math::clamp((Math::clamp(qref, Qrefmin_, Qrefmax_) - qset) / Trl_, dqrefmin_, dqrefmax_);
        f[QRL]   = -qrl_dot + qv_on_ * Math::clamp((qll - qrl) / Trl_, qvrmin_, qvrmax_);
        f[QPI]   = -qpi + Math::clamp(Kp_ * eql + xpiq, Qvmin_, Qvmax_);
        f[PPI]   = -ppi + Math::clamp(Kpg_ * epl + xpip, Lmin_, Lmax_);
        f[QEXT]  = -this->toComponentBase(qext) + qrl;
        f[PEXT]  = -this->toComponentBase(pext) + plag;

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
      void Repcc<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Repcc");
        const Model::ParameterReader    reader(data, "Repcc");

        qext_    = initial_values.requireReal(InitialValue::qext);
        pext_    = initial_values.requireReal(InitialValue::pext);
        ir_      = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_      = initial_values.readReal(InitialValue::ii).value_or(ii_);
        p_       = initial_values.readReal(InitialValue::p).value_or(p_);
        q_       = initial_values.readReal(InitialValue::q).value_or(q_);
        freq_    = initial_values.readReal(InitialValue::freq).value_or(freq_);
        vaux_    = initial_values.readReal(InitialValue::vaux).value_or(vaux_);
        qaux_    = initial_values.readReal(InitialValue::qaux).value_or(qaux_);
        paux_    = initial_values.readReal(InitialValue::paux).value_or(paux_);
        vref_    = initial_values.readReal(InitialValue::vref).value_or(vref_);
        qref_    = initial_values.readReal(InitialValue::qref).value_or(qref_);
        qpratio_ = initial_values.readReal(InitialValue::qpratio).value_or(qpratio_);
        pref_    = initial_values.readReal(InitialValue::pref).value_or(pref_);
        freqref_ = initial_values.readReal(InitialValue::freqref).value_or(freqref_);

        Pefd_Flag_  = reader.readBool(Params::Pefd_Flag).value_or(Pefd_Flag_);
        Ffwrd_Flag_ = reader.readBool(Params::Ffwrd_Flag).value_or(Ffwrd_Flag_);
        RefFlag_    = reader.readInteger(Params::RefFlag).value_or(RefFlag_);
        VcompFlag_  = reader.readBool(Params::VcompFlag).value_or(VcompFlag_);
        Freqflag_   = reader.readBool(Params::Freqflag).value_or(Freqflag_);
        Tfltr_      = reader.readNonNegative(Params::Tfltr).value_or(Tfltr_);
        Kp_         = reader.readNonNegative(Params::Kp).value_or(Kp_);
        Ki_         = reader.readNonNegative(Params::Ki).value_or(Ki_);
        Tft_        = reader.readNonNegative(Params::Tft).value_or(Tft_);
        Tfv_        = reader.readNonNegative(Params::Tfv).value_or(Tfv_);
        Vfrz_       = reader.readNonNegative(Params::Vfrz).value_or(Vfrz_);
        Rc_         = reader.readReal(Params::Rc).value_or(Rc_);
        Xc_         = reader.readReal(Params::Xc).value_or(Xc_);
        Kc_         = reader.readReal(Params::Kc).value_or(Kc_);
        emax_       = reader.readReal(Params::emax).value_or(emax_);
        emin_       = reader.readReal(Params::emin).value_or(emin_);
        dbd_        = reader.readNonNegative(Params::dbd).value_or(dbd_);
        Qvmax_      = reader.readReal(Params::Qvmax).value_or(Qvmax_);
        Qvmin_      = reader.readReal(Params::Qvmin).value_or(Qvmin_);
        Kpg_        = reader.readNonNegative(Params::Kpg).value_or(Kpg_);
        Kig_        = reader.readNonNegative(Params::Kig).value_or(Kig_);
        Tp_         = reader.readNonNegative(Params::Tp).value_or(Tp_);
        fdbd1_      = reader.readReal(Params::fdbd1).value_or(fdbd1_);
        fdbd2_      = reader.readNonNegative(Params::fdbd2).value_or(fdbd2_);
        femax_      = reader.readReal(Params::femax).value_or(femax_);
        femin_      = reader.readReal(Params::femin).value_or(femin_);
        Pmax_       = reader.readReal(Params::Pmax).value_or(Pmax_);
        Pmin_       = reader.readReal(Params::Pmin).value_or(Pmin_);
        Tlag_       = reader.readNonNegative(Params::Tlag).value_or(Tlag_);
        Ddn_        = reader.readNonNegative(Params::Ddn).value_or(Ddn_);
        Dup_        = reader.readNonNegative(Params::Dup).value_or(Dup_);
        MVABase_    = reader.readReal(Params::MVABase).value_or(MVABase_);
        Vrefmax_    = reader.readReal(Params::Vrefmax).value_or(Vrefmax_);
        Vrefmin_    = reader.readReal(Params::Vrefmin).value_or(Vrefmin_);
        Qrefmax_    = reader.readReal(Params::Qrefmax).value_or(Qrefmax_);
        Qrefmin_    = reader.readReal(Params::Qrefmin).value_or(Qrefmin_);
        dqrefmax_   = reader.readReal(Params::dqrefmax).value_or(dqrefmax_);
        dqrefmin_   = reader.readReal(Params::dqrefmin).value_or(dqrefmin_);
        qvrmax_     = reader.readReal(Params::qvrmax).value_or(qvrmax_);
        qvrmin_     = reader.readReal(Params::qvrmin).value_or(qvrmin_);
        dprmax_     = reader.readReal(Params::dprmax).value_or(dprmax_);
        dprmin_     = reader.readReal(Params::dprmin).value_or(dprmin_);
        pfmax_      = reader.readReal(Params::pfmax).value_or(pfmax_);
        pfmin_      = reader.readReal(Params::pfmin).value_or(pfmin_);
        Prmax_      = reader.readReal(Params::Prmax).value_or(Prmax_);
        Prmin_      = reader.readReal(Params::Prmin).value_or(Prmin_);
        PImax_      = reader.readReal(Params::PImax).value_or(PImax_);
        PImin_      = reader.readReal(Params::PImin).value_or(PImin_);
        Tc_         = reader.readNonNegative(Params::Tc).value_or(Tc_);
        Tfrz_       = reader.readReal(Params::Tfrz).value_or(Tfrz_);
        Tfrq_       = reader.readNonNegative(Params::Tfrq).value_or(Tfrq_);
        dfmax_      = reader.readReal(Params::dfmax).value_or(dfmax_);
        dfmin_      = reader.readReal(Params::dfmin).value_or(dfmin_);
        MSSFlag_    = reader.readInteger(Params::MSSFlag).value_or(MSSFlag_);
        QVFlag_     = reader.readBool(Params::QVFlag).value_or(QVFlag_);
        Vfreq_      = reader.readNonNegative(Params::Vfreq).value_or(Vfreq_);
        frmax_      = reader.readReal(Params::frmax).value_or(frmax_);
        frmin_      = reader.readReal(Params::frmin).value_or(frmin_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Repcc<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::qext, [this]
                      { return y_.getData()[QEXT]; });
        monitor_->set(Variable::pext, [this]
                      { return y_.getData()[PEXT]; });
        monitor_->set(Variable::vmeas, [this]
                      { return y_.getData()[VMEAS]; });
        monitor_->set(Variable::vreg, [this]
                      { return y_.getData()[VREG]; });
        monitor_->set(Variable::qmeas, [this]
                      { return y_.getData()[QMEAS]; });
        monitor_->set(Variable::pmeas, [this]
                      { return y_.getData()[PMEAS]; });
        monitor_->set(Variable::fmeas, [this]
                      { return y_.getData()[FMEAS]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Repcc<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<REPCC_MANIFEST>({&Tfltr_, &Tfv_, &Tp_, &Tlag_, &Tc_, &Tfrq_});

        this->setComponentBase(MVABase_ * static_cast<RealT>(1.0e6));

        if (RefFlag_ == 1)
        {
          v_on_ = ONE<RealT>;
        }
        if (RefFlag_ == 0)
        {
          q_on_ = ONE<RealT>;
        }
        if (RefFlag_ == 2)
        {
          pf_on_ = ONE<RealT>;
        }
        if (VcompFlag_)
        {
          comp_on_ = ONE<RealT>;
        }
        if (Freqflag_)
        {
          freq_on_ = ONE<RealT>;
        }
        if (QVFlag_)
        {
          qv_on_ = ONE<RealT>;
        }
        if (Pefd_Flag_)
        {
          pe_on_ = ONE<RealT>;
        }
        if (Ffwrd_Flag_)
        {
          ff_on_ = ONE<RealT>;
        }
        Trl_ = static_cast<RealT>(0.01);
        if (pfmax_ != ZERO<RealT>)
        {
          rmax_ = std::sqrt(std::max(ONE<RealT> - pfmax_ * pfmax_, ZERO<RealT>)) / std::abs(pfmax_);
        }
        if (pfmin_ != ZERO<RealT>)
        {
          rmin_ = -std::sqrt(std::max(ONE<RealT> - pfmin_ * pfmin_, ZERO<RealT>)) / std::abs(pfmin_);
        }
        Lmax_ = Pmax_;
        Lmin_ = Pmin_;
        if (Ffwrd_Flag_)
        {
          Lmax_ = PImax_;
          Lmin_ = PImin_;
        }
        if (Kp_ > ZERO<RealT>)
        {
          rateq_ = Ki_ / Kp_;
        }
        else
        {
          intq_ = Ki_;
        }
        if (Kpg_ > ZERO<RealT>)
        {
          ratep_ = Kig_ / Kpg_;
        }
        else
        {
          intp_ = Kig_;
        }
      }

    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
