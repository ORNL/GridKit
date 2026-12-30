/**
 * @file RepceImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the REPCE controller model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <numeric>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REPCE/Repce.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REPCE/RepceData.hpp>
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
       * @brief Construct a REPCE controller from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Repce<scalar_type, index_type>::Repce(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<RepceInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<RepceExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<RepceCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Repce<scalar_type, index_type>::~Repce() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Repce<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y         = y_.getData();
        auto* y_indices = y_indices_.getData();

        if (auto port = ports_.out.template get<RepceSignalOutputs::qo1>())
        {
          port.link(&y[QO1], &y_indices[QO1]);
        }
        if (auto port = ports_.out.template get<RepceSignalOutputs::qo2>())
        {
          port.link(&y[QO2], &y_indices[QO2]);
        }
        if (auto port = ports_.out.template get<RepceSignalOutputs::qo3>())
        {
          port.link(&y[QO3], &y_indices[QO3]);
        }
        if (auto port = ports_.out.template get<RepceSignalOutputs::qo4>())
        {
          port.link(&y[QO4], &y_indices[QO4]);
        }
        if (auto port = ports_.out.template get<RepceSignalOutputs::qo5>())
        {
          port.link(&y[QO5], &y_indices[QO5]);
        }
        if (auto port = ports_.out.template get<RepceSignalOutputs::qo6>())
        {
          port.link(&y[QO6], &y_indices[QO6]);
        }
        if (auto port = ports_.out.template get<RepceSignalOutputs::po1>())
        {
          port.link(&y[PO1], &y_indices[PO1]);
        }
        if (auto port = ports_.out.template get<RepceSignalOutputs::po2>())
        {
          port.link(&y[PO2], &y_indices[PO2]);
        }
        if (auto port = ports_.out.template get<RepceSignalOutputs::po3>())
        {
          port.link(&y[PO3], &y_indices[PO3]);
        }
        if (auto port = ports_.out.template get<RepceSignalOutputs::po4>())
        {
          port.link(&y[PO4], &y_indices[PO4]);
        }
        if (auto port = ports_.out.template get<RepceSignalOutputs::po5>())
        {
          port.link(&y[PO5], &y_indices[PO5]);
        }
        if (auto port = ports_.out.template get<RepceSignalOutputs::po6>())
        {
          port.link(&y[PO6], &y_indices[PO6]);
        }
        return 0;
      }

      /**
       * @brief Validate the REPCE configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Repce<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Repce");

        bus_ports_.verify(checks, this->parent_);

        checks.check(MVABase_ > ZERO<RealT>, "MVABase must be positive");
        checks.check(RefFlag_ == 0 || RefFlag_ == 1 || RefFlag_ == 2 || RefFlag_ == 3 || RefFlag_ == 4, "RefFlag must be 0, 1, 2, 3 or 4");
        checks.check(MSSFlag_ == 0, "MSSFlag must be 0; shunt switching is not modeled");
        checks.check(Tfrz_ == ZERO<RealT>, "Tfrz must be 0; the release delay is not modeled");
        checks.check(Pefd_Flag_ || (Kig_ == ZERO<RealT> && Kpg_ > ZERO<RealT> && !Pfdbk_Flag_), "Pefd_Flag = 0 needs a zero Kig, a positive Kpg and Pfdbk_Flag = 0");
        checks.check(!Ffwrd_Flag_ || (Pefd_Flag_ && Kig_ > ZERO<RealT>), "Ffwrd_Flag needs Pefd_Flag and a positive Kig");
        checks.check(!Qffwrd_flag_ || (!QVCntrlMode_ && RefFlag_ != 1 && Kiq_ > ZERO<RealT>), "Qffwrd_flag needs QVCntrlMode = 0, a positive Kiq and RefFlag other than 1");
        checks.check(!QVCntrlMode_ || Ki_ > ZERO<RealT>, "QVCntrlMode = 1 needs a positive integral gain of the reactive loop");
        checks.check(Rloss_ + Xloss_ == ZERO<RealT> || (!QVCntrlMode_ && RefFlag_ != 1 && Kiq_ > ZERO<RealT> && Kig_ > ZERO<RealT>), "Rloss and Xloss need QVCntrlMode = 0, positive Kiq and Kig and RefFlag other than 1");
        checks.check(Qemin_ < ZERO<RealT> && Qemax_ > ZERO<RealT>, "Qemin must be negative and Qemax positive");
        checks.check(Vemin_ < ZERO<RealT> && Vemax_ > ZERO<RealT>, "Vemin must be negative and Vemax positive");
        checks.check(Eqvmin_ < ZERO<RealT> && Eqvmax_ > ZERO<RealT>, "Eqvmin must be negative and Eqvmax positive");
        checks.check(femin_ < ZERO<RealT> && femax_ > ZERO<RealT>, "femin must be negative and femax positive");
        checks.check(dbd1q_ <= ZERO<RealT> && dbd1v_ <= ZERO<RealT> && fdbd1_ <= ZERO<RealT> && fdbd3_ <= ZERO<RealT>, "dbd1q, dbd1v, fdbd1 and fdbd3 must not be positive");
        checks.check(Vfrz_ < Vfrzhigh_, "Vfrz must be less than Vfrzhigh");
        checks.check(Qminpom_ < Qmaxpom_, "Qminpom must be less than Qmaxpom");
        checks.check(Qimin_ < Qimax_, "Qimin must be less than Qimax");
        checks.check(Qmin_ < Qmax_, "Qmin must be less than Qmax");
        checks.check(Vmin_ < Vmax_, "Vmin must be less than Vmax");
        checks.check(Pmin_ < Pmax_, "Pmin must be less than Pmax");
        checks.check(PImin_ < PImax_, "PImin must be less than PImax");
        checks.check(Vrefmin_ < Vrefmax_, "Vrefmin must be less than Vrefmax");
        checks.check(Qrefmin_ < Qrefmax_, "Qrefmin must be less than Qrefmax");
        checks.check(Prefmin_ < Prefmax_, "Prefmin must be less than Prefmax");
        checks.check(dqrefmin_ < ZERO<RealT> && dqrefmax_ > ZERO<RealT>, "dqrefmin must be negative and dqrefmax positive");
        checks.check(Qrmin_ < ZERO<RealT> && Qrmax_ > ZERO<RealT>, "Qrmin must be negative and Qrmax positive");
        checks.check(Vrmin_ < ZERO<RealT> && Vrmax_ > ZERO<RealT>, "Vrmin must be negative and Vrmax positive");
        checks.check(dprmin_ < ZERO<RealT> && dprmax_ > ZERO<RealT>, "dprmin must be negative and dprmax positive");
        checks.check(Prmin_ < ZERO<RealT> && Prmax_ > ZERO<RealT>, "Prmin must be negative and Prmax positive");
        checks.check(frmin_ < ZERO<RealT> && frmax_ > ZERO<RealT>, "frmin must be negative and frmax positive");
        checks.check(dfmin_ < ZERO<RealT> && dfmax_ > ZERO<RealT>, "dfmin must be negative and dfmax positive");
        checks.check(dfmin1_ < ZERO<RealT> && dfmax1_ > ZERO<RealT>, "dfmin1 must be negative and dfmax1 positive");
        checks.check(std::abs(pfmax_) > ZERO<RealT> && std::abs(pfmax_) <= ONE<RealT> && std::abs(pfmin_) > ZERO<RealT> && std::abs(pfmin_) <= ONE<RealT> && rmin_ < rmax_, "pfmax and pfmin must be nonzero with a magnitude of at most 1, and not both 1");
        for (size_t k = 0; k < DEVICES; ++k)
        {
          checks.check(MVABasek_[k] > ZERO<RealT> || (Kwk_[k] == ZERO<RealT> && Kzk_[k] == ZERO<RealT>), "a device with a weight needs a positive MVABase");
          checks.check(Qmink_[k] <= Qmaxk_[k] && Pmink_[k] <= Pmaxk_[k], "the minimum limits of a device must not exceed the maximum limits");
        }
        checks.check(QVCntrlMode_ || std::accumulate(Kwk_.begin(), Kwk_.end(), ZERO<RealT>) > ZERO<RealT>, "QVCntrlMode = 0 needs a positive Kw");
        checks.check(std::accumulate(Kzk_.begin(), Kzk_.end(), ZERO<RealT>) > ZERO<RealT>, "a positive Kz is required");
        checks.check(ports_.in.template get<RepceSignalInputs::ir>().connected(), "ir signal is required");
        checks.check(ports_.in.template get<RepceSignalInputs::ii>().connected(), "ii signal is required");
        checks.check(ports_.in.template get<RepceSignalInputs::p>().connected(), "p signal is required");
        checks.check(ports_.in.template get<RepceSignalInputs::q>().connected(), "q signal is required");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Repce<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Repce: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();

        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();

        w[IR]      = ScalarT{ir_};
        w[II]      = ScalarT{ii_};
        w[P]       = ScalarT{p_};
        w[Q]       = ScalarT{q_};
        w[FREQ]    = ScalarT{freq_};
        w[VAUX]    = ScalarT{vaux_};
        w[QAUX]    = ScalarT{qaux_};
        w[PAUX]    = ScalarT{paux_};
        w[VREF]    = ScalarT{vref_};
        w[QREF]    = ScalarT{qref_};
        w[QPRATIO] = ScalarT{qpratio_};
        w[PREF]    = ScalarT{pref_};
        w[FREQREF] = ScalarT{freqref_};
        for (size_t k = 0; k < DEVICES; ++k)
        {
          w[QREF1 + k] = ScalarT{qrefk_[k]};
          w[PREF1 + k] = ScalarT{prefk_[k]};
        }
        w_.setDataUpdated();

        W0_ = TWO<RealT> * std::numbers::pi_v<RealT> * freq_system_base_;

        const RealT p_start = std::abs(this->toComponentBase(p_));

        Lpommin_ = Qminpom_;
        Lpommax_ = Qmaxpom_;
        if (PFlimFlag_)
        {
          Lpommin_ = p_start * rmin_;
          Lpommax_ = p_start * rmax_;
        }

        Cq_ = this->toSystemBase(ONE<RealT>);
        if (QVCntrlMode_)
        {
          Cq_ = ONE<RealT>;
        }

        for (size_t k = 0; k < DEVICES; ++k)
        {
          const RealT share = this->toSystemBase(MVABasek_[k] / MVABase_);
          Qlo_[k]           = share * Qmink_[k];
          Qhi_[k]           = share * Qmaxk_[k];
          Plo_[k]           = share * Pmink_[k];
          Phi_[k]           = share * Pmaxk_[k];
          if (QVCntrlMode_)
          {
            Qlo_[k] = -UNLIMITED;
            Qhi_[k] = UNLIMITED;
          }
        }

        Qref0_ = std::accumulate(qok_.begin(), qok_.end(), ZERO<RealT>);
        Pref0_ = std::accumulate(pok_.begin(), pok_.end(), ZERO<RealT>);
        if (QVCntrlMode_)
        {
          Qref0_ /= std::accumulate(Wq_.begin(), Wq_.end(), ZERO<RealT>);
        }

        const ScalarT vr = w[VR];
        const ScalarT vi = w[VI];
        const ScalarT ir = this->toComponentBase(w[IR]);
        const ScalarT ii = this->toComponentBase(w[II]);

        const ScalarT vmeas = compensatedVoltage(vr, vi, ir, ii);
        const ScalarT vreg  = magnitude(vr, vi);
        const ScalarT pmeas = this->toComponentBase(w[P]);
        const ScalarT qmeas = this->toComponentBase(w[Q]);
        const ScalarT qcomp = Kc_ * qmeas;
        const ScalarT fmeas = w[FREQ];
        const ScalarT prl   = this->toComponentBase(w[PREF]);
        const ScalarT qrl   = Math::clamp(this->toComponentBase(w[QREF]), Qrefmin_, Qrefmax_);
        const ScalarT live  = Math::above(vreg, Vfreq_);
        const ScalarT df    = w[FREQREF] - fmeas;
        const ScalarT ppfr  = primaryResponse(live, df);
        const ScalarT psfr  = secondaryResponse(live, df);

        const ScalarT vsp   = voltageSetpoint(w[VREF], w[VAUX]);
        const ScalarT edv   = voltageError(vsp, vreg);
        const ScalarT eqv   = pi_on_ * Math::clamp(edv, Eqvmin_, Eqvmax_);
        const ScalarT xpiqv = qmeas - Kpqv_ * eqv;
        const ScalarT qt4   = Math::clamp(Kpqv_ * eqv + xpiqv, Lpommin_, Lpommax_);
        const ScalarT psum  = activeSetpoint(prl, this->toComponentBase(w[PAUX]), ppfr, psfr);
        const ScalarT qset  = reactiveSetpoint(qrl, w[QPRATIO], psum, pmeas, edv, qt4);
        const ScalarT eq    = reactiveError(vsp, controlledVoltage(vmeas, vreg, qcomp), qset, qmeas, this->toComponentBase(w[QAUX]));
        const ScalarT ep    = activeError(psum, pmeas);
        const ScalarT loss  = psum * psum + qset * qset;
        const ScalarT qlag{Qref0_ / Cq_};
        const ScalarT plag{this->toComponentBase(Pref0_)};

        y[VMEAS] = vmeas;
        y[QMEAS] = qmeas;
        y[XPIQ]  = qlag - qf_on_ * qset - Xloss_ * loss - Kp_ * eq;
        y[QLAG]  = qlag;
        y[PMEAS] = pmeas;
        y[XPIP]  = plag - ff_on_ * psum - Rloss_ * loss - Kpg_ * ep;
        y[PLAG]  = plag;
        y[VREG]  = vreg;
        y[QCOMP] = qcomp;
        y[FMEAS] = fmeas;
        y[PRL]   = prl;
        y[QRL]   = qrl;
        y[XPIQV] = xpiqv;
        y[QT4]   = qt4;
        y[PPFR]  = ppfr;
        y[PSFR]  = psfr;
        for (size_t k = 0; k < DEVICES; ++k)
        {
          y[QO1 + k] = ScalarT{qok_[k]};
          y[PO1 + k] = ScalarT{pok_[k]};
        }
        y[PSUM] = psum;
        y[QSET] = qset;
        y[EQ]   = eq;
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
      int Repce<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VMEAS] = true;
        tag_[QMEAS] = true;
        tag_[XPIQ]  = true;
        tag_[QLAG]  = true;
        tag_[PMEAS] = true;
        tag_[XPIP]  = true;
        tag_[PLAG]  = true;
        tag_[VREG]  = true;
        tag_[QCOMP] = true;
        tag_[FMEAS] = true;
        tag_[PRL]   = true;
        tag_[QRL]   = true;
        tag_[XPIQV] = true;
        tag_[QT4]   = true;
        tag_[PPFR]  = true;
        tag_[PSFR]  = true;
        for (size_t k = 0; k < DEVICES; ++k)
        {
          tag_[QO1 + k] = true;
          tag_[PO1 + k] = true;
        }
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Repce<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VR]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Repce<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Repce<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Repce<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Repce<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT vmeas = y[VMEAS];
        const ScalarT qmeas = y[QMEAS];
        const ScalarT xpiq  = y[XPIQ];
        const ScalarT qlag  = y[QLAG];
        const ScalarT pmeas = y[PMEAS];
        const ScalarT xpip  = y[XPIP];
        const ScalarT plag  = y[PLAG];
        const ScalarT vreg  = y[VREG];
        const ScalarT qcomp = y[QCOMP];
        const ScalarT fmeas = y[FMEAS];
        const ScalarT prl   = y[PRL];
        const ScalarT qrl   = y[QRL];
        const ScalarT xpiqv = y[XPIQV];
        const ScalarT qt4   = y[QT4];
        const ScalarT ppfr  = y[PPFR];
        const ScalarT psfr  = y[PSFR];
        const ScalarT psum  = y[PSUM];
        const ScalarT qset  = y[QSET];
        const ScalarT eq    = y[EQ];

        const ScalarT vmeas_dot = yp[VMEAS];
        const ScalarT qmeas_dot = yp[QMEAS];
        const ScalarT xpiq_dot  = yp[XPIQ];
        const ScalarT qlag_dot  = yp[QLAG];
        const ScalarT pmeas_dot = yp[PMEAS];
        const ScalarT xpip_dot  = yp[XPIP];
        const ScalarT plag_dot  = yp[PLAG];
        const ScalarT vreg_dot  = yp[VREG];
        const ScalarT qcomp_dot = yp[QCOMP];
        const ScalarT fmeas_dot = yp[FMEAS];
        const ScalarT prl_dot   = yp[PRL];
        const ScalarT qrl_dot   = yp[QRL];
        const ScalarT xpiqv_dot = yp[XPIQV];
        const ScalarT qt4_dot   = yp[QT4];
        const ScalarT ppfr_dot  = yp[PPFR];
        const ScalarT psfr_dot  = yp[PSFR];

        const ScalarT ir      = this->toComponentBase(w[IR]);
        const ScalarT ii      = this->toComponentBase(w[II]);
        const ScalarT p       = this->toComponentBase(w[P]);
        const ScalarT q       = this->toComponentBase(w[Q]);
        const ScalarT freq    = w[FREQ];
        const ScalarT vaux    = w[VAUX];
        const ScalarT qaux    = this->toComponentBase(w[QAUX]);
        const ScalarT paux    = this->toComponentBase(w[PAUX]);
        const ScalarT vref    = w[VREF];
        const ScalarT qref    = this->toComponentBase(w[QREF]);
        const ScalarT qpratio = w[QPRATIO];
        const ScalarT pref    = this->toComponentBase(w[PREF]);
        const ScalarT freqref = w[FREQREF];
        const ScalarT vr      = w[VR];
        const ScalarT vi      = w[VI];

        const ScalarT s_frz = Math::inside(vreg, Vfrz_, Vfrzhigh_);
        const ScalarT live  = Math::above(vreg, Vfreq_);
        const ScalarT df    = freqref - fmeas;

        const ScalarT vsp   = voltageSetpoint(vref, vaux);
        const ScalarT edv   = voltageError(vsp, vreg);
        const ScalarT eqv   = pi_on_ * Math::clamp(edv, Eqvmin_, Eqvmax_);
        const ScalarT qpiqv = Math::clamp(Kpqv_ * eqv + xpiqv, Lpommin_, Lpommax_);
        const ScalarT loss  = psum * psum + qset * qset;

        const ScalarT qpi  = Math::clamp(Kp_ * eq + xpiq, LXImin_, LXImax_);
        const ScalarT qcl  = Math::clamp(qpi + qf_on_ * qset + Xloss_ * loss, LXmin_, LXmax_);
        const ScalarT qcmd = sumq_on_ * qcl + (ONE<RealT> - sumq_on_) * qpi;

        const ScalarT ep   = activeError(psum, pmeas);
        const ScalarT ppi  = Math::clamp(Kpg_ * ep + xpip, LPImin_, LPImax_);
        const ScalarT pcl  = Math::clamp(ppi + ff_on_ * psum + Rloss_ * loss, Pmin_, Pmax_);
        const ScalarT pcmd = sump_on_ * pcl + (ONE<RealT> - sump_on_) * ppi;

        const ScalarT qreflim = Math::clamp(qref, Qrefmin_, Qrefmax_);

        f[VMEAS] = -vmeas_dot + (compensatedVoltage(vr, vi, ir, ii) - vmeas) / Tfltr_;
        f[QMEAS] = -qmeas_dot + (q - qmeas) / Tq_;
        f[XPIQ]  = -xpiq_dot + s_frz * integral(qpi, xpiq, eq, rateq_, gainq_, LXImin_, LXImax_);
        f[QLAG]  = -qlag_dot + qv_on_ * s_frz * Math::clamp((qcmd - qlag) / Tfv_, RXmin_, RXmax_);
        f[PMEAS] = -pmeas_dot + (p - pmeas) / Tp_;
        f[XPIP]  = -xpip_dot + s_frz * integral(ppi, xpip, ep, ratep_, gainp_, LPImin_, LPImax_);
        f[PLAG]  = -plag_dot + s_frz * Math::clamp((pcmd - plag) / Tlag_, Prmin_, Prmax_);
        f[VREG]  = -vreg_dot + (magnitude(vr, vi) - vreg) / Tfltr_;
        f[QCOMP] = -qcomp_dot + (Kc_ * q - qcomp) / Tc_;
        f[FMEAS] = -fmeas_dot + Math::clamp(W0_ * (freq - fmeas) / Tfrq_, W0_ * frmin_, W0_ * frmax_) / W0_;
        f[PRL]   = -prl_dot + Math::clamp((pref - prl) / REFERENCE_TIME, dprmin_, dprmax_);
        f[QRL]   = -qrl_dot + Math::clamp((qreflim - qrl) / REFERENCE_TIME, dqrefmin_, dqrefmax_);
        f[XPIQV] = -xpiqv_dot + s_frz * integral(qpiqv, xpiqv, eqv, rateqv_, gainqv_, Lpommin_, Lpommax_);
        f[QT4]   = -qt4_dot + s_frz * (qpiqv - qt4) / Tqv_;
        f[PPFR]  = -ppfr_dot + (primaryResponse(live, df) - ppfr) / Tpfr_;
        f[PSFR]  = -psfr_dot + (secondaryResponse(live, df) - psfr) / Tsfr_;

        evaluateDevice(0, y, yp, w, f);
        evaluateDevice(1, y, yp, w, f);
        evaluateDevice(2, y, yp, w, f);
        evaluateDevice(3, y, yp, w, f);
        evaluateDevice(4, y, yp, w, f);
        evaluateDevice(5, y, yp, w, f);

        f[PSUM] = -psum + activeSetpoint(prl, paux, ppfr, psfr);
        f[QSET] = -qset + reactiveSetpoint(qrl, qpratio, psum, pmeas, edv, qt4);
        f[EQ]   = -eq + reactiveError(vsp, controlledVoltage(vmeas, vreg, qcomp), qset, qmeas, qaux);

        return 0;
      }

      //
      //  Private methods
      //

      /// Magnitude of a voltage, smooth at zero
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline typename Repce<scalar_type, index_type>::ScalarT Repce<scalar_type, index_type>::magnitude(ScalarT vr, ScalarT vi) const
      {
        return std::sqrt(vr * vr + vi * vi + std::numeric_limits<RealT>::min());
      }

      /// Voltage behind the line-drop compensation
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline typename Repce<scalar_type, index_type>::ScalarT Repce<scalar_type, index_type>::compensatedVoltage(ScalarT vr, ScalarT vi, ScalarT ir, ScalarT ii) const
      {
        return magnitude(vr - Rc_ * ir + Xc_ * ii, vi - Rc_ * ii - Xc_ * ir);
      }

      /// Voltage controlled by the reactive loop
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline typename Repce<scalar_type, index_type>::ScalarT Repce<scalar_type, index_type>::controlledVoltage(ScalarT vmeas, ScalarT vreg, ScalarT qcomp) const
      {
        return comp_on_ * vmeas + (ONE<RealT> - comp_on_) * (vreg + qcomp);
      }

      /// Limited voltage reference with the auxiliary signal
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline typename Repce<scalar_type, index_type>::ScalarT Repce<scalar_type, index_type>::voltageSetpoint(ScalarT vref, ScalarT vaux) const
      {
        return Math::clamp(vref, Vrefmin_, Vrefmax_) + vaux;
      }

      /// Voltage error of the droop and of the voltage PI
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline typename Repce<scalar_type, index_type>::ScalarT Repce<scalar_type, index_type>::voltageError(ScalarT vsp, ScalarT vreg) const
      {
        return Math::deadband2(vsp - vreg, -Dbdqv_, Dbdqv_);
      }

      /// Active-power setpoint with the frequency responses
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline typename Repce<scalar_type, index_type>::ScalarT Repce<scalar_type, index_type>::activeSetpoint(ScalarT prl, ScalarT paux, ScalarT ppfr, ScalarT psfr) const
      {
        return Math::clamp(prl + paux + freq_on_ * (ppfr + psfr), Prefmin_, Prefmax_);
      }

      /// Reactive-power setpoint of the selected reference
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline typename Repce<scalar_type, index_type>::ScalarT Repce<scalar_type, index_type>::reactiveSetpoint(ScalarT qrl, ScalarT qpratio, ScalarT psum, ScalarT pmeas, ScalarT edv, ScalarT qt4) const
      {
        const ScalarT pfb = fb_on_ * psum + (ONE<RealT> - fb_on_) * pmeas;
        const ScalarT qt0 = Math::clamp(qrl, Lpommin_, Lpommax_);
        const ScalarT qt2 = Math::clamp(Math::clamp(qpratio, rmin_, rmax_) * Math::max(pfb, -pfb), Lpommin_, Lpommax_);
        const ScalarT qt3 = Math::clamp(Kdqdv_ * edv, Lpommin_, Lpommax_);
        return q_on_ * qt0 + pf_on_ * qt2 + vq_on_ * qt3 + pi_on_ * qt4;
      }

      /// Limited error of the active loop
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline typename Repce<scalar_type, index_type>::ScalarT Repce<scalar_type, index_type>::activeError(ScalarT psum, ScalarT pmeas) const
      {
        return Math::clamp(psum - pe_on_ * pmeas, femin_, femax_);
      }

      /// Limited error of the reactive loop
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline typename Repce<scalar_type, index_type>::ScalarT Repce<scalar_type, index_type>::reactiveError(ScalarT vsp, ScalarT vctrl, ScalarT qset, ScalarT qmeas, ScalarT qaux) const
      {
        const ScalarT error = v_on_ * (vsp - vctrl) + (ONE<RealT> - v_on_) * (qset - qmeas) + q_on_ * qaux;
        return qv_on_ * Math::clamp(Math::deadband2(error, dbd1_, dbd2_), emin_, emax_);
      }

      /// Primary droop response to a frequency error
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline typename Repce<scalar_type, index_type>::ScalarT Repce<scalar_type, index_type>::primaryResponse(ScalarT live, ScalarT df) const
      {
        const ScalarT error = Math::deadband2(W0_ * df, W0_ * fdbd1_, W0_ * fdbd2_);
        return droop(live * Math::clamp(error, W0_ * dfmin_, W0_ * dfmax_), Ddn_, Dup_) / W0_;
      }

      /// Secondary droop response to a frequency error
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline typename Repce<scalar_type, index_type>::ScalarT Repce<scalar_type, index_type>::secondaryResponse(ScalarT live, ScalarT df) const
      {
        const ScalarT error = Math::deadband2(W0_ * df, W0_ * fdbd3_, W0_ * fdbd4_);
        return droop(sfr_on_ * live * Math::clamp(error, W0_ * dfmin1_, W0_ * dfmax1_), Ddn1_, Dup1_) / W0_;
      }

      /// Rate of a PI integrator from its limited output, or from the error without a proportional gain
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline typename Repce<scalar_type, index_type>::ScalarT Repce<scalar_type, index_type>::integral(ScalarT output, ScalarT x, ScalarT error, RealT rate, RealT gain, RealT lower, RealT upper) const
      {
        return rate * (output - Math::clamp(x, lower, upper)) + gain * Math::antiwindup(x, error, lower, upper);
      }

      /// Rows of the commands of a device
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline void Repce<scalar_type, index_type>::evaluateDevice(size_t k, const ScalarT* y, const ScalarT* yp, const ScalarT* w, ScalarT* f) const
      {
        const ScalarT qo = y[QO1 + k];
        const ScalarT po = y[PO1 + k];

        const ScalarT qo_dot = yp[QO1 + k];
        const ScalarT po_dot = yp[PO1 + k];

        const ScalarT qtarget = w[QREF1 + k] + Wq_[k] * (Cq_ * y[QLAG] - Qref0_);
        const ScalarT ptarget = w[PREF1 + k] + Wp_[k] * (this->toSystemBase(y[PLAG]) - Pref0_);

        f[QO1 + k] = -qo_dot + Math::antiwindup(qo, (qtarget - qo) / Twk_[k], Qlo_[k], Qhi_[k]);
        f[PO1 + k] = -po_dot + Math::antiwindup(po, (ptarget - po) / Tzk_[k], Plo_[k], Phi_[k]);
      }

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. The operating point supplies the required values.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Repce<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Repce");
        const Model::ParameterReader    reader(data, "Repce");

        qok_[0]   = initial_values.requireReal(InitialValue::qo1);
        qok_[1]   = initial_values.requireReal(InitialValue::qo2);
        qok_[2]   = initial_values.requireReal(InitialValue::qo3);
        qok_[3]   = initial_values.requireReal(InitialValue::qo4);
        qok_[4]   = initial_values.requireReal(InitialValue::qo5);
        qok_[5]   = initial_values.requireReal(InitialValue::qo6);
        pok_[0]   = initial_values.requireReal(InitialValue::po1);
        pok_[1]   = initial_values.requireReal(InitialValue::po2);
        pok_[2]   = initial_values.requireReal(InitialValue::po3);
        pok_[3]   = initial_values.requireReal(InitialValue::po4);
        pok_[4]   = initial_values.requireReal(InitialValue::po5);
        pok_[5]   = initial_values.requireReal(InitialValue::po6);
        ir_       = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_       = initial_values.readReal(InitialValue::ii).value_or(ii_);
        p_        = initial_values.readReal(InitialValue::p).value_or(p_);
        q_        = initial_values.readReal(InitialValue::q).value_or(q_);
        freq_     = initial_values.readReal(InitialValue::freq).value_or(freq_);
        vaux_     = initial_values.readReal(InitialValue::vaux).value_or(vaux_);
        qaux_     = initial_values.readReal(InitialValue::qaux).value_or(qaux_);
        paux_     = initial_values.readReal(InitialValue::paux).value_or(paux_);
        vref_     = initial_values.readReal(InitialValue::vref).value_or(vref_);
        qref_     = initial_values.readReal(InitialValue::qref).value_or(qref_);
        qpratio_  = initial_values.readReal(InitialValue::qpratio).value_or(qpratio_);
        pref_     = initial_values.readReal(InitialValue::pref).value_or(pref_);
        freqref_  = initial_values.readReal(InitialValue::freqref).value_or(freqref_);
        qrefk_[0] = initial_values.readReal(InitialValue::qref1).value_or(qrefk_[0]);
        qrefk_[1] = initial_values.readReal(InitialValue::qref2).value_or(qrefk_[1]);
        qrefk_[2] = initial_values.readReal(InitialValue::qref3).value_or(qrefk_[2]);
        qrefk_[3] = initial_values.readReal(InitialValue::qref4).value_or(qrefk_[3]);
        qrefk_[4] = initial_values.readReal(InitialValue::qref5).value_or(qrefk_[4]);
        qrefk_[5] = initial_values.readReal(InitialValue::qref6).value_or(qrefk_[5]);
        prefk_[0] = initial_values.readReal(InitialValue::pref1).value_or(prefk_[0]);
        prefk_[1] = initial_values.readReal(InitialValue::pref2).value_or(prefk_[1]);
        prefk_[2] = initial_values.readReal(InitialValue::pref3).value_or(prefk_[2]);
        prefk_[3] = initial_values.readReal(InitialValue::pref4).value_or(prefk_[3]);
        prefk_[4] = initial_values.readReal(InitialValue::pref5).value_or(prefk_[4]);
        prefk_[5] = initial_values.readReal(InitialValue::pref6).value_or(prefk_[5]);

        VcompFlag_   = reader.readBool(Params::VcompFlag).value_or(VcompFlag_);
        RefFlag_     = reader.readInteger(Params::RefFlag).value_or(RefFlag_);
        Freqflag_    = reader.readBool(Params::Freqflag).value_or(Freqflag_);
        SFRflag_     = reader.readBool(Params::SFRflag).value_or(SFRflag_);
        Pefd_Flag_   = reader.readBool(Params::Pefd_Flag).value_or(Pefd_Flag_);
        Ffwrd_Flag_  = reader.readBool(Params::Ffwrd_Flag).value_or(Ffwrd_Flag_);
        Pfdbk_Flag_  = reader.readBool(Params::Pfdbk_Flag).value_or(Pfdbk_Flag_);
        MSSFlag_     = reader.readInteger(Params::MSSFlag).value_or(MSSFlag_);
        QVFlag_      = reader.readBool(Params::QVFlag).value_or(QVFlag_);
        QVCntrlMode_ = reader.readBool(Params::QVCntrlMode).value_or(QVCntrlMode_);
        PFlimFlag_   = reader.readBool(Params::PFlimFlag).value_or(PFlimFlag_);
        Qffwrd_flag_ = reader.readBool(Params::Qffwrd_flag).value_or(Qffwrd_flag_);
        Tfltr_       = reader.readNonNegative(Params::Tfltr).value_or(Tfltr_);
        Tq_          = reader.readNonNegative(Params::Tq).value_or(Tq_);
        Kpq_         = reader.readNonNegative(Params::Kpq).value_or(Kpq_);
        Kiq_         = reader.readNonNegative(Params::Kiq).value_or(Kiq_);
        Kpv_         = reader.readNonNegative(Params::Kpv).value_or(Kpv_);
        Kiv_         = reader.readNonNegative(Params::Kiv).value_or(Kiv_);
        Kdqdv_       = reader.readNonNegative(Params::Kdqdv).value_or(Kdqdv_);
        Dbdqv_       = reader.readNonNegative(Params::Dbdqv).value_or(Dbdqv_);
        Kpqv_        = reader.readNonNegative(Params::Kpqv).value_or(Kpqv_);
        Kiqv_        = reader.readNonNegative(Params::Kiqv).value_or(Kiqv_);
        Eqvmax_      = reader.readReal(Params::Eqvmax).value_or(Eqvmax_);
        Eqvmin_      = reader.readReal(Params::Eqvmin).value_or(Eqvmin_);
        Tqv_         = reader.readNonNegative(Params::Tqv).value_or(Tqv_);
        Tfv_         = reader.readNonNegative(Params::Tfv).value_or(Tfv_);
        Vfrz_        = reader.readNonNegative(Params::Vfrz).value_or(Vfrz_);
        Rc_          = reader.readReal(Params::Rc).value_or(Rc_);
        Xc_          = reader.readReal(Params::Xc).value_or(Xc_);
        Kc_          = reader.readReal(Params::Kc).value_or(Kc_);
        dbd1v_       = reader.readReal(Params::dbd1v).value_or(dbd1v_);
        dbd2v_       = reader.readNonNegative(Params::dbd2v).value_or(dbd2v_);
        Vemax_       = reader.readReal(Params::Vemax).value_or(Vemax_);
        Vemin_       = reader.readReal(Params::Vemin).value_or(Vemin_);
        dbd1q_       = reader.readReal(Params::dbd1q).value_or(dbd1q_);
        dbd2q_       = reader.readNonNegative(Params::dbd2q).value_or(dbd2q_);
        Qemax_       = reader.readReal(Params::Qemax).value_or(Qemax_);
        Qemin_       = reader.readReal(Params::Qemin).value_or(Qemin_);
        Qmaxpom_     = reader.readReal(Params::Qmaxpom).value_or(Qmaxpom_);
        Qminpom_     = reader.readReal(Params::Qminpom).value_or(Qminpom_);
        Qimax_       = reader.readReal(Params::Qimax).value_or(Qimax_);
        Qimin_       = reader.readReal(Params::Qimin).value_or(Qimin_);
        Qmax_        = reader.readReal(Params::Qmax).value_or(Qmax_);
        Qmin_        = reader.readReal(Params::Qmin).value_or(Qmin_);
        Qrmax_       = reader.readReal(Params::Qrmax).value_or(Qrmax_);
        Qrmin_       = reader.readReal(Params::Qrmin).value_or(Qrmin_);
        Vmax_        = reader.readReal(Params::Vmax).value_or(Vmax_);
        Vmin_        = reader.readReal(Params::Vmin).value_or(Vmin_);
        Vrmax_       = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_       = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Kpg_         = reader.readNonNegative(Params::Kpg).value_or(Kpg_);
        Kig_         = reader.readNonNegative(Params::Kig).value_or(Kig_);
        Tp_          = reader.readNonNegative(Params::Tp).value_or(Tp_);
        fdbd1_       = reader.readReal(Params::fdbd1).value_or(fdbd1_);
        fdbd2_       = reader.readNonNegative(Params::fdbd2).value_or(fdbd2_);
        fdbd3_       = reader.readReal(Params::fdbd3).value_or(fdbd3_);
        fdbd4_       = reader.readNonNegative(Params::fdbd4).value_or(fdbd4_);
        femax_       = reader.readReal(Params::femax).value_or(femax_);
        femin_       = reader.readReal(Params::femin).value_or(femin_);
        Pmax_        = reader.readReal(Params::Pmax).value_or(Pmax_);
        Pmin_        = reader.readReal(Params::Pmin).value_or(Pmin_);
        Tlag_        = reader.readNonNegative(Params::Tlag).value_or(Tlag_);
        Ddn_         = reader.readNonNegative(Params::Ddn).value_or(Ddn_);
        Dup_         = reader.readNonNegative(Params::Dup).value_or(Dup_);
        Ddn1_        = reader.readNonNegative(Params::Ddn1).value_or(Ddn1_);
        Dup1_        = reader.readNonNegative(Params::Dup1).value_or(Dup1_);
        Tpfr_        = reader.readNonNegative(Params::Tpfr).value_or(Tpfr_);
        Tsfr_        = reader.readNonNegative(Params::Tsfr).value_or(Tsfr_);
        Vrefmax_     = reader.readReal(Params::Vrefmax).value_or(Vrefmax_);
        Vrefmin_     = reader.readReal(Params::Vrefmin).value_or(Vrefmin_);
        Qrefmax_     = reader.readReal(Params::Qrefmax).value_or(Qrefmax_);
        Qrefmin_     = reader.readReal(Params::Qrefmin).value_or(Qrefmin_);
        dqrefmax_    = reader.readReal(Params::dqrefmax).value_or(dqrefmax_);
        dqrefmin_    = reader.readReal(Params::dqrefmin).value_or(dqrefmin_);
        dprmax_      = reader.readReal(Params::dprmax).value_or(dprmax_);
        dprmin_      = reader.readReal(Params::dprmin).value_or(dprmin_);
        Prefmax_     = reader.readReal(Params::Prefmax).value_or(Prefmax_);
        Prefmin_     = reader.readReal(Params::Prefmin).value_or(Prefmin_);
        pfmax_       = reader.readReal(Params::pfmax).value_or(pfmax_);
        pfmin_       = reader.readReal(Params::pfmin).value_or(pfmin_);
        Prmax_       = reader.readReal(Params::Prmax).value_or(Prmax_);
        Prmin_       = reader.readReal(Params::Prmin).value_or(Prmin_);
        PImax_       = reader.readReal(Params::PImax).value_or(PImax_);
        PImin_       = reader.readReal(Params::PImin).value_or(PImin_);
        Rloss_       = reader.readNonNegative(Params::Rloss).value_or(Rloss_);
        Xloss_       = reader.readNonNegative(Params::Xloss).value_or(Xloss_);
        Tc_          = reader.readNonNegative(Params::Tc).value_or(Tc_);
        Tfrz_        = reader.readNonNegative(Params::Tfrz).value_or(Tfrz_);
        Tfrq_        = reader.readNonNegative(Params::Tfrq).value_or(Tfrq_);
        Vfreq_       = reader.readNonNegative(Params::Vfreq).value_or(Vfreq_);
        dfmax_       = reader.readReal(Params::dfmax).value_or(dfmax_);
        dfmin_       = reader.readReal(Params::dfmin).value_or(dfmin_);
        dfmax1_      = reader.readReal(Params::dfmax1).value_or(dfmax1_);
        dfmin1_      = reader.readReal(Params::dfmin1).value_or(dfmin1_);
        MVABase_     = reader.readReal(Params::MVABase).value_or(MVABase_);
        frmax_       = reader.readReal(Params::frmax).value_or(frmax_);
        frmin_       = reader.readReal(Params::frmin).value_or(frmin_);
        Vfrzhigh_    = reader.readReal(Params::Vfrzhigh).value_or(Vfrzhigh_);
        MVABasek_[0] = reader.readNonNegative(Params::MVABase1).value_or(MVABasek_[0]);
        Kzk_[0]      = reader.readNonNegative(Params::Kz1).value_or(Kzk_[0]);
        Tzk_[0]      = reader.readNonNegative(Params::Tz1).value_or(Tzk_[0]);
        Pmaxk_[0]    = reader.readReal(Params::Pmax1).value_or(Pmaxk_[0]);
        Pmink_[0]    = reader.readReal(Params::Pmin1).value_or(Pmink_[0]);
        Kwk_[0]      = reader.readNonNegative(Params::Kw1).value_or(Kwk_[0]);
        Twk_[0]      = reader.readNonNegative(Params::Tw1).value_or(Twk_[0]);
        Qmaxk_[0]    = reader.readReal(Params::Qmax1).value_or(Qmaxk_[0]);
        Qmink_[0]    = reader.readReal(Params::Qmin1).value_or(Qmink_[0]);
        MVABasek_[1] = reader.readNonNegative(Params::MVABase2).value_or(MVABasek_[1]);
        Kzk_[1]      = reader.readNonNegative(Params::Kz2).value_or(Kzk_[1]);
        Tzk_[1]      = reader.readNonNegative(Params::Tz2).value_or(Tzk_[1]);
        Pmaxk_[1]    = reader.readReal(Params::Pmax2).value_or(Pmaxk_[1]);
        Pmink_[1]    = reader.readReal(Params::Pmin2).value_or(Pmink_[1]);
        Kwk_[1]      = reader.readNonNegative(Params::Kw2).value_or(Kwk_[1]);
        Twk_[1]      = reader.readNonNegative(Params::Tw2).value_or(Twk_[1]);
        Qmaxk_[1]    = reader.readReal(Params::Qmax2).value_or(Qmaxk_[1]);
        Qmink_[1]    = reader.readReal(Params::Qmin2).value_or(Qmink_[1]);
        MVABasek_[2] = reader.readNonNegative(Params::MVABase3).value_or(MVABasek_[2]);
        Kzk_[2]      = reader.readNonNegative(Params::Kz3).value_or(Kzk_[2]);
        Tzk_[2]      = reader.readNonNegative(Params::Tz3).value_or(Tzk_[2]);
        Pmaxk_[2]    = reader.readReal(Params::Pmax3).value_or(Pmaxk_[2]);
        Pmink_[2]    = reader.readReal(Params::Pmin3).value_or(Pmink_[2]);
        Kwk_[2]      = reader.readNonNegative(Params::Kw3).value_or(Kwk_[2]);
        Twk_[2]      = reader.readNonNegative(Params::Tw3).value_or(Twk_[2]);
        Qmaxk_[2]    = reader.readReal(Params::Qmax3).value_or(Qmaxk_[2]);
        Qmink_[2]    = reader.readReal(Params::Qmin3).value_or(Qmink_[2]);
        MVABasek_[3] = reader.readNonNegative(Params::MVABase4).value_or(MVABasek_[3]);
        Kzk_[3]      = reader.readNonNegative(Params::Kz4).value_or(Kzk_[3]);
        Tzk_[3]      = reader.readNonNegative(Params::Tz4).value_or(Tzk_[3]);
        Pmaxk_[3]    = reader.readReal(Params::Pmax4).value_or(Pmaxk_[3]);
        Pmink_[3]    = reader.readReal(Params::Pmin4).value_or(Pmink_[3]);
        Kwk_[3]      = reader.readNonNegative(Params::Kw4).value_or(Kwk_[3]);
        Twk_[3]      = reader.readNonNegative(Params::Tw4).value_or(Twk_[3]);
        Qmaxk_[3]    = reader.readReal(Params::Qmax4).value_or(Qmaxk_[3]);
        Qmink_[3]    = reader.readReal(Params::Qmin4).value_or(Qmink_[3]);
        MVABasek_[4] = reader.readNonNegative(Params::MVABase5).value_or(MVABasek_[4]);
        Kzk_[4]      = reader.readNonNegative(Params::Kz5).value_or(Kzk_[4]);
        Tzk_[4]      = reader.readNonNegative(Params::Tz5).value_or(Tzk_[4]);
        Pmaxk_[4]    = reader.readReal(Params::Pmax5).value_or(Pmaxk_[4]);
        Pmink_[4]    = reader.readReal(Params::Pmin5).value_or(Pmink_[4]);
        Kwk_[4]      = reader.readNonNegative(Params::Kw5).value_or(Kwk_[4]);
        Twk_[4]      = reader.readNonNegative(Params::Tw5).value_or(Twk_[4]);
        Qmaxk_[4]    = reader.readReal(Params::Qmax5).value_or(Qmaxk_[4]);
        Qmink_[4]    = reader.readReal(Params::Qmin5).value_or(Qmink_[4]);
        MVABasek_[5] = reader.readNonNegative(Params::MVABase6).value_or(MVABasek_[5]);
        Kzk_[5]      = reader.readNonNegative(Params::Kz6).value_or(Kzk_[5]);
        Tzk_[5]      = reader.readNonNegative(Params::Tz6).value_or(Tzk_[5]);
        Pmaxk_[5]    = reader.readReal(Params::Pmax6).value_or(Pmaxk_[5]);
        Pmink_[5]    = reader.readReal(Params::Pmin6).value_or(Pmink_[5]);
        Kwk_[5]      = reader.readNonNegative(Params::Kw6).value_or(Kwk_[5]);
        Twk_[5]      = reader.readNonNegative(Params::Tw6).value_or(Twk_[5]);
        Qmaxk_[5]    = reader.readReal(Params::Qmax6).value_or(Qmaxk_[5]);
        Qmink_[5]    = reader.readReal(Params::Qmin6).value_or(Qmink_[5]);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Repce<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::qext, [this]
                      { return Cq_ * y_.getData()[QLAG]; });
        monitor_->set(Variable::pext, [this]
                      { return this->toSystemBase(y_.getData()[PLAG]); });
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
        monitor_->set(Variable::ppfr, [this]
                      { return y_.getData()[PPFR]; });
        monitor_->set(Variable::psfr, [this]
                      { return y_.getData()[PSFR]; });
        monitor_->set(Variable::qo1, [this]
                      { return y_.getData()[QO1]; });
        monitor_->set(Variable::qo2, [this]
                      { return y_.getData()[QO2]; });
        monitor_->set(Variable::qo3, [this]
                      { return y_.getData()[QO3]; });
        monitor_->set(Variable::qo4, [this]
                      { return y_.getData()[QO4]; });
        monitor_->set(Variable::qo5, [this]
                      { return y_.getData()[QO5]; });
        monitor_->set(Variable::qo6, [this]
                      { return y_.getData()[QO6]; });
        monitor_->set(Variable::po1, [this]
                      { return y_.getData()[PO1]; });
        monitor_->set(Variable::po2, [this]
                      { return y_.getData()[PO2]; });
        monitor_->set(Variable::po3, [this]
                      { return y_.getData()[PO3]; });
        monitor_->set(Variable::po4, [this]
                      { return y_.getData()[PO4]; });
        monitor_->set(Variable::po5, [this]
                      { return y_.getData()[PO5]; });
        monitor_->set(Variable::po6, [this]
                      { return y_.getData()[PO6]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Repce<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<REPCE_MANIFEST>({&Tfltr_, &Tq_, &Tqv_, &Tfv_, &Tp_, &Tlag_, &Tpfr_, &Tsfr_, &Tc_, &Tfrq_});

        for (size_t k = 0; k < DEVICES; ++k)
        {
          floorTimeConstants<REPCE_MANIFEST>({&Tzk_[k], &Twk_[k]});
        }
        this->setComponentBase(MVABase_ * static_cast<RealT>(1.0e6));

        comp_on_ = static_cast<RealT>(VcompFlag_);
        q_on_    = static_cast<RealT>(RefFlag_ == 0);
        v_on_    = static_cast<RealT>(RefFlag_ == 1);
        pf_on_   = static_cast<RealT>(RefFlag_ == 2);
        vq_on_   = static_cast<RealT>(RefFlag_ == 3);
        pi_on_   = static_cast<RealT>(RefFlag_ == 4);
        freq_on_ = static_cast<RealT>(Freqflag_);
        sfr_on_  = static_cast<RealT>(SFRflag_);
        pe_on_   = static_cast<RealT>(Pefd_Flag_);
        ff_on_   = static_cast<RealT>(Ffwrd_Flag_);
        fb_on_   = static_cast<RealT>(Pfdbk_Flag_);
        qv_on_   = static_cast<RealT>(QVFlag_);
        qf_on_   = static_cast<RealT>(Qffwrd_flag_);
        sumq_on_ = static_cast<RealT>(Qffwrd_flag_ || Xloss_ > ZERO<RealT>);
        sump_on_ = static_cast<RealT>(Ffwrd_Flag_ || Rloss_ > ZERO<RealT>);

        Kp_   = Kpq_;
        Ki_   = Kiq_;
        dbd1_ = dbd1q_;
        dbd2_ = dbd2q_;
        emin_ = Qemin_;
        emax_ = Qemax_;
        if (RefFlag_ == 1)
        {
          Kp_   = Kpv_;
          Ki_   = Kiv_;
          dbd1_ = dbd1v_;
          dbd2_ = dbd2v_;
          emin_ = Vemin_;
          emax_ = Vemax_;
        }

        LXmin_ = Qmin_;
        LXmax_ = Qmax_;
        RXmin_ = Qrmin_;
        RXmax_ = Qrmax_;
        if (QVCntrlMode_)
        {
          LXmin_ = Vmin_;
          LXmax_ = Vmax_;
          RXmin_ = Vrmin_;
          RXmax_ = Vrmax_;
        }
        LXImin_ = LXmin_;
        LXImax_ = LXmax_;
        if (Qffwrd_flag_)
        {
          LXImin_ = Qimin_;
          LXImax_ = Qimax_;
        }
        LPImin_ = Pmin_;
        LPImax_ = Pmax_;
        if (Ffwrd_Flag_)
        {
          LPImin_ = PImin_;
          LPImax_ = PImax_;
        }

        rmax_ = std::sqrt(ONE<RealT> - pfmax_ * pfmax_) / std::abs(pfmax_);
        rmin_ = -std::sqrt(ONE<RealT> - pfmin_ * pfmin_) / std::abs(pfmin_);

        gainq_ = Ki_;
        if (Kp_ > ZERO<RealT>)
        {
          rateq_ = Ki_ / Kp_;
          gainq_ = ZERO<RealT>;
        }
        gainqv_ = Kiqv_;
        if (Kpqv_ > ZERO<RealT>)
        {
          rateqv_ = Kiqv_ / Kpqv_;
          gainqv_ = ZERO<RealT>;
        }
        gainp_ = Kig_;
        if (Kpg_ > ZERO<RealT>)
        {
          ratep_ = Kig_ / Kpg_;
          gainp_ = ZERO<RealT>;
        }

        const RealT total_q = std::inner_product(Kwk_.begin(), Kwk_.end(), MVABasek_.begin(), ZERO<RealT>);
        const RealT total_p = std::inner_product(Kzk_.begin(), Kzk_.end(), MVABasek_.begin(), ZERO<RealT>);
        for (size_t k = 0; k < DEVICES; ++k)
        {
          Wq_[k] = Kwk_[k] * MVABasek_[k] / total_q;
          Wp_[k] = Kzk_[k] * MVABasek_[k] / total_p;
          if (QVCntrlMode_)
          {
            Wq_[k] = static_cast<RealT>(MVABasek_[k] > ZERO<RealT>);
          }
        }
      }
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
