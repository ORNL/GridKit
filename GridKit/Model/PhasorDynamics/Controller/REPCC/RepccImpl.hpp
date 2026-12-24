/**
 * @file RepccImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the REPCC plant control model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>
#include <numbers>
#include <numeric>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REPCC/Repcc.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REPCC/RepccData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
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
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<RepccInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Repcc<scalar_type, index_type>::~Repcc()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Repcc<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Repcc<scalar_type, index_type>::allocate()
      {
        const auto QEXT = static_cast<size_t>(RepccInternalVariables::QEXT);
        const auto PEXT = static_cast<size_t>(RepccInternalVariables::PEXT);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        wb_.resize(2);
        wb_.setToZero();

        const auto signal_size = Utilities::enum_size<RepccExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<RepccSignalOutputs::qext>())
        {
          port.link(&y[QEXT], &(this->getVariableIndex(static_cast<IdxT>(QEXT))));
        }
        if (auto port = ports_.out.template get<RepccSignalOutputs::pext>())
        {
          port.link(&y[PEXT], &(this->getVariableIndex(static_cast<IdxT>(PEXT))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the REPCC configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Repcc<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Repcc");

        bus_ports_.verify(checks);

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

        auto check_attached_signal = [&]<RepccSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<RepccSignalInputs::ir>("ir");
        check_attached_signal.template operator()<RepccSignalInputs::ii>("ii");
        check_attached_signal.template operator()<RepccSignalInputs::p>("p");
        check_attached_signal.template operator()<RepccSignalInputs::q>("q");
        check_attached_signal.template operator()<RepccSignalInputs::freq>("freq");
        check_attached_signal.template operator()<RepccSignalInputs::vaux>("vaux");
        check_attached_signal.template operator()<RepccSignalInputs::qaux>("qaux");
        check_attached_signal.template operator()<RepccSignalInputs::paux>("paux");
        check_attached_signal.template operator()<RepccSignalInputs::vref>("vref");
        check_attached_signal.template operator()<RepccSignalInputs::qref>("qref");
        check_attached_signal.template operator()<RepccSignalInputs::qpratio>("qpratio");
        check_attached_signal.template operator()<RepccSignalInputs::pref>("pref");
        check_attached_signal.template operator()<RepccSignalInputs::freqref>("freqref");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Repcc<scalar_type, index_type>::initialize()
      {
        const auto VMEAS = static_cast<size_t>(RepccInternalVariables::VMEAS);
        const auto QMEAS = static_cast<size_t>(RepccInternalVariables::QMEAS);
        const auto XPIQ  = static_cast<size_t>(RepccInternalVariables::XPIQ);
        const auto XQLAG = static_cast<size_t>(RepccInternalVariables::XQLAG);
        const auto PMEAS = static_cast<size_t>(RepccInternalVariables::PMEAS);
        const auto XPIP  = static_cast<size_t>(RepccInternalVariables::XPIP);
        const auto PLAG  = static_cast<size_t>(RepccInternalVariables::PLAG);
        const auto QCOMP = static_cast<size_t>(RepccInternalVariables::QCOMP);
        const auto VREG  = static_cast<size_t>(RepccInternalVariables::VREG);
        const auto FMEAS = static_cast<size_t>(RepccInternalVariables::FMEAS);
        const auto PSET  = static_cast<size_t>(RepccInternalVariables::PSET);
        const auto QSET  = static_cast<size_t>(RepccInternalVariables::QSET);
        const auto QRL   = static_cast<size_t>(RepccInternalVariables::QRL);
        const auto QPI   = static_cast<size_t>(RepccInternalVariables::QPI);
        const auto PPI   = static_cast<size_t>(RepccInternalVariables::PPI);
        const auto QEXT  = static_cast<size_t>(RepccInternalVariables::QEXT);
        const auto PEXT  = static_cast<size_t>(RepccInternalVariables::PEXT);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Repcc: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT qext = static_cast<RealT>(y[QEXT]);
        const RealT pext = static_cast<RealT>(y[PEXT]);
        const RealT vtr  = static_cast<RealT>(Vr());
        const RealT vti  = static_cast<RealT>(Vi());
        const RealT ec   = std::sqrt(vtr * vtr + vti * vti);

        if (auto port = ports_.in.template get<RepccSignalInputs::ir>())
        {
          ir_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<RepccSignalInputs::ii>())
        {
          ii_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<RepccSignalInputs::p>())
        {
          pmw_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<RepccSignalInputs::q>())
        {
          qmv_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<RepccSignalInputs::freq>())
        {
          freq_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<RepccSignalInputs::vaux>())
        {
          vaux_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<RepccSignalInputs::qaux>())
        {
          qaux_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<RepccSignalInputs::paux>())
        {
          paux_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT ir   = this->toComponentBase(static_cast<RealT>(ir_set_));
        const RealT ii   = this->toComponentBase(static_cast<RealT>(ii_set_));
        const RealT pmw  = this->toComponentBase(static_cast<RealT>(pmw_set_));
        const RealT qmv  = this->toComponentBase(static_cast<RealT>(qmv_set_));
        const RealT freq = static_cast<RealT>(freq_set_);
        const RealT vaux = static_cast<RealT>(vaux_set_);
        const RealT qaux = this->toComponentBase(static_cast<RealT>(qaux_set_));
        const RealT paux = this->toComponentBase(static_cast<RealT>(paux_set_));

        ret = std::isfinite(qext) && std::isfinite(pext) && std::isfinite(ec) && std::isfinite(ir) && std::isfinite(ii) && std::isfinite(pmw) && std::isfinite(qmv) && std::isfinite(freq) && std::isfinite(vaux) && std::isfinite(qaux) && std::isfinite(paux);
        if (!ret)
        {
          Log::error() << "Repcc: initial values must be finite\n";
          return 1;
        }

        ret = ec > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Repcc: initial bus voltage must be nonzero\n";
          return 1;
        }

        const RealT qrl     = this->toComponentBase(qext);
        const RealT plag    = this->toComponentBase(pext);
        W0_                 = TWO<RealT> * std::numbers::pi_v<RealT> * static_cast<RealT>(freq_system_base_);
        const RealT vcr     = vtr - Rc_ * ir + Xc_ * ii;
        const RealT vci     = vti - Rc_ * ii - Xc_ * ir;
        const RealT vldc    = std::sqrt(vcr * vcr + vci * vci);
        const RealT vmeas   = vldc;
        const RealT vreg    = ec;
        const RealT qcomp   = Kc_ * qmv;
        const RealT qmeas   = qmv;
        const RealT pmeas   = pmw;
        const RealT fmeas   = freq - Tfrq_ / W0_ * inverseClamp(ZERO<RealT>, W0_ * frmin_, W0_ * frmax_);
        const RealT vctrl   = comp_on_ * vmeas + (ONE<RealT> - comp_on_) * (vreg + qcomp);
        const RealT qtarget = qrl + Trl_ * inverseClamp(ZERO<RealT>, qvrmin_, qvrmax_);

        ret = !QVFlag_ || (qtarget > Qvmin_ && qtarget < Qvmax_);
        if (!ret)
        {
          Log::error() << "Repcc: initial reactive-power command is outside Qvmin and Qvmax\n";
          return 1;
        }

        RealT xpiq = Math::clamp(qtarget, Qvmin_, Qvmax_);
        if (QVFlag_)
        {
          xpiq = inverseClamp(qtarget, Qvmin_, Qvmax_);
        }
        const RealT qpi    = Math::clamp(xpiq, Qvmin_, Qvmax_);
        const RealT xqlag  = qpi;
        const RealT erq    = inverseDeadband(inverseClamp(ZERO<RealT>, emin_, emax_), -dbd_, dbd_);
        const RealT vlevel = vctrl + erq - vaux;

        ret = v_on_ == ZERO<RealT> || !QVFlag_ || (vlevel > Vrefmin_ && vlevel < Vrefmax_);
        if (!ret)
        {
          Log::error() << "Repcc: initial voltage reference is outside Vrefmin and Vrefmax\n";
          return 1;
        }

        RealT qset   = qmeas + erq - qaux;
        RealT qlevel = qset + Trl_ * inverseClamp(ZERO<RealT>, dqrefmin_, dqrefmax_);
        if (!QVFlag_ || q_on_ == ZERO<RealT>)
        {
          qset = Math::clamp(qlevel, Qrefmin_, Qrefmax_) - (qlevel - qset);
        }

        ret = q_on_ == ZERO<RealT> || !QVFlag_ || (qlevel > Qrefmin_ && qlevel < Qrefmax_);
        if (!ret)
        {
          Log::error() << "Repcc: initial reactive-power reference is outside Qrefmin and Qrefmax\n";
          return 1;
        }

        ret = pf_on_ == ZERO<RealT> || !QVFlag_ || pmeas != ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Repcc: power-factor control needs nonzero initial active power\n";
          return 1;
        }

        RealT ratio = ZERO<RealT>;
        if (pmeas != ZERO<RealT>)
        {
          ratio = (qmeas + erq) / std::abs(pmeas);
        }

        ret = pf_on_ == ZERO<RealT> || !QVFlag_ || (ratio > rmin_ && ratio < rmax_);
        if (!ret)
        {
          Log::error() << "Repcc: initial ratio of reactive to active power is outside the power-factor limits\n";
          return 1;
        }

        const RealT erp     = inverseClamp(ZERO<RealT>, femin_, femax_);
        const RealT ptarget = plag + Tlag_ * inverseClamp(ZERO<RealT>, Prmin_, Prmax_);

        ret = !Freqflag_ || (ptarget > Pmin_ && ptarget < Pmax_);
        if (!ret)
        {
          Log::error() << "Repcc: initial active-power command is outside Pmin and Pmax\n";
          return 1;
        }

        RealT psum = pmeas + erp;
        RealT xpip = Math::clamp(pmeas, Lmin_, Lmax_);
        if (Freqflag_)
        {
          RealT output = ptarget;
          if (Ffwrd_Flag_)
          {
            output = inverseClamp(ptarget, Pmin_, Pmax_) - psum;
          }
          ret = output > Lmin_ && output < Lmax_;
          if (!ret)
          {
            Log::error() << "Repcc: initial active-loop output is outside its limits\n";
            return 1;
          }
          xpip = inverseClamp(output, Lmin_, Lmax_);
          if (!Pefd_Flag_)
          {
            const RealT error = xpip / Kpg_;
            ret               = error > femin_ && error < femax_;
            if (!ret)
            {
              Log::error() << "Repcc: initial active-loop error is outside femin and femax\n";
              return 1;
            }
            psum = inverseClamp(error, femin_, femax_);
            xpip = ZERO<RealT>;
          }
        }
        const RealT ppi     = Math::clamp(Kpg_ * freq_on_ * Math::clamp(psum - pe_on_ * pmeas, femin_, femax_) + xpip, Lmin_, Lmax_);
        const RealT pset    = psum - paux;
        const RealT ferror  = inverseDeadband(inverseClamp(ZERO<RealT>, W0_ * dfmin_, W0_ * dfmax_), W0_ * fdbd1_, W0_ * fdbd2_) / W0_;
        RealT       voltage = vctrl;
        if (QVFlag_ && v_on_ > ZERO<RealT>)
        {
          voltage = inverseClamp(vlevel, Vrefmin_, Vrefmax_);
        }
        RealT reactive = qlevel;
        RealT quotient = ratio;
        if (QVFlag_ && q_on_ > ZERO<RealT>)
        {
          reactive = inverseClamp(qlevel, Qrefmin_, Qrefmax_);
        }
        if (QVFlag_ && pf_on_ > ZERO<RealT>)
        {
          quotient = inverseClamp(ratio, rmin_, rmax_);
        }

        y[VMEAS] = vmeas;
        y[QMEAS] = qmeas;
        y[XPIQ]  = xpiq;
        y[XQLAG] = xqlag;
        y[PMEAS] = pmeas;
        y[XPIP]  = xpip;
        y[PLAG]  = plag;
        y[QCOMP] = qcomp;
        y[VREG]  = vreg;
        y[FMEAS] = fmeas;
        y[PSET]  = pset;
        y[QSET]  = qset;
        y[QRL]   = qrl;
        y[QPI]   = qpi;
        y[PPI]   = ppi;

        vref_set_ = voltage;
        if (auto port = ports_.in.template get<RepccSignalInputs::vref>())
        {
          port.writeValue(vref_set_);
        }
        qref_set_ = this->toSystemBase(reactive);
        if (auto port = ports_.in.template get<RepccSignalInputs::qref>())
        {
          port.writeValue(qref_set_);
        }
        qpratio_set_ = quotient;
        if (auto port = ports_.in.template get<RepccSignalInputs::qpratio>())
        {
          port.writeValue(qpratio_set_);
        }
        pref_set_ = this->toSystemBase(pset + Trl_ * inverseClamp(ZERO<RealT>, dprmin_, dprmax_));
        if (auto port = ports_.in.template get<RepccSignalInputs::pref>())
        {
          port.writeValue(pref_set_);
        }
        freqref_set_ = fmeas + ferror;
        if (auto port = ports_.in.template get<RepccSignalInputs::freqref>())
        {
          port.writeValue(freqref_set_);
        }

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
        const auto VMEAS = static_cast<size_t>(RepccInternalVariables::VMEAS);
        const auto QMEAS = static_cast<size_t>(RepccInternalVariables::QMEAS);
        const auto XPIQ  = static_cast<size_t>(RepccInternalVariables::XPIQ);
        const auto XQLAG = static_cast<size_t>(RepccInternalVariables::XQLAG);
        const auto PMEAS = static_cast<size_t>(RepccInternalVariables::PMEAS);
        const auto XPIP  = static_cast<size_t>(RepccInternalVariables::XPIP);
        const auto PLAG  = static_cast<size_t>(RepccInternalVariables::PLAG);
        const auto QCOMP = static_cast<size_t>(RepccInternalVariables::QCOMP);
        const auto VREG  = static_cast<size_t>(RepccInternalVariables::VREG);
        const auto FMEAS = static_cast<size_t>(RepccInternalVariables::FMEAS);
        const auto PSET  = static_cast<size_t>(RepccInternalVariables::PSET);
        const auto QSET  = static_cast<size_t>(RepccInternalVariables::QSET);
        const auto QRL   = static_cast<size_t>(RepccInternalVariables::QRL);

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

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Repcc<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Repcc<scalar_type, index_type>::setSignalIndices()
      {
        const auto IR      = static_cast<size_t>(RepccExternalVariables::IR);
        const auto II      = static_cast<size_t>(RepccExternalVariables::II);
        const auto PMW     = static_cast<size_t>(RepccExternalVariables::PMW);
        const auto QMV     = static_cast<size_t>(RepccExternalVariables::QMV);
        const auto FREQ    = static_cast<size_t>(RepccExternalVariables::FREQ);
        const auto VAUX    = static_cast<size_t>(RepccExternalVariables::VAUX);
        const auto QAUX    = static_cast<size_t>(RepccExternalVariables::QAUX);
        const auto PAUX    = static_cast<size_t>(RepccExternalVariables::PAUX);
        const auto VREF    = static_cast<size_t>(RepccExternalVariables::VREF);
        const auto QREF    = static_cast<size_t>(RepccExternalVariables::QREF);
        const auto QPRATIO = static_cast<size_t>(RepccExternalVariables::QPRATIO);
        const auto PREF    = static_cast<size_t>(RepccExternalVariables::PREF);
        const auto FREQREF = static_cast<size_t>(RepccExternalVariables::FREQREF);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<RepccSignalInputs::ir>())
        {
          ws_indices_[IR] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepccSignalInputs::ii>())
        {
          ws_indices_[II] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepccSignalInputs::p>())
        {
          ws_indices_[PMW] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepccSignalInputs::q>())
        {
          ws_indices_[QMV] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepccSignalInputs::freq>())
        {
          ws_indices_[FREQ] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepccSignalInputs::vaux>())
        {
          ws_indices_[VAUX] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepccSignalInputs::qaux>())
        {
          ws_indices_[QAUX] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepccSignalInputs::paux>())
        {
          ws_indices_[PAUX] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepccSignalInputs::vref>())
        {
          ws_indices_[VREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepccSignalInputs::qref>())
        {
          ws_indices_[QREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepccSignalInputs::qpratio>())
        {
          ws_indices_[QPRATIO] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepccSignalInputs::pref>())
        {
          ws_indices_[PREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepccSignalInputs::freqref>())
        {
          ws_indices_[FREQREF] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Repcc<scalar_type, index_type>::evaluateResidual()
      {
        const auto IR      = static_cast<size_t>(RepccExternalVariables::IR);
        const auto II      = static_cast<size_t>(RepccExternalVariables::II);
        const auto PMW     = static_cast<size_t>(RepccExternalVariables::PMW);
        const auto QMV     = static_cast<size_t>(RepccExternalVariables::QMV);
        const auto FREQ    = static_cast<size_t>(RepccExternalVariables::FREQ);
        const auto VAUX    = static_cast<size_t>(RepccExternalVariables::VAUX);
        const auto QAUX    = static_cast<size_t>(RepccExternalVariables::QAUX);
        const auto PAUX    = static_cast<size_t>(RepccExternalVariables::PAUX);
        const auto VREF    = static_cast<size_t>(RepccExternalVariables::VREF);
        const auto QREF    = static_cast<size_t>(RepccExternalVariables::QREF);
        const auto QPRATIO = static_cast<size_t>(RepccExternalVariables::QPRATIO);
        const auto PREF    = static_cast<size_t>(RepccExternalVariables::PREF);
        const auto FREQREF = static_cast<size_t>(RepccExternalVariables::FREQREF);

        auto* ws = ws_.getData();

        ws[IR]      = ir_set_;
        ws[II]      = ii_set_;
        ws[PMW]     = pmw_set_;
        ws[QMV]     = qmv_set_;
        ws[FREQ]    = freq_set_;
        ws[VAUX]    = vaux_set_;
        ws[QAUX]    = qaux_set_;
        ws[PAUX]    = paux_set_;
        ws[VREF]    = vref_set_;
        ws[QREF]    = qref_set_;
        ws[QPRATIO] = qpratio_set_;
        ws[PREF]    = pref_set_;
        ws[FREQREF] = freqref_set_;

        if (auto port = ports_.in.template get<RepccSignalInputs::ir>())
        {
          ws[IR] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepccSignalInputs::ii>())
        {
          ws[II] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepccSignalInputs::p>())
        {
          ws[PMW] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepccSignalInputs::q>())
        {
          ws[QMV] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepccSignalInputs::freq>())
        {
          ws[FREQ] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepccSignalInputs::vaux>())
        {
          ws[VAUX] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepccSignalInputs::qaux>())
        {
          ws[QAUX] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepccSignalInputs::paux>())
        {
          ws[PAUX] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepccSignalInputs::vref>())
        {
          ws[VREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepccSignalInputs::qref>())
        {
          ws[QREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepccSignalInputs::qpratio>())
        {
          ws[QPRATIO] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepccSignalInputs::pref>())
        {
          ws[PREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepccSignalInputs::freqref>())
        {
          ws[FREQREF] = port.readSignal();
        }

        auto* wb = wb_.getData();
        wb[0]    = Vr();
        wb[1]    = Vi();

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();

        evaluateInternalResidual(y, yp, wb, ws, f);
        f_.setDataUpdated();

        return 0;
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Repcc<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      /**
       * @brief Evaluate the internal residual
       *
       * The body is free of branches so sparse automatic differentiation sees a fixed structure.
       *
       * @param[in] y Internal variables.
       * @param[in] yp Internal derivatives.
       * @param[in] wb Terminal-bus voltage components.
       * @param[in] ws Signal values.
       * @param[out] f Internal residuals.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Repcc<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto VMEAS = static_cast<size_t>(RepccInternalVariables::VMEAS);
        const auto QMEAS = static_cast<size_t>(RepccInternalVariables::QMEAS);
        const auto XPIQ  = static_cast<size_t>(RepccInternalVariables::XPIQ);
        const auto XQLAG = static_cast<size_t>(RepccInternalVariables::XQLAG);
        const auto PMEAS = static_cast<size_t>(RepccInternalVariables::PMEAS);
        const auto XPIP  = static_cast<size_t>(RepccInternalVariables::XPIP);
        const auto PLAG  = static_cast<size_t>(RepccInternalVariables::PLAG);
        const auto QCOMP = static_cast<size_t>(RepccInternalVariables::QCOMP);
        const auto VREG  = static_cast<size_t>(RepccInternalVariables::VREG);
        const auto FMEAS = static_cast<size_t>(RepccInternalVariables::FMEAS);
        const auto PSET  = static_cast<size_t>(RepccInternalVariables::PSET);
        const auto QSET  = static_cast<size_t>(RepccInternalVariables::QSET);
        const auto QRL   = static_cast<size_t>(RepccInternalVariables::QRL);
        const auto QPI   = static_cast<size_t>(RepccInternalVariables::QPI);
        const auto PPI   = static_cast<size_t>(RepccInternalVariables::PPI);
        const auto QEXT  = static_cast<size_t>(RepccInternalVariables::QEXT);
        const auto PEXT  = static_cast<size_t>(RepccInternalVariables::PEXT);

        const auto IR      = static_cast<size_t>(RepccExternalVariables::IR);
        const auto II      = static_cast<size_t>(RepccExternalVariables::II);
        const auto PMW     = static_cast<size_t>(RepccExternalVariables::PMW);
        const auto QMV     = static_cast<size_t>(RepccExternalVariables::QMV);
        const auto FREQ    = static_cast<size_t>(RepccExternalVariables::FREQ);
        const auto VAUX    = static_cast<size_t>(RepccExternalVariables::VAUX);
        const auto QAUX    = static_cast<size_t>(RepccExternalVariables::QAUX);
        const auto PAUX    = static_cast<size_t>(RepccExternalVariables::PAUX);
        const auto VREF    = static_cast<size_t>(RepccExternalVariables::VREF);
        const auto QREF    = static_cast<size_t>(RepccExternalVariables::QREF);
        const auto QPRATIO = static_cast<size_t>(RepccExternalVariables::QPRATIO);
        const auto PREF    = static_cast<size_t>(RepccExternalVariables::PREF);
        const auto FREQREF = static_cast<size_t>(RepccExternalVariables::FREQREF);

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

        const ScalarT ir      = this->toComponentBase(ws[IR]);
        const ScalarT ii      = this->toComponentBase(ws[II]);
        const ScalarT pmw     = this->toComponentBase(ws[PMW]);
        const ScalarT qmv     = this->toComponentBase(ws[QMV]);
        const ScalarT freq    = ws[FREQ];
        const ScalarT vaux    = ws[VAUX];
        const ScalarT qaux    = this->toComponentBase(ws[QAUX]);
        const ScalarT paux    = this->toComponentBase(ws[PAUX]);
        const ScalarT vref    = ws[VREF];
        const ScalarT qref    = this->toComponentBase(ws[QREF]);
        const ScalarT qpratio = ws[QPRATIO];
        const ScalarT pref    = this->toComponentBase(ws[PREF]);
        const ScalarT freqref = ws[FREQREF];

        const ScalarT ec  = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);
        const ScalarT vtr = wb[0];
        const ScalarT vti = wb[1];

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
       * @brief Invert the smooth clamp strictly inside its limits
       *
       * Used only by initialize().
       *
       * @param[in] value Smooth-clamp output strictly between the limits.
       * @param[in] lower Lower limit.
       * @param[in] upper Upper limit.
       * @return Input whose smooth-clamp output equals @p value.
       */
      template <typename scalar_type, typename index_type>
      typename Repcc<scalar_type, index_type>::RealT Repcc<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
      {
        const RealT mu = Math::MU<RealT>;
        return value + (std::log(-std::expm1(-mu * (value - lower))) - std::log(-std::expm1(-mu * (upper - value)))) / mu;
      }

      /**
       * @brief Smooth asymmetric frequency-droop response
       *
       * @param[in] error Frequency error after the deadband.
       * @param[in] down Gain of a negative error.
       * @param[in] up Gain of a positive error.
       * @return Active-power correction.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Repcc<scalar_type, index_type>::droop(ScalarT error, RealT down, RealT up)
      {
        return error * (down + (up - down) * Math::sigmoid(error));
      }

      /**
       * @brief Bisect a bracketed nondecreasing residual to machine rounding
       *
       * Used only by initialize().
       *
       * @param[in] a Lower endpoint.
       * @param[in] b Upper endpoint.
       * @param[in] residual Residual callable.
       * @return The endpoint with the smaller residual magnitude.
       */
      template <typename scalar_type, typename index_type>
      template <typename FuncT>
      typename Repcc<scalar_type, index_type>::RealT Repcc<scalar_type, index_type>::bisect(RealT a, RealT b, FuncT residual)
      {
        while (true)
        {
          const RealT mid = std::midpoint(a, b);
          if (mid <= a || b <= mid)
          {
            break;
          }
          if (residual(mid) <= ZERO<RealT>)
          {
            a = mid;
          }
          else
          {
            b = mid;
          }
        }
        if (std::abs(residual(a)) <= std::abs(residual(b)))
        {
          return a;
        }
        return b;
      }

      /**
       * @brief Invert the smooth offset deadband
       *
       * Used only by initialize().
       *
       * @param[in] value Deadband output.
       * @param[in] lower Lower deadband threshold.
       * @param[in] upper Upper deadband threshold.
       * @return Input whose deadband output equals @p value; the center of the deadband for a zero output.
       */
      template <typename scalar_type, typename index_type>
      typename Repcc<scalar_type, index_type>::RealT Repcc<scalar_type, index_type>::inverseDeadband(RealT value, RealT lower, RealT upper)
      {
        if (std::abs(value) <= static_cast<RealT>(1.0e-12))
        {
          return std::midpoint(lower, upper);
        }
        return bisect(lower - std::abs(value) - ONE<RealT>, upper + std::abs(value) + ONE<RealT>, [=](RealT x)
                      { return Math::deadband2(x, lower, upper) - value; });
      }

      /**
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Repcc<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Repcc");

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
                      { return y_.getData()[static_cast<size_t>(RepccInternalVariables::QEXT)]; });
        monitor_->set(Variable::pext, [this]
                      { return y_.getData()[static_cast<size_t>(RepccInternalVariables::PEXT)]; });
        monitor_->set(Variable::vmeas, [this]
                      { return y_.getData()[static_cast<size_t>(RepccInternalVariables::VMEAS)]; });
        monitor_->set(Variable::vreg, [this]
                      { return y_.getData()[static_cast<size_t>(RepccInternalVariables::VREG)]; });
        monitor_->set(Variable::qmeas, [this]
                      { return y_.getData()[static_cast<size_t>(RepccInternalVariables::QMEAS)]; });
        monitor_->set(Variable::pmeas, [this]
                      { return y_.getData()[static_cast<size_t>(RepccInternalVariables::PMEAS)]; });
        monitor_->set(Variable::fmeas, [this]
                      { return y_.getData()[static_cast<size_t>(RepccInternalVariables::FMEAS)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Repcc<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Repcc: Tfltr, Tfv, Tp, Tlag, Tc, and Tfrq below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Repcc<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tfltr_ < TIME_CONSTANT_MINIMUM || Tfv_ < TIME_CONSTANT_MINIMUM || Tp_ < TIME_CONSTANT_MINIMUM || Tlag_ < TIME_CONSTANT_MINIMUM || Tc_ < TIME_CONSTANT_MINIMUM || Tfrq_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tfltr_ = std::max(Tfltr_, TIME_CONSTANT_MINIMUM);
        Tfv_   = std::max(Tfv_, TIME_CONSTANT_MINIMUM);
        Tp_    = std::max(Tp_, TIME_CONSTANT_MINIMUM);
        Tlag_  = std::max(Tlag_, TIME_CONSTANT_MINIMUM);
        Tc_    = std::max(Tc_, TIME_CONSTANT_MINIMUM);
        Tfrq_  = std::max(Tfrq_, TIME_CONSTANT_MINIMUM);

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

      template <typename scalar_type, typename index_type>
      scalar_type& Repcc<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Repcc<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
