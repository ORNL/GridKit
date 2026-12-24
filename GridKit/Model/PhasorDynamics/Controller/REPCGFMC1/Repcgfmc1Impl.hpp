/**
 * @file Repcgfmc1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the REPCGFMC1 plant control model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>
#include <numbers>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REPCGFMC1/Repcgfmc1.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REPCGFMC1/Repcgfmc1Data.hpp>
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
       * @brief Construct a REPCGFMC1 plant control from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Repcgfmc1<scalar_type, index_type>::Repcgfmc1(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Repcgfmc1InternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Repcgfmc1<scalar_type, index_type>::~Repcgfmc1()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Repcgfmc1<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Repcgfmc1<scalar_type, index_type>::allocate()
      {
        const auto VGFM = static_cast<size_t>(Repcgfmc1InternalVariables::VGFM);
        const auto WGFM = static_cast<size_t>(Repcgfmc1InternalVariables::WGFM);
        const auto PGFL = static_cast<size_t>(Repcgfmc1InternalVariables::PGFL);
        const auto QGFL = static_cast<size_t>(Repcgfmc1InternalVariables::QGFL);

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

        const auto signal_size = Utilities::enum_size<Repcgfmc1ExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Repcgfmc1SignalOutputs::vrefgfm>())
        {
          port.link(&y[VGFM], &(this->getVariableIndex(static_cast<IdxT>(VGFM))));
        }
        if (auto port = ports_.out.template get<Repcgfmc1SignalOutputs::wrefgfm>())
        {
          port.link(&y[WGFM], &(this->getVariableIndex(static_cast<IdxT>(WGFM))));
        }
        if (auto port = ports_.out.template get<Repcgfmc1SignalOutputs::pcmdgfl>())
        {
          port.link(&y[PGFL], &(this->getVariableIndex(static_cast<IdxT>(PGFL))));
        }
        if (auto port = ports_.out.template get<Repcgfmc1SignalOutputs::qcmdgfl>())
        {
          port.link(&y[QGFL], &(this->getVariableIndex(static_cast<IdxT>(QGFL))));
        }

        allocated_ = true;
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

        bus_ports_.verify(checks);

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

        auto check_attached_signal = [&]<Repcgfmc1SignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Repcgfmc1SignalInputs::p>("p");
        check_attached_signal.template operator()<Repcgfmc1SignalInputs::q>("q");
        check_attached_signal.template operator()<Repcgfmc1SignalInputs::freq>("freq");
        check_attached_signal.template operator()<Repcgfmc1SignalInputs::vinv>("vinv");
        check_attached_signal.template operator()<Repcgfmc1SignalInputs::paux>("paux");
        check_attached_signal.template operator()<Repcgfmc1SignalInputs::qaux>("qaux");
        check_attached_signal.template operator()<Repcgfmc1SignalInputs::vref>("vref");
        check_attached_signal.template operator()<Repcgfmc1SignalInputs::qref>("qref");
        check_attached_signal.template operator()<Repcgfmc1SignalInputs::pref>("pref");
        check_attached_signal.template operator()<Repcgfmc1SignalInputs::freqref>("freqref");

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
        const auto VGFM    = static_cast<size_t>(Repcgfmc1InternalVariables::VGFM);
        const auto WGFM    = static_cast<size_t>(Repcgfmc1InternalVariables::WGFM);
        const auto PGFL    = static_cast<size_t>(Repcgfmc1InternalVariables::PGFL);
        const auto QGFL    = static_cast<size_t>(Repcgfmc1InternalVariables::QGFL);
        const auto XIP     = static_cast<size_t>(Repcgfmc1InternalVariables::XIP);
        const auto XIQ     = static_cast<size_t>(Repcgfmc1InternalVariables::XIQ);
        const auto XIV     = static_cast<size_t>(Repcgfmc1InternalVariables::XIV);
        const auto XPV     = static_cast<size_t>(Repcgfmc1InternalVariables::XPV);
        const auto VLOC    = static_cast<size_t>(Repcgfmc1InternalVariables::VLOC);
        const auto VIM     = static_cast<size_t>(Repcgfmc1InternalVariables::VIM);
        const auto VSITE   = static_cast<size_t>(Repcgfmc1InternalVariables::VSITE);
        const auto FMEAS   = static_cast<size_t>(Repcgfmc1InternalVariables::FMEAS);
        const auto PMEAS   = static_cast<size_t>(Repcgfmc1InternalVariables::PMEAS);
        const auto QMEAS   = static_cast<size_t>(Repcgfmc1InternalVariables::QMEAS);
        const auto PTARGET = static_cast<size_t>(Repcgfmc1InternalVariables::PTARGET);
        const auto QTARGET = static_cast<size_t>(Repcgfmc1InternalVariables::QTARGET);

        if (!this->verifyAndLog())
        {
          Log::error() << "Repcgfmc1: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const ScalarT ec = std::sqrt(Vr() * Vr() + Vi() * Vi());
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

        ports_.in.template get<Repcgfmc1SignalInputs::p>().writeValue(ScalarT{p_});
        ports_.in.template get<Repcgfmc1SignalInputs::q>().writeValue(ScalarT{q_});
        ports_.in.template get<Repcgfmc1SignalInputs::freq>().writeValue(ScalarT{freq_});
        ports_.in.template get<Repcgfmc1SignalInputs::vinv>().writeValue(ScalarT{vinv_});
        ports_.in.template get<Repcgfmc1SignalInputs::paux>().writeValue(ScalarT{paux_});
        ports_.in.template get<Repcgfmc1SignalInputs::qaux>().writeValue(ScalarT{qaux_});
        ports_.in.template get<Repcgfmc1SignalInputs::vref>().writeValue(ScalarT{vref_});
        ports_.in.template get<Repcgfmc1SignalInputs::qref>().writeValue(ScalarT{qref_});
        ports_.in.template get<Repcgfmc1SignalInputs::pref>().writeValue(ScalarT{pref_});
        ports_.in.template get<Repcgfmc1SignalInputs::freqref>().writeValue(ScalarT{freqref_});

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
        const auto VGFM  = static_cast<size_t>(Repcgfmc1InternalVariables::VGFM);
        const auto WGFM  = static_cast<size_t>(Repcgfmc1InternalVariables::WGFM);
        const auto PGFL  = static_cast<size_t>(Repcgfmc1InternalVariables::PGFL);
        const auto QGFL  = static_cast<size_t>(Repcgfmc1InternalVariables::QGFL);
        const auto XIP   = static_cast<size_t>(Repcgfmc1InternalVariables::XIP);
        const auto XIQ   = static_cast<size_t>(Repcgfmc1InternalVariables::XIQ);
        const auto XIV   = static_cast<size_t>(Repcgfmc1InternalVariables::XIV);
        const auto XPV   = static_cast<size_t>(Repcgfmc1InternalVariables::XPV);
        const auto VLOC  = static_cast<size_t>(Repcgfmc1InternalVariables::VLOC);
        const auto VIM   = static_cast<size_t>(Repcgfmc1InternalVariables::VIM);
        const auto VSITE = static_cast<size_t>(Repcgfmc1InternalVariables::VSITE);
        const auto FMEAS = static_cast<size_t>(Repcgfmc1InternalVariables::FMEAS);
        const auto PMEAS = static_cast<size_t>(Repcgfmc1InternalVariables::PMEAS);
        const auto QMEAS = static_cast<size_t>(Repcgfmc1InternalVariables::QMEAS);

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

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Repcgfmc1<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Repcgfmc1<scalar_type, index_type>::setSignalIndices()
      {
        const auto PMW     = static_cast<size_t>(Repcgfmc1ExternalVariables::PMW);
        const auto QMV     = static_cast<size_t>(Repcgfmc1ExternalVariables::QMV);
        const auto FREQ    = static_cast<size_t>(Repcgfmc1ExternalVariables::FREQ);
        const auto VINV    = static_cast<size_t>(Repcgfmc1ExternalVariables::VINV);
        const auto PAUX    = static_cast<size_t>(Repcgfmc1ExternalVariables::PAUX);
        const auto QAUX    = static_cast<size_t>(Repcgfmc1ExternalVariables::QAUX);
        const auto VREF    = static_cast<size_t>(Repcgfmc1ExternalVariables::VREF);
        const auto QREF    = static_cast<size_t>(Repcgfmc1ExternalVariables::QREF);
        const auto PREF    = static_cast<size_t>(Repcgfmc1ExternalVariables::PREF);
        const auto FREQREF = static_cast<size_t>(Repcgfmc1ExternalVariables::FREQREF);

        ws_indices_[PMW]     = ports_.in.template get<Repcgfmc1SignalInputs::p>().signalVariableIndex();
        ws_indices_[QMV]     = ports_.in.template get<Repcgfmc1SignalInputs::q>().signalVariableIndex();
        ws_indices_[FREQ]    = ports_.in.template get<Repcgfmc1SignalInputs::freq>().signalVariableIndex();
        ws_indices_[VINV]    = ports_.in.template get<Repcgfmc1SignalInputs::vinv>().signalVariableIndex();
        ws_indices_[PAUX]    = ports_.in.template get<Repcgfmc1SignalInputs::paux>().signalVariableIndex();
        ws_indices_[QAUX]    = ports_.in.template get<Repcgfmc1SignalInputs::qaux>().signalVariableIndex();
        ws_indices_[VREF]    = ports_.in.template get<Repcgfmc1SignalInputs::vref>().signalVariableIndex();
        ws_indices_[QREF]    = ports_.in.template get<Repcgfmc1SignalInputs::qref>().signalVariableIndex();
        ws_indices_[PREF]    = ports_.in.template get<Repcgfmc1SignalInputs::pref>().signalVariableIndex();
        ws_indices_[FREQREF] = ports_.in.template get<Repcgfmc1SignalInputs::freqref>().signalVariableIndex();

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Repcgfmc1<scalar_type, index_type>::evaluateResidual()
      {
        const auto PMW     = static_cast<size_t>(Repcgfmc1ExternalVariables::PMW);
        const auto QMV     = static_cast<size_t>(Repcgfmc1ExternalVariables::QMV);
        const auto FREQ    = static_cast<size_t>(Repcgfmc1ExternalVariables::FREQ);
        const auto VINV    = static_cast<size_t>(Repcgfmc1ExternalVariables::VINV);
        const auto PAUX    = static_cast<size_t>(Repcgfmc1ExternalVariables::PAUX);
        const auto QAUX    = static_cast<size_t>(Repcgfmc1ExternalVariables::QAUX);
        const auto VREF    = static_cast<size_t>(Repcgfmc1ExternalVariables::VREF);
        const auto QREF    = static_cast<size_t>(Repcgfmc1ExternalVariables::QREF);
        const auto PREF    = static_cast<size_t>(Repcgfmc1ExternalVariables::PREF);
        const auto FREQREF = static_cast<size_t>(Repcgfmc1ExternalVariables::FREQREF);

        auto* ws = ws_.getData();

        ws[PMW]     = ports_.in.template get<Repcgfmc1SignalInputs::p>().readSignal();
        ws[QMV]     = ports_.in.template get<Repcgfmc1SignalInputs::q>().readSignal();
        ws[FREQ]    = ports_.in.template get<Repcgfmc1SignalInputs::freq>().readSignal();
        ws[VINV]    = ports_.in.template get<Repcgfmc1SignalInputs::vinv>().readSignal();
        ws[PAUX]    = ports_.in.template get<Repcgfmc1SignalInputs::paux>().readSignal();
        ws[QAUX]    = ports_.in.template get<Repcgfmc1SignalInputs::qaux>().readSignal();
        ws[VREF]    = ports_.in.template get<Repcgfmc1SignalInputs::vref>().readSignal();
        ws[QREF]    = ports_.in.template get<Repcgfmc1SignalInputs::qref>().readSignal();
        ws[PREF]    = ports_.in.template get<Repcgfmc1SignalInputs::pref>().readSignal();
        ws[FREQREF] = ports_.in.template get<Repcgfmc1SignalInputs::freqref>().readSignal();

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
      const Model::VariableMonitorBase* Repcgfmc1<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Repcgfmc1<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto VGFM    = static_cast<size_t>(Repcgfmc1InternalVariables::VGFM);
        const auto WGFM    = static_cast<size_t>(Repcgfmc1InternalVariables::WGFM);
        const auto PGFL    = static_cast<size_t>(Repcgfmc1InternalVariables::PGFL);
        const auto QGFL    = static_cast<size_t>(Repcgfmc1InternalVariables::QGFL);
        const auto XIP     = static_cast<size_t>(Repcgfmc1InternalVariables::XIP);
        const auto XIQ     = static_cast<size_t>(Repcgfmc1InternalVariables::XIQ);
        const auto XIV     = static_cast<size_t>(Repcgfmc1InternalVariables::XIV);
        const auto XPV     = static_cast<size_t>(Repcgfmc1InternalVariables::XPV);
        const auto VLOC    = static_cast<size_t>(Repcgfmc1InternalVariables::VLOC);
        const auto VIM     = static_cast<size_t>(Repcgfmc1InternalVariables::VIM);
        const auto VSITE   = static_cast<size_t>(Repcgfmc1InternalVariables::VSITE);
        const auto FMEAS   = static_cast<size_t>(Repcgfmc1InternalVariables::FMEAS);
        const auto PMEAS   = static_cast<size_t>(Repcgfmc1InternalVariables::PMEAS);
        const auto QMEAS   = static_cast<size_t>(Repcgfmc1InternalVariables::QMEAS);
        const auto PTARGET = static_cast<size_t>(Repcgfmc1InternalVariables::PTARGET);
        const auto QTARGET = static_cast<size_t>(Repcgfmc1InternalVariables::QTARGET);

        const auto PMW     = static_cast<size_t>(Repcgfmc1ExternalVariables::PMW);
        const auto QMV     = static_cast<size_t>(Repcgfmc1ExternalVariables::QMV);
        const auto FREQ    = static_cast<size_t>(Repcgfmc1ExternalVariables::FREQ);
        const auto VINV    = static_cast<size_t>(Repcgfmc1ExternalVariables::VINV);
        const auto PAUX    = static_cast<size_t>(Repcgfmc1ExternalVariables::PAUX);
        const auto QAUX    = static_cast<size_t>(Repcgfmc1ExternalVariables::QAUX);
        const auto VREF    = static_cast<size_t>(Repcgfmc1ExternalVariables::VREF);
        const auto QREF    = static_cast<size_t>(Repcgfmc1ExternalVariables::QREF);
        const auto PREF    = static_cast<size_t>(Repcgfmc1ExternalVariables::PREF);
        const auto FREQREF = static_cast<size_t>(Repcgfmc1ExternalVariables::FREQREF);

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

        const ScalarT pmw     = this->toComponentBase(ws[PMW]);
        const ScalarT qmv     = this->toComponentBase(ws[QMV]);
        const ScalarT freq    = ws[FREQ];
        const ScalarT vinv    = ws[VINV];
        const ScalarT paux    = this->toComponentBase(ws[PAUX]);
        const ScalarT qaux    = this->toComponentBase(ws[QAUX]);
        const ScalarT vref    = ws[VREF];
        const ScalarT qref    = this->toComponentBase(ws[QREF]);
        const ScalarT pref    = this->toComponentBase(ws[PREF]);
        const ScalarT freqref = ws[FREQREF];

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);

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
       * @brief Smooth asymmetric frequency-droop response
       *
       * @param[in] error Frequency error after the deadband.
       * @param[in] down Gain of a negative error.
       * @param[in] up Gain of a positive error.
       * @return Active-power correction.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Repcgfmc1<scalar_type, index_type>::droop(ScalarT error, RealT down, RealT up)
      {
        return error * (down + (up - down) * Math::sigmoid(error));
      }

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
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

        vrefgfm_ = initial_values.readReal(InitialValue::vrefgfm).value_or(vrefgfm_);
        wrefgfm_ = initial_values.readReal(InitialValue::wrefgfm).value_or(wrefgfm_);
        pcmdgfl_ = initial_values.readReal(InitialValue::pcmdgfl).value_or(pcmdgfl_);
        qcmdgfl_ = initial_values.readReal(InitialValue::qcmdgfl).value_or(qcmdgfl_);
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
                      { return y_.getData()[static_cast<size_t>(Repcgfmc1InternalVariables::VGFM)]; });
        monitor_->set(Variable::wrefgfm, [this]
                      { return y_.getData()[static_cast<size_t>(Repcgfmc1InternalVariables::WGFM)]; });
        monitor_->set(Variable::pcmdgfl, [this]
                      { return y_.getData()[static_cast<size_t>(Repcgfmc1InternalVariables::PGFL)]; });
        monitor_->set(Variable::qcmdgfl, [this]
                      { return y_.getData()[static_cast<size_t>(Repcgfmc1InternalVariables::QGFL)]; });
        monitor_->set(Variable::ptarget, [this]
                      { return y_.getData()[static_cast<size_t>(Repcgfmc1InternalVariables::PTARGET)]; });
        monitor_->set(Variable::qtarget, [this]
                      { return y_.getData()[static_cast<size_t>(Repcgfmc1InternalVariables::QTARGET)]; });
        monitor_->set(Variable::vsite, [this]
                      { return y_.getData()[static_cast<size_t>(Repcgfmc1InternalVariables::VSITE)]; });
        monitor_->set(Variable::fmeas, [this]
                      { return y_.getData()[static_cast<size_t>(Repcgfmc1InternalVariables::FMEAS)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Repcgfmc1<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Repcgfmc1: Tfrq, Tfref, TVmeas, TVlag, TVref, TPmeas, TPlag, TQmeas, TQlag, and Tvc below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Repcgfmc1<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tfrq_ < TIME_CONSTANT_MINIMUM || Tfref_ < TIME_CONSTANT_MINIMUM || TVmeas_ < TIME_CONSTANT_MINIMUM || TVlag_ < TIME_CONSTANT_MINIMUM || TVref_ < TIME_CONSTANT_MINIMUM || TPmeas_ < TIME_CONSTANT_MINIMUM || TPlag_ < TIME_CONSTANT_MINIMUM || TQmeas_ < TIME_CONSTANT_MINIMUM || TQlag_ < TIME_CONSTANT_MINIMUM || Tvc_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tfrq_   = std::max(Tfrq_, TIME_CONSTANT_MINIMUM);
        Tfref_  = std::max(Tfref_, TIME_CONSTANT_MINIMUM);
        TVmeas_ = std::max(TVmeas_, TIME_CONSTANT_MINIMUM);
        TVlag_  = std::max(TVlag_, TIME_CONSTANT_MINIMUM);
        TVref_  = std::max(TVref_, TIME_CONSTANT_MINIMUM);
        TPmeas_ = std::max(TPmeas_, TIME_CONSTANT_MINIMUM);
        TPlag_  = std::max(TPlag_, TIME_CONSTANT_MINIMUM);
        TQmeas_ = std::max(TQmeas_, TIME_CONSTANT_MINIMUM);
        TQlag_  = std::max(TQlag_, TIME_CONSTANT_MINIMUM);
        Tvc_    = std::max(Tvc_, TIME_CONSTANT_MINIMUM);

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

      template <typename scalar_type, typename index_type>
      scalar_type& Repcgfmc1<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Repcgfmc1<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
