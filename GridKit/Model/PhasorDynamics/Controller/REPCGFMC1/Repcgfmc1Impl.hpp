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
#include <numeric>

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
       * Operating-point feasibility is checked by initialize().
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
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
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

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Repcgfmc1: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT vgfm = static_cast<RealT>(y[VGFM]);
        const RealT wgfm = static_cast<RealT>(y[WGFM]);
        const RealT pgfl = static_cast<RealT>(y[PGFL]);
        const RealT qgfl = static_cast<RealT>(y[QGFL]);
        const RealT ec   = static_cast<RealT>(std::sqrt(Vr() * Vr() + Vi() * Vi()));

        if (auto port = ports_.in.template get<Repcgfmc1SignalInputs::p>())
        {
          pmw_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Repcgfmc1SignalInputs::q>())
        {
          qmv_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Repcgfmc1SignalInputs::freq>())
        {
          freq_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Repcgfmc1SignalInputs::vinv>())
        {
          vinv_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Repcgfmc1SignalInputs::paux>())
        {
          paux_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Repcgfmc1SignalInputs::qaux>())
        {
          qaux_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT pmw  = this->toComponentBase(static_cast<RealT>(pmw_set_));
        const RealT qmv  = this->toComponentBase(static_cast<RealT>(qmv_set_));
        const RealT freq = static_cast<RealT>(freq_set_);
        const RealT vinv = static_cast<RealT>(vinv_set_);
        const RealT paux = this->toComponentBase(static_cast<RealT>(paux_set_));
        const RealT qaux = this->toComponentBase(static_cast<RealT>(qaux_set_));

        ret = std::isfinite(vgfm) && std::isfinite(wgfm) && std::isfinite(pgfl) && std::isfinite(qgfl) && std::isfinite(ec) && std::isfinite(pmw) && std::isfinite(qmv) && std::isfinite(freq) && std::isfinite(vinv) && std::isfinite(paux) && std::isfinite(qaux);
        if (!ret)
        {
          Log::error() << "Repcgfmc1: initial values must be finite\n";
          return 1;
        }

        ret = ec > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Repcgfmc1: initial bus voltage must be nonzero\n";
          return 1;
        }

        W0_               = TWO<RealT> * std::numbers::pi_v<RealT> * static_cast<RealT>(freq_system_base_);
        const RealT vsite = ec;

        ret = vsite > Vfth_;
        if (!ret)
        {
          Log::error() << "Repcgfmc1: initial site voltage is below Vfth\n";
          return 1;
        }

        const RealT vim   = vinv;
        const RealT vloc  = vim;
        const RealT pmeas = pmw;
        const RealT qmeas = qmv;
        const RealT fmeas = freq - Tfrq_ / W0_ * inverseClamp(ZERO<RealT>, W0_ * FRmin_, W0_ * FRmax_);
        const RealT fsite = fmeas + std::midpoint(dbfL1_, dbfH1_);
        const RealT dw    = Math::above(vsite, Vfth_) * W0_ * (fsite - fmeas);

        ret = std::abs(Math::clamp(W0_ * fsite - dw, W0_ * Frefmin_, W0_ * Frefmax_) / W0_ - wgfm) <= static_cast<RealT>(1.0e-9);
        if (!ret)
        {
          Log::error() << "Repcgfmc1: initial frequency reference of the grid-forming branch must equal the measured frequency\n";
          return 1;
        }

        const RealT ptarget = pmeas + inverseClamp(ZERO<RealT>, PerrRmin_, PerrRmax_);
        const RealT qtarget = qmeas + inverseClamp(ZERO<RealT>, QerrRmin_, QerrRmax_);

        ret = ptarget > Prefmin_ && ptarget < Prefmax_;
        if (!ret)
        {
          Log::error() << "Repcgfmc1: initial site active power is outside Prefmin and Prefmax\n";
          return 1;
        }

        ret = qtarget > Qrefmin_ && qtarget < Qrefmax_;
        if (!ret)
        {
          Log::error() << "Repcgfmc1: initial site reactive power is outside Qrefmin and Qrefmax\n";
          return 1;
        }

        const RealT ploss = this->toComponentBase(pgfl) - ptarget;
        const RealT qloss = this->toComponentBase(qgfl) - qtarget;
        const RealT ssq   = ptarget * ptarget + qtarget * qtarget;
        Rl_               = Rloss_;
        Xl_               = Xloss_;
        if (Rloss_ <= ZERO<RealT>)
        {
          Rl_ = ZERO<RealT>;
          if (ssq > static_cast<RealT>(1.0e-6))
          {
            Rl_ = ploss / ssq;
          }
        }
        if (Xloss_ <= ZERO<RealT>)
        {
          Xl_ = ZERO<RealT>;
          if (ssq > static_cast<RealT>(1.0e-6))
          {
            Xl_ = qloss / ssq;
          }
        }
        const RealT xip = ploss - Rl_ * ssq;
        const RealT xiq = qloss - Xl_ * ssq;

        ret = xip >= Perrmin_ && xip <= Perrmax_ && xiq >= Qerrmin_ && xiq <= Qerrmax_;
        if (!ret)
        {
          Log::error() << "Repcgfmc1: initial power correction is outside Perrmin and Perrmax or Qerrmin and Qerrmax\n";
          return 1;
        }

        const RealT vre   = vsite + Rl_ * ptarget + Xl_ * qtarget;
        const RealT vimag = Xl_ * ptarget - Rl_ * qtarget;
        const RealT vsel  = vloc + vref_on_ * (std::sqrt(vre * vre + vimag * vimag) - vloc);

        ret = vgfm > Vrefmin_ && vgfm < Vrefmax_;
        if (!ret)
        {
          Log::error() << "Repcgfmc1: initial voltage reference of the grid-forming branch is outside Vrefmin and Vrefmax\n";
          return 1;
        }

        DVerr_           = inverseClamp(vgfm, Vrefmin_, Vrefmax_) - vsel;
        const RealT qsum = inverseClamp(qtarget, Qrefmin_, Qrefmax_) - qaux;

        ret = !VFlag_ || (qsum > Qvcmin_ && qsum < Qvcmax_);
        if (!ret)
        {
          Log::error() << "Repcgfmc1: initial site reactive power is outside Qvcmin and Qvcmax\n";
          return 1;
        }

        RealT error = ZERO<RealT>;
        RealT xiv   = ZERO<RealT>;
        if (VFlag_)
        {
          const RealT control = inverseClamp(qsum, Qvcmin_, Qvcmax_);
          if (Kivc_ > ZERO<RealT>)
          {
            xiv = control - Kpvc_ * Math::deadband2(ZERO<RealT>, dbVSL1_, dbVSH1_);
          }
          else
          {
            error = inverseDeadband(control / Kpvc_, dbVSL1_, dbVSH1_);
          }
        }
        ret = error > Verrmin_ && error < Verrmax_ && xiv >= Qvcmin_ && xiv <= Qvcmax_;
        if (!ret)
        {
          Log::error() << "Repcgfmc1: initial site voltage control is outside its limits\n";
          return 1;
        }
        const RealT xpv    = v_on_ * Kpvc_ * Math::deadband2(error, dbVSL1_, dbVSH1_);
        const RealT pdroop = Math::clamp(ZERO<RealT>, Pfreqmin_, Pfreqmax_);

        y[XIP]     = xip;
        y[XIQ]     = xiq;
        y[XIV]     = xiv;
        y[XPV]     = xpv;
        y[VLOC]    = vloc;
        y[VIM]     = vim;
        y[VSITE]   = vsite;
        y[FMEAS]   = fmeas;
        y[PMEAS]   = pmeas;
        y[QMEAS]   = qmeas;
        y[PTARGET] = ptarget;
        y[QTARGET] = qtarget;

        vref_set_ = vsite + inverseClamp(error, Verrmin_, Verrmax_);
        if (auto port = ports_.in.template get<Repcgfmc1SignalInputs::vref>())
        {
          port.writeValue(vref_set_);
        }
        qref_set_ = this->toSystemBase(qsum);
        if (auto port = ports_.in.template get<Repcgfmc1SignalInputs::qref>())
        {
          port.writeValue(qref_set_);
        }
        pref_set_ = this->toSystemBase(inverseClamp(ptarget, Prefmin_, Prefmax_) - pdroop - paux);
        if (auto port = ports_.in.template get<Repcgfmc1SignalInputs::pref>())
        {
          port.writeValue(pref_set_);
        }
        freqref_set_ = fsite;
        if (auto port = ports_.in.template get<Repcgfmc1SignalInputs::freqref>())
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
       * @brief Set the system variable indices of the connected signal inputs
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

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Repcgfmc1SignalInputs::p>())
        {
          ws_indices_[PMW] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Repcgfmc1SignalInputs::q>())
        {
          ws_indices_[QMV] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Repcgfmc1SignalInputs::freq>())
        {
          ws_indices_[FREQ] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Repcgfmc1SignalInputs::vinv>())
        {
          ws_indices_[VINV] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Repcgfmc1SignalInputs::paux>())
        {
          ws_indices_[PAUX] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Repcgfmc1SignalInputs::qaux>())
        {
          ws_indices_[QAUX] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Repcgfmc1SignalInputs::vref>())
        {
          ws_indices_[VREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Repcgfmc1SignalInputs::qref>())
        {
          ws_indices_[QREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Repcgfmc1SignalInputs::pref>())
        {
          ws_indices_[PREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Repcgfmc1SignalInputs::freqref>())
        {
          ws_indices_[FREQREF] = port.signalVariableIndex();
        }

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

        ws[PMW]     = pmw_set_;
        ws[QMV]     = qmv_set_;
        ws[FREQ]    = freq_set_;
        ws[VINV]    = vinv_set_;
        ws[PAUX]    = paux_set_;
        ws[QAUX]    = qaux_set_;
        ws[VREF]    = vref_set_;
        ws[QREF]    = qref_set_;
        ws[PREF]    = pref_set_;
        ws[FREQREF] = freqref_set_;

        if (auto port = ports_.in.template get<Repcgfmc1SignalInputs::p>())
        {
          ws[PMW] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Repcgfmc1SignalInputs::q>())
        {
          ws[QMV] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Repcgfmc1SignalInputs::freq>())
        {
          ws[FREQ] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Repcgfmc1SignalInputs::vinv>())
        {
          ws[VINV] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Repcgfmc1SignalInputs::paux>())
        {
          ws[PAUX] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Repcgfmc1SignalInputs::qaux>())
        {
          ws[QAUX] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Repcgfmc1SignalInputs::vref>())
        {
          ws[VREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Repcgfmc1SignalInputs::qref>())
        {
          ws[QREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Repcgfmc1SignalInputs::pref>())
        {
          ws[PREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Repcgfmc1SignalInputs::freqref>())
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
      typename Repcgfmc1<scalar_type, index_type>::RealT Repcgfmc1<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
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
      __attribute__((always_inline)) inline scalar_type Repcgfmc1<scalar_type, index_type>::droop(ScalarT error, RealT down, RealT up)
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
      typename Repcgfmc1<scalar_type, index_type>::RealT Repcgfmc1<scalar_type, index_type>::bisect(RealT a, RealT b, FuncT residual)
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
      typename Repcgfmc1<scalar_type, index_type>::RealT Repcgfmc1<scalar_type, index_type>::inverseDeadband(RealT value, RealT lower, RealT upper)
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
      void Repcgfmc1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Repcgfmc1");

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
