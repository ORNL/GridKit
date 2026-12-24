/**
 * @file Regfmc1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the REGFMC1 converter model.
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
#include <GridKit/Model/PhasorDynamics/Converter/REGFMC1/Regfmc1.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/REGFMC1/Regfmc1Data.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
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
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Regfmc1InternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Regfmc1<scalar_type, index_type>::~Regfmc1()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Regfmc1<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Regfmc1<scalar_type, index_type>::allocate()
      {
        const auto DWM   = static_cast<size_t>(Regfmc1InternalVariables::DWM);
        const auto IR    = static_cast<size_t>(Regfmc1InternalVariables::IR);
        const auto II    = static_cast<size_t>(Regfmc1InternalVariables::II);
        const auto PBR   = static_cast<size_t>(Regfmc1InternalVariables::PBR);
        const auto QBR   = static_cast<size_t>(Regfmc1InternalVariables::QBR);
        const auto VTERM = static_cast<size_t>(Regfmc1InternalVariables::VTERM);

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
        h_.resize(2);
        h_.setToZero();

        const auto signal_size = Utilities::enum_size<Regfmc1ExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Regfmc1SignalOutputs::ir>())
        {
          port.link(&y[IR], &(this->getVariableIndex(static_cast<IdxT>(IR))));
        }
        if (auto port = ports_.out.template get<Regfmc1SignalOutputs::ii>())
        {
          port.link(&y[II], &(this->getVariableIndex(static_cast<IdxT>(II))));
        }
        if (auto port = ports_.out.template get<Regfmc1SignalOutputs::pbranch>())
        {
          port.link(&y[PBR], &(this->getVariableIndex(static_cast<IdxT>(PBR))));
        }
        if (auto port = ports_.out.template get<Regfmc1SignalOutputs::qbranch>())
        {
          port.link(&y[QBR], &(this->getVariableIndex(static_cast<IdxT>(QBR))));
        }
        if (auto port = ports_.out.template get<Regfmc1SignalOutputs::vterm>())
        {
          port.link(&y[VTERM], &(this->getVariableIndex(static_cast<IdxT>(VTERM))));
        }
        if (auto port = ports_.out.template get<Regfmc1SignalOutputs::speed>())
        {
          port.link(&y[DWM], &(this->getVariableIndex(static_cast<IdxT>(DWM))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the REGFMC1 configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Regfmc1<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Regfmc1");

        bus_ports_.verify(checks);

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

        auto check_attached_signal = [&]<Regfmc1SignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Regfmc1SignalInputs::vref>("vref");
        check_attached_signal.template operator()<Regfmc1SignalInputs::wref>("wref");
        check_attached_signal.template operator()<Regfmc1SignalInputs::pcmdgfl>("pcmdgfl");
        check_attached_signal.template operator()<Regfmc1SignalInputs::qcmdgfl>("qcmdgfl");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the terminal current
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Regfmc1<scalar_type, index_type>::initialize()
      {
        const auto DELTA = static_cast<size_t>(Regfmc1InternalVariables::DELTA);
        const auto E     = static_cast<size_t>(Regfmc1InternalVariables::E);
        const auto XD    = static_cast<size_t>(Regfmc1InternalVariables::XD);
        const auto DWM   = static_cast<size_t>(Regfmc1InternalVariables::DWM);
        const auto XE    = static_cast<size_t>(Regfmc1InternalVariables::XE);
        const auto WMEAS = static_cast<size_t>(Regfmc1InternalVariables::WMEAS);
        const auto PINV  = static_cast<size_t>(Regfmc1InternalVariables::PINV);
        const auto WREFM = static_cast<size_t>(Regfmc1InternalVariables::WREFM);
        const auto VREFM = static_cast<size_t>(Regfmc1InternalVariables::VREFM);
        const auto VINV  = static_cast<size_t>(Regfmc1InternalVariables::VINV);
        const auto IQINV = static_cast<size_t>(Regfmc1InternalVariables::IQINV);
        const auto IPCMD = static_cast<size_t>(Regfmc1InternalVariables::IPCMD);
        const auto IQCMD = static_cast<size_t>(Regfmc1InternalVariables::IQCMD);
        const auto IPGFL = static_cast<size_t>(Regfmc1InternalVariables::IPGFL);
        const auto IQGFL = static_cast<size_t>(Regfmc1InternalVariables::IQGFL);
        const auto IR    = static_cast<size_t>(Regfmc1InternalVariables::IR);
        const auto II    = static_cast<size_t>(Regfmc1InternalVariables::II);
        const auto PBR   = static_cast<size_t>(Regfmc1InternalVariables::PBR);
        const auto QBR   = static_cast<size_t>(Regfmc1InternalVariables::QBR);
        const auto VTERM = static_cast<size_t>(Regfmc1InternalVariables::VTERM);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Regfmc1: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT vr = static_cast<RealT>(Vr());
        const RealT vi = static_cast<RealT>(Vi());
        const RealT ec = std::sqrt(vr * vr + vi * vi);
        const RealT ir = ir_;
        const RealT ii = ii_;

        ret = std::isfinite(vr) && std::isfinite(vi) && std::isfinite(ir) && std::isfinite(ii);
        if (!ret)
        {
          Log::error() << "Regfmc1: initial values must be finite\n";
          return 1;
        }

        ret = ec > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Regfmc1: initial bus voltage must be nonzero\n";
          return 1;
        }

        W0_             = TWO<RealT> * std::numbers::pi_v<RealT> * static_cast<RealT>(freq_system_base_);
        const RealT pbr = vr * ir + vi * ii;
        const RealT qbr = vi * ir - vr * ii;
        RealT       iur = this->toComponentBase(ir);
        RealT       iui = this->toComponentBase(ii);
        if (Ilim_ > ZERO<RealT>)
        {
          const RealT limit  = Ilim_ * Ilim_;
          const RealT square = iur * iur + iui * iui;
          ret                = square < limit;
          if (!ret)
          {
            Log::error() << "Regfmc1: initial terminal current exceeds Imax\n";
            return 1;
          }
          if (square > ZERO<RealT>)
          {
            // Square of the unlimited current whose limited value is the terminal current
            const RealT upper   = limit + Math::ramp(ZERO<RealT>) * square / (limit - square);
            const RealT source  = bisect(square, upper, [limit, square](RealT value)
                                        { return value * limit - square * (limit + Math::ramp(value - limit)); });
            iur                *= std::sqrt(source / square);
            iui                *= std::sqrt(source / square);
          }
        }
        const RealT vterm  = ec;
        const RealT vinv   = ec;
        const RealT vrefm  = ec;
        const RealT e      = ec;
        const RealT delta  = std::atan2(vi, vr);
        const RealT pinv   = ZERO<RealT>;
        const RealT iqinv  = ZERO<RealT>;
        const RealT dwm    = ZERO<RealT>;
        const RealT xd     = ZERO<RealT>;
        const RealT wmeas  = ONE<RealT>;
        const RealT xe     = inverseClamp(ZERO<RealT>, DEmin_, DEmax_);
        const RealT ipgfl  = (vr * iur + vi * iui) / ec;
        const RealT iqgfl  = (vi * iur - vr * iui) / ec;
        const RealT ih     = inverseClamp(pprio_ * ipgfl + (ONE<RealT> - pprio_) * iqgfl, -Kf_ * Ilim_, Kf_ * Ilim_);
        const RealT circle = static_cast<RealT>(sqrtramp(static_cast<ScalarT>((Ilim_ - ih) * (Ilim_ + ih))));
        const RealT ipmax  = pprio_ * Kf_ * Ilim_ + (ONE<RealT> - pprio_) * circle;
        const RealT iqmax  = (ONE<RealT> - pprio_) * Kf_ * Ilim_ + pprio_ * circle;

        ret = std::abs(ipgfl) < ipmax && std::abs(iqgfl) < iqmax;
        if (!ret)
        {
          Log::error() << "Regfmc1: initial terminal current is outside the limits of the grid-following branch\n";
          return 1;
        }

        const RealT ipcmd = inverseClamp(ipgfl, -ipmax, ipmax);
        const RealT iqcmd = inverseClamp(iqgfl, -iqmax, iqmax);
        const RealT pgfl  = ipcmd * Math::max(vinv, Vmin_);
        const RealT qgfl  = (iqcmd - Kqv_ * Math::deadband2(Vref0_ - vinv, dbVL1_, dbVH1_)) * Math::max(vinv, Vmin_);

        ret = pgfl > PcmdGFLmin_ && pgfl < PcmdGFLmax_;
        if (!ret)
        {
          Log::error() << "Regfmc1: initial active power is outside PcmdGFLmin and PcmdGFLmax\n";
          return 1;
        }

        ret = qgfl > QcmdGFLmin_ && qgfl < QcmdGFLmax_;
        if (!ret)
        {
          Log::error() << "Regfmc1: initial reactive power is outside QcmdGFLmin and QcmdGFLmax\n";
          return 1;
        }

        RealT speed_error = ZERO<RealT>;
        if (Kw_ > ZERO<RealT>)
        {
          speed_error = inverseClamp(Math::clamp(ZERO<RealT>, DPDmin_, DPDmax_), DPGFMmin_, DPGFMmax_) / Kw_;
        }
        const RealT wrefm = wmeas + speed_error;

        y[DELTA] = delta;
        y[E]     = e;
        y[XD]    = xd;
        y[DWM]   = dwm;
        y[XE]    = xe;
        y[WMEAS] = wmeas;
        y[PINV]  = pinv;
        y[WREFM] = wrefm;
        y[VREFM] = vrefm;
        y[VINV]  = vinv;
        y[IQINV] = iqinv;
        y[IPCMD] = ipcmd;
        y[IQCMD] = iqcmd;
        y[IPGFL] = ipgfl;
        y[IQGFL] = iqgfl;
        y[IR]    = ir;
        y[II]    = ii;
        y[PBR]   = pbr;
        y[QBR]   = qbr;
        y[VTERM] = vterm;

        vref_set_ = vrefm;
        if (auto port = ports_.in.template get<Regfmc1SignalInputs::vref>())
        {
          port.writeValue(vref_set_);
        }
        wref_set_ = wrefm;
        if (auto port = ports_.in.template get<Regfmc1SignalInputs::wref>())
        {
          port.writeValue(wref_set_);
        }
        pcmdgfl_set_ = this->toSystemBase(inverseClamp(pgfl, PcmdGFLmin_, PcmdGFLmax_));
        if (auto port = ports_.in.template get<Regfmc1SignalInputs::pcmdgfl>())
        {
          port.writeValue(pcmdgfl_set_);
        }
        qcmdgfl_set_ = this->toSystemBase(inverseClamp(qgfl, QcmdGFLmin_, QcmdGFLmax_));
        if (auto port = ports_.in.template get<Regfmc1SignalInputs::qcmdgfl>())
        {
          port.writeValue(qcmdgfl_set_);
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
      int Regfmc1<scalar_type, index_type>::tagDifferentiable()
      {
        const auto DELTA = static_cast<size_t>(Regfmc1InternalVariables::DELTA);
        const auto E     = static_cast<size_t>(Regfmc1InternalVariables::E);
        const auto XD    = static_cast<size_t>(Regfmc1InternalVariables::XD);
        const auto DWM   = static_cast<size_t>(Regfmc1InternalVariables::DWM);
        const auto XE    = static_cast<size_t>(Regfmc1InternalVariables::XE);
        const auto WMEAS = static_cast<size_t>(Regfmc1InternalVariables::WMEAS);
        const auto PINV  = static_cast<size_t>(Regfmc1InternalVariables::PINV);
        const auto WREFM = static_cast<size_t>(Regfmc1InternalVariables::WREFM);
        const auto VREFM = static_cast<size_t>(Regfmc1InternalVariables::VREFM);
        const auto VINV  = static_cast<size_t>(Regfmc1InternalVariables::VINV);
        const auto IQINV = static_cast<size_t>(Regfmc1InternalVariables::IQINV);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[DELTA] = true;
        tag_[E]     = true;
        tag_[XD]    = true;
        tag_[DWM]   = true;
        tag_[XE]    = true;
        tag_[WMEAS] = true;
        tag_[PINV]  = true;
        tag_[WREFM] = true;
        tag_[VREFM] = true;
        tag_[VINV]  = true;
        tag_[IQINV] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Regfmc1<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Regfmc1<scalar_type, index_type>::setSignalIndices()
      {
        const auto VREF    = static_cast<size_t>(Regfmc1ExternalVariables::VREF);
        const auto WREF    = static_cast<size_t>(Regfmc1ExternalVariables::WREF);
        const auto PCMDGFL = static_cast<size_t>(Regfmc1ExternalVariables::PCMDGFL);
        const auto QCMDGFL = static_cast<size_t>(Regfmc1ExternalVariables::QCMDGFL);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Regfmc1SignalInputs::vref>())
        {
          ws_indices_[VREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Regfmc1SignalInputs::wref>())
        {
          ws_indices_[WREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Regfmc1SignalInputs::pcmdgfl>())
        {
          ws_indices_[PCMDGFL] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Regfmc1SignalInputs::qcmdgfl>())
        {
          ws_indices_[QCMDGFL] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Regfmc1<scalar_type, index_type>::evaluateResidual()
      {
        const auto VREF    = static_cast<size_t>(Regfmc1ExternalVariables::VREF);
        const auto WREF    = static_cast<size_t>(Regfmc1ExternalVariables::WREF);
        const auto PCMDGFL = static_cast<size_t>(Regfmc1ExternalVariables::PCMDGFL);
        const auto QCMDGFL = static_cast<size_t>(Regfmc1ExternalVariables::QCMDGFL);

        auto* ws = ws_.getData();

        ws[VREF]    = vref_set_;
        ws[WREF]    = wref_set_;
        ws[PCMDGFL] = pcmdgfl_set_;
        ws[QCMDGFL] = qcmdgfl_set_;

        if (auto port = ports_.in.template get<Regfmc1SignalInputs::vref>())
        {
          ws[VREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Regfmc1SignalInputs::wref>())
        {
          ws[WREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Regfmc1SignalInputs::pcmdgfl>())
        {
          ws[PCMDGFL] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Regfmc1SignalInputs::qcmdgfl>())
        {
          ws[QCMDGFL] = port.readSignal();
        }

        auto* wb = wb_.getData();
        wb[0]    = Vr();
        wb[1]    = Vi();

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();

        evaluateInternalResidual(y, yp, wb, ws, f);
        f_.setDataUpdated();

        auto* h = h_.getData();
        evaluateBusResidual(y, yp, wb, h);
        Ir() += h[0];
        Ii() += h[1];
        if (auto bus = bus_ports_.template get<ModelDataT::Buses::bus>(); bus->size() > 0)
        {
          bus->getResidual().setDataUpdated();
        }

        return 0;
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Regfmc1<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Regfmc1<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto DELTA = static_cast<size_t>(Regfmc1InternalVariables::DELTA);
        const auto E     = static_cast<size_t>(Regfmc1InternalVariables::E);
        const auto XD    = static_cast<size_t>(Regfmc1InternalVariables::XD);
        const auto DWM   = static_cast<size_t>(Regfmc1InternalVariables::DWM);
        const auto XE    = static_cast<size_t>(Regfmc1InternalVariables::XE);
        const auto WMEAS = static_cast<size_t>(Regfmc1InternalVariables::WMEAS);
        const auto PINV  = static_cast<size_t>(Regfmc1InternalVariables::PINV);
        const auto WREFM = static_cast<size_t>(Regfmc1InternalVariables::WREFM);
        const auto VREFM = static_cast<size_t>(Regfmc1InternalVariables::VREFM);
        const auto VINV  = static_cast<size_t>(Regfmc1InternalVariables::VINV);
        const auto IQINV = static_cast<size_t>(Regfmc1InternalVariables::IQINV);
        const auto IPCMD = static_cast<size_t>(Regfmc1InternalVariables::IPCMD);
        const auto IQCMD = static_cast<size_t>(Regfmc1InternalVariables::IQCMD);
        const auto IPGFL = static_cast<size_t>(Regfmc1InternalVariables::IPGFL);
        const auto IQGFL = static_cast<size_t>(Regfmc1InternalVariables::IQGFL);
        const auto IR    = static_cast<size_t>(Regfmc1InternalVariables::IR);
        const auto II    = static_cast<size_t>(Regfmc1InternalVariables::II);
        const auto PBR   = static_cast<size_t>(Regfmc1InternalVariables::PBR);
        const auto QBR   = static_cast<size_t>(Regfmc1InternalVariables::QBR);
        const auto VTERM = static_cast<size_t>(Regfmc1InternalVariables::VTERM);

        const auto VREF    = static_cast<size_t>(Regfmc1ExternalVariables::VREF);
        const auto WREF    = static_cast<size_t>(Regfmc1ExternalVariables::WREF);
        const auto PCMDGFL = static_cast<size_t>(Regfmc1ExternalVariables::PCMDGFL);
        const auto QCMDGFL = static_cast<size_t>(Regfmc1ExternalVariables::QCMDGFL);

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
        const ScalarT ir    = y[IR];
        const ScalarT ii    = y[II];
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

        const ScalarT vref    = ws[VREF];
        const ScalarT wref    = ws[WREF];
        const ScalarT pcmdgfl = this->toComponentBase(ws[PCMDGFL]);
        const ScalarT qcmdgfl = this->toComponentBase(ws[QCMDGFL]);

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);
        const ScalarT vr = wb[0];
        const ScalarT vi = wb[1];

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
        f[IPGFL] = -ipgfl + clampMoving(ipcmd, -ipmax, ipmax);
        f[IQGFL] = -iqgfl + clampMoving(iqcmd, -iqmax, iqmax);
        f[IR]    = -this->toComponentBase(ir) + scale * iur;
        f[II]    = -this->toComponentBase(ii) + scale * iui;
        f[PBR]   = -pbr + vr * ir + vi * ii;
        f[QBR]   = -qbr + vi * ir - vr * ii;
        f[VTERM] = -vterm + ec;

        return 0;
      }

      /**
       * @brief Evaluate the terminal-current contribution to the bus
       *
       * @param[in] y Internal variables.
       * @param[in] yp Internal derivatives.
       * @param[in] wb Terminal-bus voltage components.
       * @param[out] h Bus-current contributions on system base.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Regfmc1<scalar_type, index_type>::evaluateBusResidual(
          const ScalarT*                  y,
          [[maybe_unused]] const ScalarT* yp,
          [[maybe_unused]] const ScalarT* wb,
          ScalarT*                        h)
      {
        const auto IR = static_cast<size_t>(Regfmc1InternalVariables::IR);
        const auto II = static_cast<size_t>(Regfmc1InternalVariables::II);

        h[0] = y[IR];
        h[1] = y[II];

        return 0;
      }

      //
      //  Private methods
      //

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
      typename Regfmc1<scalar_type, index_type>::RealT Regfmc1<scalar_type, index_type>::bisect(RealT a, RealT b, FuncT residual)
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
      typename Regfmc1<scalar_type, index_type>::RealT Regfmc1<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
      {
        const RealT mu = Math::MU<RealT>;
        return value + (std::log(-std::expm1(-mu * (value - lower))) - std::log(-std::expm1(-mu * (upper - value)))) / mu;
      }

      /**
       * @brief Smooth clamp between moving limits
       *
       * Math::clamp asserts the order of the limits, which solver iterates can violate at zero current.
       *
       * @param[in] x Argument.
       * @param[in] lower Lower limit.
       * @param[in] upper Upper limit.
       * @return Limited argument.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Regfmc1<scalar_type, index_type>::clampMoving(ScalarT x, ScalarT lower, ScalarT upper)
      {
        return lower + Math::ramp(x - lower) - Math::ramp(x - upper);
      }

      /**
       * @brief Smooth nonnegative square root
       *
       * Differentiable where the current circle closes.
       *
       * @param[in] x Argument.
       * @return Square root of the positive part of @p x.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Regfmc1<scalar_type, index_type>::sqrtramp(ScalarT x)
      {
        const RealT   width  = ONE<RealT> / Math::MU<RealT>;
        const RealT   knee   = static_cast<RealT>(1.0e-6);
        const ScalarT hinged = HALF<RealT> * (x + std::sqrt(x * x + knee * knee));
        return hinged / std::sqrt(hinged + width * width);
      }

      /**
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Regfmc1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Regfmc1");
        const Model::ParameterReader    reader(data, "Regfmc1");

        ir_         = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_         = initial_values.readReal(InitialValue::ii).value_or(ii_);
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
                      { return y_.getData()[static_cast<size_t>(Regfmc1InternalVariables::IR)]; });
        monitor_->set(Variable::ii, [this]
                      { return y_.getData()[static_cast<size_t>(Regfmc1InternalVariables::II)]; });
        monitor_->set(Variable::p, [this]
                      { return y_.getData()[static_cast<size_t>(Regfmc1InternalVariables::PBR)]; });
        monitor_->set(Variable::q, [this]
                      { return y_.getData()[static_cast<size_t>(Regfmc1InternalVariables::QBR)]; });
        monitor_->set(Variable::vterm, [this]
                      { return y_.getData()[static_cast<size_t>(Regfmc1InternalVariables::VTERM)]; });
        monitor_->set(Variable::speed, [this]
                      { return y_.getData()[static_cast<size_t>(Regfmc1InternalVariables::DWM)]; });
        monitor_->set(Variable::delta, [this]
                      { return y_.getData()[static_cast<size_t>(Regfmc1InternalVariables::DELTA)]; });
        monitor_->set(Variable::e, [this]
                      { return y_.getData()[static_cast<size_t>(Regfmc1InternalVariables::E)]; });
        monitor_->set(Variable::ipgfl, [this]
                      { return y_.getData()[static_cast<size_t>(Regfmc1InternalVariables::IPGFL)]; });
        monitor_->set(Variable::iqgfl, [this]
                      { return y_.getData()[static_cast<size_t>(Regfmc1InternalVariables::IQGFL)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Regfmc1<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Regfmc1: TVr, TVSM, Twr, Twm, TVf, TPf, and TIf below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Regfmc1<scalar_type, index_type>::setDerivedParameters()
      {
        if (TVr_ < TIME_CONSTANT_MINIMUM || TVSM_ < TIME_CONSTANT_MINIMUM || Twr_ < TIME_CONSTANT_MINIMUM || Twm_ < TIME_CONSTANT_MINIMUM || TVf_ < TIME_CONSTANT_MINIMUM || TPf_ < TIME_CONSTANT_MINIMUM || TIf_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        TVr_  = std::max(TVr_, TIME_CONSTANT_MINIMUM);
        TVSM_ = std::max(TVSM_, TIME_CONSTANT_MINIMUM);
        Twr_  = std::max(Twr_, TIME_CONSTANT_MINIMUM);
        Twm_  = std::max(Twm_, TIME_CONSTANT_MINIMUM);
        TVf_  = std::max(TVf_, TIME_CONSTANT_MINIMUM);
        TPf_  = std::max(TPf_, TIME_CONSTANT_MINIMUM);
        TIf_  = std::max(TIf_, TIME_CONSTANT_MINIMUM);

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

      template <typename scalar_type, typename index_type>
      scalar_type& Regfmc1<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Regfmc1<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Regfmc1<scalar_type, index_type>::Ir()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Ir();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Regfmc1<scalar_type, index_type>::Ii()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Ii();
      }
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
