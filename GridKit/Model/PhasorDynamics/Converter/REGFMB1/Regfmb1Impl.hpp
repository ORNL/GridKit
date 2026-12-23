/**
 * @file Regfmb1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the REGFMB1 converter model.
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
#include <GridKit/Model/PhasorDynamics/Converter/REGFMB1/Regfmb1.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/REGFMB1/Regfmb1Data.hpp>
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
       * @brief Construct a REGFMB1 converter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Regfmb1<scalar_type, index_type>::Regfmb1(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Regfmb1InternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Regfmb1<scalar_type, index_type>::~Regfmb1()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Regfmb1<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Regfmb1<scalar_type, index_type>::allocate()
      {
        const auto OMEGA = static_cast<size_t>(Regfmb1InternalVariables::OMEGA);
        const auto IR    = static_cast<size_t>(Regfmb1InternalVariables::IR);
        const auto II    = static_cast<size_t>(Regfmb1InternalVariables::II);
        const auto PBR   = static_cast<size_t>(Regfmb1InternalVariables::PBR);
        const auto QBR   = static_cast<size_t>(Regfmb1InternalVariables::QBR);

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

        const auto signal_size = Utilities::enum_size<Regfmb1ExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Regfmb1SignalOutputs::speed>())
        {
          port.link(&y[OMEGA], &(this->getVariableIndex(static_cast<IdxT>(OMEGA))));
        }
        if (auto port = ports_.out.template get<Regfmb1SignalOutputs::ir>())
        {
          port.link(&y[IR], &(this->getVariableIndex(static_cast<IdxT>(IR))));
        }
        if (auto port = ports_.out.template get<Regfmb1SignalOutputs::ii>())
        {
          port.link(&y[II], &(this->getVariableIndex(static_cast<IdxT>(II))));
        }
        if (auto port = ports_.out.template get<Regfmb1SignalOutputs::pbranch>())
        {
          port.link(&y[PBR], &(this->getVariableIndex(static_cast<IdxT>(PBR))));
        }
        if (auto port = ports_.out.template get<Regfmb1SignalOutputs::qbranch>())
        {
          port.link(&y[QBR], &(this->getVariableIndex(static_cast<IdxT>(QBR))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the REGFMB1 configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Regfmb1<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Regfmb1");

        bus_ports_.verify(checks);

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

        auto check_attached_signal = [&]<Regfmb1SignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Regfmb1SignalInputs::wref>("wref");
        check_attached_signal.template operator()<Regfmb1SignalInputs::pref>("pref");
        check_attached_signal.template operator()<Regfmb1SignalInputs::vref>("vref");
        check_attached_signal.template operator()<Regfmb1SignalInputs::qref>("qref");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the terminal current
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Regfmb1<scalar_type, index_type>::initialize()
      {
        const auto DIT   = static_cast<size_t>(Regfmb1InternalVariables::DIT);
        const auto XE    = static_cast<size_t>(Regfmb1InternalVariables::XE);
        const auto XD    = static_cast<size_t>(Regfmb1InternalVariables::XD);
        const auto OMEGA = static_cast<size_t>(Regfmb1InternalVariables::OMEGA);
        const auto PD    = static_cast<size_t>(Regfmb1InternalVariables::PD);
        const auto VM    = static_cast<size_t>(Regfmb1InternalVariables::VM);
        const auto PM    = static_cast<size_t>(Regfmb1InternalVariables::PM);
        const auto QM    = static_cast<size_t>(Regfmb1InternalVariables::QM);
        const auto IDM   = static_cast<size_t>(Regfmb1InternalVariables::IDM);
        const auto IQM   = static_cast<size_t>(Regfmb1InternalVariables::IQM);
        const auto DHI   = static_cast<size_t>(Regfmb1InternalVariables::DHI);
        const auto DLO   = static_cast<size_t>(Regfmb1InternalVariables::DLO);
        const auto XPLL  = static_cast<size_t>(Regfmb1InternalVariables::XPLL);
        const auto DPLL  = static_cast<size_t>(Regfmb1InternalVariables::DPLL);
        const auto OMPLL = static_cast<size_t>(Regfmb1InternalVariables::OMPLL);
        const auto IREM  = static_cast<size_t>(Regfmb1InternalVariables::IREM);
        const auto EMIN  = static_cast<size_t>(Regfmb1InternalVariables::EMIN);
        const auto EMAX  = static_cast<size_t>(Regfmb1InternalVariables::EMAX);
        const auto E     = static_cast<size_t>(Regfmb1InternalVariables::E);
        const auto IR    = static_cast<size_t>(Regfmb1InternalVariables::IR);
        const auto II    = static_cast<size_t>(Regfmb1InternalVariables::II);
        const auto PBR   = static_cast<size_t>(Regfmb1InternalVariables::PBR);
        const auto QBR   = static_cast<size_t>(Regfmb1InternalVariables::QBR);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Regfmb1: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT vr = static_cast<RealT>(Vr());
        const RealT vi = static_cast<RealT>(Vi());
        const RealT ec = std::sqrt(vr * vr + vi * vi);
        const RealT ir = ir_;
        const RealT ii = ii_;

        if (auto port = ports_.in.template get<Regfmb1SignalInputs::wref>())
        {
          wref_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT wref = static_cast<RealT>(wref_set_);

        ret = std::isfinite(vr) && std::isfinite(vi) && std::isfinite(ir) && std::isfinite(ii) && std::isfinite(wref);
        if (!ret)
        {
          Log::error() << "Regfmb1: initial values must be finite\n";
          return 1;
        }

        ret = ec > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Regfmb1: initial bus voltage must be nonzero\n";
          return 1;
        }

        W0_             = TWO<RealT> * std::numbers::pi_v<RealT> * static_cast<RealT>(freq_system_base_);
        const RealT pbr = vr * ir + vi * ii;
        const RealT qbr = vi * ir - vr * ii;
        const RealT pm  = this->toComponentBase(pbr);
        const RealT qm  = this->toComponentBase(qbr);
        const RealT vm  = ec;
        const RealT idm = pm / ec;
        const RealT iqm = qm / ec;

        ret = std::abs(iqm + pprio_ * (idm - iqm)) < Iss_;
        if (!ret)
        {
          Log::error() << "Regfmb1: initial current on the priority axis exceeds the steady-state limit\n";
          return 1;
        }

        const RealT iother = Math::clamp(iqm + pprio_ * (idm - iqm), -Iss_, Iss_);
        const RealT irem   = std::sqrt(Math::max(Iss_ * Iss_ - iother * iother, ZERO<RealT>));
        const RealT idmax  = irem + pprio_ * (Iprio_ - irem);
        const RealT iqmax  = Iprio_ + pprio_ * (irem - Iprio_);

        ret = idm < idmax && idm > -Ke_ * idmax;
        if (!ret)
        {
          Log::error() << "Regfmb1: initial active current is outside the steady-state limits\n";
          return 1;
        }

        const RealT emin = std::sqrt((vm - iqmax * Xe_) * (vm - iqmax * Xe_) + idm * idm * Xe_ * Xe_);
        const RealT emax = std::sqrt((vm + iqmax * Xe_) * (vm + iqmax * Xe_) + idm * idm * Xe_ * Xe_);
        RealT       iur  = this->toComponentBase(ir);
        RealT       iui  = this->toComponentBase(ii);
        if (Ifaultmax_ > ZERO<RealT>)
        {
          const RealT limit  = Ifaultmax_ * Ifaultmax_;
          const RealT square = iur * iur + iui * iui;
          ret                = square < limit;
          if (!ret)
          {
            Log::error() << "Regfmb1: initial terminal current exceeds Ifaultmax\n";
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
        const RealT er = vr + Re_ * iur - Xe_ * iui;
        const RealT ei = vi + Xe_ * iur + Re_ * iui;
        const RealT e  = std::sqrt(er * er + ei * ei);

        ret = e > emin && e < emax;
        if (!ret)
        {
          Log::error() << "Regfmb1: initial internal voltage is outside the limits\n";
          return 1;
        }

        const RealT xe = inverseMax(inverseMin(e, emax, ONE<RealT>), emin, ONE<RealT>);

        ret = xe > emin + TIME_CONSTANT_MINIMUM && xe < emax - TIME_CONSTANT_MINIMUM;
        if (!ret)
        {
          Log::error() << "Regfmb1: initial voltage-controller state is outside the limits\n";
          return 1;
        }

        const RealT dpll  = std::atan2(vi, vr);
        const RealT dit   = std::atan2(ei * vr - er * vi, er * vr + ei * vi);
        const RealT ompll = ZERO<RealT>;
        const RealT omega = ZERO<RealT>;
        const RealT xd    = ZERO<RealT>;
        const RealT xpll  = inverseClamp(ZERO<RealT>, W0_ * DwPLLmin_, W0_ * DwPLLmax_) / W0_;
        const RealT pd    = (ONE<RealT> - wref) / mp_;
        const RealT dhi   = Dmax_ - TIME_CONSTANT_MINIMUM * RI_ * inverseMin(ZERO<RealT>, idmax - idm, ONE<RealT>);
        const RealT dlo   = -Dmax_ - TIME_CONSTANT_MINIMUM * RI_ * inverseMax(ZERO<RealT>, -Ke_ * idmax - idm, ONE<RealT>);

        ret = dit > storage_on_ * dlo + TIME_CONSTANT_MINIMUM && dit < dhi - TIME_CONSTANT_MINIMUM;
        if (!ret)
        {
          Log::error() << "Regfmb1: initial angle is outside the limits\n";
          return 1;
        }

        const RealT qset = qref_on_ * qm;

        y[DIT]   = dit;
        y[XE]    = xe;
        y[XD]    = xd;
        y[OMEGA] = omega;
        y[PD]    = pd;
        y[VM]    = vm;
        y[PM]    = pm;
        y[QM]    = qm;
        y[IDM]   = idm;
        y[IQM]   = iqm;
        y[DHI]   = dhi;
        y[DLO]   = dlo;
        y[XPLL]  = xpll;
        y[DPLL]  = dpll;
        y[OMPLL] = ompll;
        y[IREM]  = irem;
        y[EMIN]  = emin;
        y[EMAX]  = emax;
        y[E]     = e;
        y[IR]    = ir;
        y[II]    = ii;
        y[PBR]   = pbr;
        y[QBR]   = qbr;

        pref_set_ = this->toSystemBase(pm + droop_on_ * pd);
        if (auto port = ports_.in.template get<Regfmb1SignalInputs::pref>())
        {
          port.writeValue(pref_set_);
        }
        qref_set_ = this->toSystemBase(qset);
        if (auto port = ports_.in.template get<Regfmb1SignalInputs::qref>())
        {
          port.writeValue(qref_set_);
        }
        vref_set_ = vm - mq_ * (qset - qm - vdrp_on_ * (iqm - qm));
        if (auto port = ports_.in.template get<Regfmb1SignalInputs::vref>())
        {
          port.writeValue(vref_set_);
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
      int Regfmb1<scalar_type, index_type>::tagDifferentiable()
      {
        const auto DIT   = static_cast<size_t>(Regfmb1InternalVariables::DIT);
        const auto XE    = static_cast<size_t>(Regfmb1InternalVariables::XE);
        const auto XD    = static_cast<size_t>(Regfmb1InternalVariables::XD);
        const auto OMEGA = static_cast<size_t>(Regfmb1InternalVariables::OMEGA);
        const auto PD    = static_cast<size_t>(Regfmb1InternalVariables::PD);
        const auto VM    = static_cast<size_t>(Regfmb1InternalVariables::VM);
        const auto PM    = static_cast<size_t>(Regfmb1InternalVariables::PM);
        const auto QM    = static_cast<size_t>(Regfmb1InternalVariables::QM);
        const auto IDM   = static_cast<size_t>(Regfmb1InternalVariables::IDM);
        const auto IQM   = static_cast<size_t>(Regfmb1InternalVariables::IQM);
        const auto DHI   = static_cast<size_t>(Regfmb1InternalVariables::DHI);
        const auto DLO   = static_cast<size_t>(Regfmb1InternalVariables::DLO);
        const auto XPLL  = static_cast<size_t>(Regfmb1InternalVariables::XPLL);
        const auto DPLL  = static_cast<size_t>(Regfmb1InternalVariables::DPLL);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[DIT]   = true;
        tag_[XE]    = true;
        tag_[XD]    = true;
        tag_[OMEGA] = true;
        tag_[PD]    = true;
        tag_[VM]    = true;
        tag_[PM]    = true;
        tag_[QM]    = true;
        tag_[IDM]   = true;
        tag_[IQM]   = true;
        tag_[DHI]   = true;
        tag_[DLO]   = true;
        tag_[XPLL]  = true;
        tag_[DPLL]  = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Regfmb1<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Regfmb1<scalar_type, index_type>::setSignalIndices()
      {
        const auto WREF = static_cast<size_t>(Regfmb1ExternalVariables::WREF);
        const auto PREF = static_cast<size_t>(Regfmb1ExternalVariables::PREF);
        const auto VREF = static_cast<size_t>(Regfmb1ExternalVariables::VREF);
        const auto QREF = static_cast<size_t>(Regfmb1ExternalVariables::QREF);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Regfmb1SignalInputs::wref>())
        {
          ws_indices_[WREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Regfmb1SignalInputs::pref>())
        {
          ws_indices_[PREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Regfmb1SignalInputs::vref>())
        {
          ws_indices_[VREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Regfmb1SignalInputs::qref>())
        {
          ws_indices_[QREF] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Regfmb1<scalar_type, index_type>::evaluateResidual()
      {
        const auto WREF = static_cast<size_t>(Regfmb1ExternalVariables::WREF);
        const auto PREF = static_cast<size_t>(Regfmb1ExternalVariables::PREF);
        const auto VREF = static_cast<size_t>(Regfmb1ExternalVariables::VREF);
        const auto QREF = static_cast<size_t>(Regfmb1ExternalVariables::QREF);

        auto* ws = ws_.getData();

        ws[WREF] = wref_set_;
        ws[PREF] = pref_set_;
        ws[VREF] = vref_set_;
        ws[QREF] = qref_set_;

        if (auto port = ports_.in.template get<Regfmb1SignalInputs::wref>())
        {
          ws[WREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Regfmb1SignalInputs::pref>())
        {
          ws[PREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Regfmb1SignalInputs::vref>())
        {
          ws[VREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Regfmb1SignalInputs::qref>())
        {
          ws[QREF] = port.readSignal();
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
      const Model::VariableMonitorBase* Regfmb1<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Regfmb1<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto DIT   = static_cast<size_t>(Regfmb1InternalVariables::DIT);
        const auto XE    = static_cast<size_t>(Regfmb1InternalVariables::XE);
        const auto XD    = static_cast<size_t>(Regfmb1InternalVariables::XD);
        const auto OMEGA = static_cast<size_t>(Regfmb1InternalVariables::OMEGA);
        const auto PD    = static_cast<size_t>(Regfmb1InternalVariables::PD);
        const auto VM    = static_cast<size_t>(Regfmb1InternalVariables::VM);
        const auto PM    = static_cast<size_t>(Regfmb1InternalVariables::PM);
        const auto QM    = static_cast<size_t>(Regfmb1InternalVariables::QM);
        const auto IDM   = static_cast<size_t>(Regfmb1InternalVariables::IDM);
        const auto IQM   = static_cast<size_t>(Regfmb1InternalVariables::IQM);
        const auto DHI   = static_cast<size_t>(Regfmb1InternalVariables::DHI);
        const auto DLO   = static_cast<size_t>(Regfmb1InternalVariables::DLO);
        const auto XPLL  = static_cast<size_t>(Regfmb1InternalVariables::XPLL);
        const auto DPLL  = static_cast<size_t>(Regfmb1InternalVariables::DPLL);
        const auto OMPLL = static_cast<size_t>(Regfmb1InternalVariables::OMPLL);
        const auto IREM  = static_cast<size_t>(Regfmb1InternalVariables::IREM);
        const auto EMIN  = static_cast<size_t>(Regfmb1InternalVariables::EMIN);
        const auto EMAX  = static_cast<size_t>(Regfmb1InternalVariables::EMAX);
        const auto E     = static_cast<size_t>(Regfmb1InternalVariables::E);
        const auto IR    = static_cast<size_t>(Regfmb1InternalVariables::IR);
        const auto II    = static_cast<size_t>(Regfmb1InternalVariables::II);
        const auto PBR   = static_cast<size_t>(Regfmb1InternalVariables::PBR);
        const auto QBR   = static_cast<size_t>(Regfmb1InternalVariables::QBR);

        const auto WREF = static_cast<size_t>(Regfmb1ExternalVariables::WREF);
        const auto PREF = static_cast<size_t>(Regfmb1ExternalVariables::PREF);
        const auto VREF = static_cast<size_t>(Regfmb1ExternalVariables::VREF);
        const auto QREF = static_cast<size_t>(Regfmb1ExternalVariables::QREF);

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
        const ScalarT ir    = y[IR];
        const ScalarT ii    = y[II];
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

        const ScalarT wref = ws[WREF];
        const ScalarT pref = this->toComponentBase(ws[PREF]);
        const ScalarT vref = ws[VREF];
        const ScalarT qref = this->toComponentBase(ws[QREF]);

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);
        const ScalarT vr = wb[0];
        const ScalarT vi = wb[1];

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

        f[DIT]   = -dit_dot + Math::min(Math::max(W0_ * (omega - ompll), (storage_on_ * dlo - dit) / TIME_CONSTANT_MINIMUM), (dhi - dit) / TIME_CONSTANT_MINIMUM);
        f[XE]    = -xe_dot + Math::min(Math::max(kiv_ * (vcmd - vm), (emin - xe) / TIME_CONSTANT_MINIMUM), (emax - xe) / TIME_CONSTANT_MINIMUM);
        f[XD]    = -xd_dot + wD_ * (omega - xd);
        f[OMEGA] = -omega_dot + Math::antiwindup(W0_ * omega, W0_ * accel, W0_ * Dwmin_, W0_ * Dwmax_) / W0_;
        f[PD]    = -pd_dot + ((ONE<RealT> + odrp - wref) / mp_ - pd) / Tp_;
        f[VM]    = -vm_dot + (ec - vm) / TVf_;
        f[PM]    = -pm_dot + (this->toComponentBase(pbr) - pm) / Tpf_;
        f[QM]    = -qm_dot + (this->toComponentBase(qbr) - qm) / TQf_;
        f[IDM]   = -idm_dot + (this->toComponentBase(ir * cosd + ii * sind) - idm) / TIf_;
        f[IQM]   = -iqm_dot + (this->toComponentBase(ir * sind - ii * cosd) - iqm) / TIf_;
        f[DHI]   = -dhi_dot + kI_ * Math::min(Math::max(idmax - idm, -dhi / (TIME_CONSTANT_MINIMUM * RI_)), (Dmax_ - dhi) / (TIME_CONSTANT_MINIMUM * RI_));
        f[DLO]   = -dlo_dot + kI_ * Math::max(Math::min(-Ke_ * idmax - idm, -dlo / (TIME_CONSTANT_MINIMUM * RI_)), (-Dmax_ - dlo) / (TIME_CONSTANT_MINIMUM * RI_));
        f[XPLL]  = -xpll_dot + Math::antiwindup(W0_ * xpll, W0_ * kiPLL_ * vq, W0_ * DwPLLmin_, W0_ * DwPLLmax_) / W0_;
        f[DPLL]  = -dpll_dot + awake * W0_ * ompll;
        f[OMPLL] = -ompll + Math::clamp(W0_ * (kpPLL_ * vq + xpll), W0_ * DwPLLmin_, W0_ * DwPLLmax_) / W0_;
        f[IREM]  = -irem + std::sqrt(Math::max(Iss_ * Iss_ - iother * iother, ZERO<RealT>));
        f[EMIN]  = -emin + std::sqrt((vm - iqmax * Xe_) * (vm - iqmax * Xe_) + idm * idm * Xe_ * Xe_);
        f[EMAX]  = -emax + std::sqrt((vm + iqmax * Xe_) * (vm + iqmax * Xe_) + idm * idm * Xe_ * Xe_);
        f[E]     = -e + Math::min(Math::max(kpv_ * (vcmd - vm) + xe, emin), emax);
        f[IR]    = -this->toComponentBase(ir) + scale * iur;
        f[II]    = -this->toComponentBase(ii) + scale * iui;
        f[PBR]   = -pbr + vr * ir + vi * ii;
        f[QBR]   = -qbr + vi * ir - vr * ii;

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
      __attribute__((always_inline)) inline int Regfmb1<scalar_type, index_type>::evaluateBusResidual(
          const ScalarT*                  y,
          [[maybe_unused]] const ScalarT* yp,
          [[maybe_unused]] const ScalarT* wb,
          ScalarT*                        h)
      {
        const auto IR = static_cast<size_t>(Regfmb1InternalVariables::IR);
        const auto II = static_cast<size_t>(Regfmb1InternalVariables::II);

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
      typename Regfmb1<scalar_type, index_type>::RealT Regfmb1<scalar_type, index_type>::bisect(RealT a, RealT b, FuncT residual)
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
      typename Regfmb1<scalar_type, index_type>::RealT Regfmb1<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
      {
        const RealT mu = Math::MU<RealT>;
        return value + (std::log(-std::expm1(-mu * (value - lower))) - std::log(-std::expm1(-mu * (upper - value)))) / mu;
      }

      /**
       * @brief Invert the smooth ramp on its positive range
       *
       * Used only by initialize().
       *
       * @param[in] value Positive smooth-ramp output.
       * @return Input whose smooth-ramp output equals @p value.
       */
      template <typename scalar_type, typename index_type>
      typename Regfmb1<scalar_type, index_type>::RealT Regfmb1<scalar_type, index_type>::inverseRamp(RealT value) const
      {
        const RealT mu = Math::MU<RealT>;
        return value + std::log(-std::expm1(-mu * value)) / mu;
      }

      /**
       * @brief Invert the smooth high-value gate
       *
       * Used only by initialize().
       *
       * @param[in] value Gate output, above @p other when the gate is on.
       * @param[in] other Second gate input.
       * @param[in] on Gate mask.
       * @return First gate input.
       */
      template <typename scalar_type, typename index_type>
      typename Regfmb1<scalar_type, index_type>::RealT Regfmb1<scalar_type, index_type>::inverseMax(RealT value, RealT other, RealT on) const
      {
        if (on == ZERO<RealT>)
        {
          return value;
        }
        return other + inverseRamp(value - other);
      }

      /**
       * @brief Invert the smooth low-value gate
       *
       * Used only by initialize().
       *
       * @param[in] value Gate output, below @p other when the gate is on.
       * @param[in] other Second gate input.
       * @param[in] on Gate mask.
       * @return First gate input.
       */
      template <typename scalar_type, typename index_type>
      typename Regfmb1<scalar_type, index_type>::RealT Regfmb1<scalar_type, index_type>::inverseMin(RealT value, RealT other, RealT on) const
      {
        if (on == ZERO<RealT>)
        {
          return value;
        }
        return other - inverseRamp(other - value);
      }

      /**
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Regfmb1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Regfmb1");
        const Model::ParameterReader    reader(data, "Regfmb1");

        ir_        = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_        = initial_values.readReal(InitialValue::ii).value_or(ii_);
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
                      { return y_.getData()[static_cast<size_t>(Regfmb1InternalVariables::IR)]; });
        monitor_->set(Variable::ii, [this]
                      { return y_.getData()[static_cast<size_t>(Regfmb1InternalVariables::II)]; });
        monitor_->set(Variable::p, [this]
                      { return y_.getData()[static_cast<size_t>(Regfmb1InternalVariables::PBR)]; });
        monitor_->set(Variable::q, [this]
                      { return y_.getData()[static_cast<size_t>(Regfmb1InternalVariables::QBR)]; });
        monitor_->set(Variable::speed, [this]
                      { return y_.getData()[static_cast<size_t>(Regfmb1InternalVariables::OMEGA)]; });
        monitor_->set(Variable::delta, [this]
                      { return y_.getData()[static_cast<size_t>(Regfmb1InternalVariables::DIT)] + y_.getData()[static_cast<size_t>(Regfmb1InternalVariables::DPLL)]; });
        monitor_->set(Variable::e, [this]
                      { return y_.getData()[static_cast<size_t>(Regfmb1InternalVariables::E)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Regfmb1<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Regfmb1: Tp, Tpf, TQf, TVf, and TIf below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Regfmb1<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tp_ < TIME_CONSTANT_MINIMUM || Tpf_ < TIME_CONSTANT_MINIMUM || TQf_ < TIME_CONSTANT_MINIMUM || TVf_ < TIME_CONSTANT_MINIMUM || TIf_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tp_  = std::max(Tp_, TIME_CONSTANT_MINIMUM);
        Tpf_ = std::max(Tpf_, TIME_CONSTANT_MINIMUM);
        TQf_ = std::max(TQf_, TIME_CONSTANT_MINIMUM);
        TVf_ = std::max(TVf_, TIME_CONSTANT_MINIMUM);
        TIf_ = std::max(TIf_, TIME_CONSTANT_MINIMUM);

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
        if (!QVflag_)
        {
          qref_on_ = ONE<RealT>;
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

      template <typename scalar_type, typename index_type>
      scalar_type& Regfmb1<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Regfmb1<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Regfmb1<scalar_type, index_type>::Ir()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Ir();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Regfmb1<scalar_type, index_type>::Ii()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Ii();
      }
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
