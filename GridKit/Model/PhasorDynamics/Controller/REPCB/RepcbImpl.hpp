/**
 * @file RepcbImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the REPCB plant control model.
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
#include <GridKit/Model/PhasorDynamics/Controller/REPCB/Repcb.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REPCB/RepcbData.hpp>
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
       * @brief Construct a REPCB plant control from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Repcb<scalar_type, index_type>::Repcb(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<RepcbInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Repcb<scalar_type, index_type>::~Repcb()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Repcb<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Repcb<scalar_type, index_type>::allocate()
      {
        const auto WO1  = static_cast<size_t>(RepcbInternalVariables::WO1);
        const auto WO2  = static_cast<size_t>(RepcbInternalVariables::WO2);
        const auto WO3  = static_cast<size_t>(RepcbInternalVariables::WO3);
        const auto WO4  = static_cast<size_t>(RepcbInternalVariables::WO4);
        const auto WO5  = static_cast<size_t>(RepcbInternalVariables::WO5);
        const auto WO6  = static_cast<size_t>(RepcbInternalVariables::WO6);
        const auto WO7  = static_cast<size_t>(RepcbInternalVariables::WO7);
        const auto WO8  = static_cast<size_t>(RepcbInternalVariables::WO8);
        const auto WO9  = static_cast<size_t>(RepcbInternalVariables::WO9);
        const auto WO10 = static_cast<size_t>(RepcbInternalVariables::WO10);
        const auto PO1  = static_cast<size_t>(RepcbInternalVariables::PO1);
        const auto PO2  = static_cast<size_t>(RepcbInternalVariables::PO2);
        const auto PO3  = static_cast<size_t>(RepcbInternalVariables::PO3);
        const auto PO4  = static_cast<size_t>(RepcbInternalVariables::PO4);
        const auto PO5  = static_cast<size_t>(RepcbInternalVariables::PO5);
        const auto PO6  = static_cast<size_t>(RepcbInternalVariables::PO6);
        const auto PO7  = static_cast<size_t>(RepcbInternalVariables::PO7);
        const auto PO8  = static_cast<size_t>(RepcbInternalVariables::PO8);
        const auto PO9  = static_cast<size_t>(RepcbInternalVariables::PO9);
        const auto PO10 = static_cast<size_t>(RepcbInternalVariables::PO10);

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

        const auto signal_size = Utilities::enum_size<RepcbExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<RepcbSignalOutputs::wo1>())
        {
          port.link(&y[WO1], &(this->getVariableIndex(static_cast<IdxT>(WO1))));
        }
        if (auto port = ports_.out.template get<RepcbSignalOutputs::wo2>())
        {
          port.link(&y[WO2], &(this->getVariableIndex(static_cast<IdxT>(WO2))));
        }
        if (auto port = ports_.out.template get<RepcbSignalOutputs::wo3>())
        {
          port.link(&y[WO3], &(this->getVariableIndex(static_cast<IdxT>(WO3))));
        }
        if (auto port = ports_.out.template get<RepcbSignalOutputs::wo4>())
        {
          port.link(&y[WO4], &(this->getVariableIndex(static_cast<IdxT>(WO4))));
        }
        if (auto port = ports_.out.template get<RepcbSignalOutputs::wo5>())
        {
          port.link(&y[WO5], &(this->getVariableIndex(static_cast<IdxT>(WO5))));
        }
        if (auto port = ports_.out.template get<RepcbSignalOutputs::wo6>())
        {
          port.link(&y[WO6], &(this->getVariableIndex(static_cast<IdxT>(WO6))));
        }
        if (auto port = ports_.out.template get<RepcbSignalOutputs::wo7>())
        {
          port.link(&y[WO7], &(this->getVariableIndex(static_cast<IdxT>(WO7))));
        }
        if (auto port = ports_.out.template get<RepcbSignalOutputs::wo8>())
        {
          port.link(&y[WO8], &(this->getVariableIndex(static_cast<IdxT>(WO8))));
        }
        if (auto port = ports_.out.template get<RepcbSignalOutputs::wo9>())
        {
          port.link(&y[WO9], &(this->getVariableIndex(static_cast<IdxT>(WO9))));
        }
        if (auto port = ports_.out.template get<RepcbSignalOutputs::wo10>())
        {
          port.link(&y[WO10], &(this->getVariableIndex(static_cast<IdxT>(WO10))));
        }
        if (auto port = ports_.out.template get<RepcbSignalOutputs::po1>())
        {
          port.link(&y[PO1], &(this->getVariableIndex(static_cast<IdxT>(PO1))));
        }
        if (auto port = ports_.out.template get<RepcbSignalOutputs::po2>())
        {
          port.link(&y[PO2], &(this->getVariableIndex(static_cast<IdxT>(PO2))));
        }
        if (auto port = ports_.out.template get<RepcbSignalOutputs::po3>())
        {
          port.link(&y[PO3], &(this->getVariableIndex(static_cast<IdxT>(PO3))));
        }
        if (auto port = ports_.out.template get<RepcbSignalOutputs::po4>())
        {
          port.link(&y[PO4], &(this->getVariableIndex(static_cast<IdxT>(PO4))));
        }
        if (auto port = ports_.out.template get<RepcbSignalOutputs::po5>())
        {
          port.link(&y[PO5], &(this->getVariableIndex(static_cast<IdxT>(PO5))));
        }
        if (auto port = ports_.out.template get<RepcbSignalOutputs::po6>())
        {
          port.link(&y[PO6], &(this->getVariableIndex(static_cast<IdxT>(PO6))));
        }
        if (auto port = ports_.out.template get<RepcbSignalOutputs::po7>())
        {
          port.link(&y[PO7], &(this->getVariableIndex(static_cast<IdxT>(PO7))));
        }
        if (auto port = ports_.out.template get<RepcbSignalOutputs::po8>())
        {
          port.link(&y[PO8], &(this->getVariableIndex(static_cast<IdxT>(PO8))));
        }
        if (auto port = ports_.out.template get<RepcbSignalOutputs::po9>())
        {
          port.link(&y[PO9], &(this->getVariableIndex(static_cast<IdxT>(PO9))));
        }
        if (auto port = ports_.out.template get<RepcbSignalOutputs::po10>())
        {
          port.link(&y[PO10], &(this->getVariableIndex(static_cast<IdxT>(PO10))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the REPCB configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Repcb<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Repcb");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "MVABase must be positive");
        checks.check(RefFlag_ == 0 || RefFlag_ == 1 || RefFlag_ == 2, "RefFlag must be 0, 1 or 2");
        checks.check(emin_ < ZERO<RealT> && emax_ > ZERO<RealT>, "emin must be negative and emax positive");
        checks.check(Qmin_ < Qmax_, "Qmin must be less than Qmax");
        checks.check(fdbd1_ <= ZERO<RealT>, "fdbd1 must not be positive");
        checks.check(femin_ < ZERO<RealT> && femax_ > ZERO<RealT>, "femin must be negative and femax positive");
        checks.check(Pmin_ < Pmax_, "Pmin must be less than Pmax");
        checks.check(Kw1_ + Kw2_ + Kw3_ + Kw4_ + Kw5_ + Kw6_ + Kw7_ + Kw8_ + Kw9_ + Kw10_ > ZERO<RealT>, "at least one Kw must be positive");
        checks.check(!Freqflag_ || Kz1_ + Kz2_ + Kz3_ + Kz4_ + Kz5_ + Kz6_ + Kz7_ + Kz8_ + Kz9_ + Kz10_ > ZERO<RealT>, "Freqflag needs a positive Kz");
        checks.check(ports_.in.template get<RepcbSignalInputs::ir>().connected(), "ir input signal must be assigned");
        checks.check(ports_.in.template get<RepcbSignalInputs::ii>().connected(), "ii input signal must be assigned");
        checks.check(ports_.in.template get<RepcbSignalInputs::p>().connected(), "p input signal must be assigned");
        checks.check(ports_.in.template get<RepcbSignalInputs::q>().connected(), "q input signal must be assigned");

        auto check_attached_signal = [&]<RepcbSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<RepcbSignalInputs::ir>("ir");
        check_attached_signal.template operator()<RepcbSignalInputs::ii>("ii");
        check_attached_signal.template operator()<RepcbSignalInputs::p>("p");
        check_attached_signal.template operator()<RepcbSignalInputs::q>("q");
        check_attached_signal.template operator()<RepcbSignalInputs::freq>("freq");
        check_attached_signal.template operator()<RepcbSignalInputs::vaux>("vaux");
        check_attached_signal.template operator()<RepcbSignalInputs::qaux>("qaux");
        check_attached_signal.template operator()<RepcbSignalInputs::paux>("paux");
        check_attached_signal.template operator()<RepcbSignalInputs::vref>("vref");
        check_attached_signal.template operator()<RepcbSignalInputs::qref>("qref");
        check_attached_signal.template operator()<RepcbSignalInputs::pfaref>("pfaref");
        check_attached_signal.template operator()<RepcbSignalInputs::pref>("pref");
        check_attached_signal.template operator()<RepcbSignalInputs::freqref>("freqref");
        check_attached_signal.template operator()<RepcbSignalInputs::wref1>("wref1");
        check_attached_signal.template operator()<RepcbSignalInputs::wref2>("wref2");
        check_attached_signal.template operator()<RepcbSignalInputs::wref3>("wref3");
        check_attached_signal.template operator()<RepcbSignalInputs::wref4>("wref4");
        check_attached_signal.template operator()<RepcbSignalInputs::wref5>("wref5");
        check_attached_signal.template operator()<RepcbSignalInputs::wref6>("wref6");
        check_attached_signal.template operator()<RepcbSignalInputs::wref7>("wref7");
        check_attached_signal.template operator()<RepcbSignalInputs::wref8>("wref8");
        check_attached_signal.template operator()<RepcbSignalInputs::wref9>("wref9");
        check_attached_signal.template operator()<RepcbSignalInputs::wref10>("wref10");
        check_attached_signal.template operator()<RepcbSignalInputs::pref1>("pref1");
        check_attached_signal.template operator()<RepcbSignalInputs::pref2>("pref2");
        check_attached_signal.template operator()<RepcbSignalInputs::pref3>("pref3");
        check_attached_signal.template operator()<RepcbSignalInputs::pref4>("pref4");
        check_attached_signal.template operator()<RepcbSignalInputs::pref5>("pref5");
        check_attached_signal.template operator()<RepcbSignalInputs::pref6>("pref6");
        check_attached_signal.template operator()<RepcbSignalInputs::pref7>("pref7");
        check_attached_signal.template operator()<RepcbSignalInputs::pref8>("pref8");
        check_attached_signal.template operator()<RepcbSignalInputs::pref9>("pref9");
        check_attached_signal.template operator()<RepcbSignalInputs::pref10>("pref10");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Repcb<scalar_type, index_type>::initialize()
      {
        const auto VMEAS = static_cast<size_t>(RepcbInternalVariables::VMEAS);
        const auto QMEAS = static_cast<size_t>(RepcbInternalVariables::QMEAS);
        const auto XPIQ  = static_cast<size_t>(RepcbInternalVariables::XPIQ);
        const auto XQLAG = static_cast<size_t>(RepcbInternalVariables::XQLAG);
        const auto PMEAS = static_cast<size_t>(RepcbInternalVariables::PMEAS);
        const auto XPIP  = static_cast<size_t>(RepcbInternalVariables::XPIP);
        const auto PLAG  = static_cast<size_t>(RepcbInternalVariables::PLAG);
        const auto WO1   = static_cast<size_t>(RepcbInternalVariables::WO1);
        const auto WO2   = static_cast<size_t>(RepcbInternalVariables::WO2);
        const auto WO3   = static_cast<size_t>(RepcbInternalVariables::WO3);
        const auto WO4   = static_cast<size_t>(RepcbInternalVariables::WO4);
        const auto WO5   = static_cast<size_t>(RepcbInternalVariables::WO5);
        const auto WO6   = static_cast<size_t>(RepcbInternalVariables::WO6);
        const auto WO7   = static_cast<size_t>(RepcbInternalVariables::WO7);
        const auto WO8   = static_cast<size_t>(RepcbInternalVariables::WO8);
        const auto WO9   = static_cast<size_t>(RepcbInternalVariables::WO9);
        const auto WO10  = static_cast<size_t>(RepcbInternalVariables::WO10);
        const auto PO1   = static_cast<size_t>(RepcbInternalVariables::PO1);
        const auto PO2   = static_cast<size_t>(RepcbInternalVariables::PO2);
        const auto PO3   = static_cast<size_t>(RepcbInternalVariables::PO3);
        const auto PO4   = static_cast<size_t>(RepcbInternalVariables::PO4);
        const auto PO5   = static_cast<size_t>(RepcbInternalVariables::PO5);
        const auto PO6   = static_cast<size_t>(RepcbInternalVariables::PO6);
        const auto PO7   = static_cast<size_t>(RepcbInternalVariables::PO7);
        const auto PO8   = static_cast<size_t>(RepcbInternalVariables::PO8);
        const auto PO9   = static_cast<size_t>(RepcbInternalVariables::PO9);
        const auto PO10  = static_cast<size_t>(RepcbInternalVariables::PO10);
        const auto QPI   = static_cast<size_t>(RepcbInternalVariables::QPI);
        const auto PPI   = static_cast<size_t>(RepcbInternalVariables::PPI);
        const auto WEXT  = static_cast<size_t>(RepcbInternalVariables::WEXT);
        const auto PEXT  = static_cast<size_t>(RepcbInternalVariables::PEXT);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Repcb: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT wo1  = static_cast<RealT>(y[WO1]);
        const RealT wo2  = static_cast<RealT>(y[WO2]);
        const RealT wo3  = static_cast<RealT>(y[WO3]);
        const RealT wo4  = static_cast<RealT>(y[WO4]);
        const RealT wo5  = static_cast<RealT>(y[WO5]);
        const RealT wo6  = static_cast<RealT>(y[WO6]);
        const RealT wo7  = static_cast<RealT>(y[WO7]);
        const RealT wo8  = static_cast<RealT>(y[WO8]);
        const RealT wo9  = static_cast<RealT>(y[WO9]);
        const RealT wo10 = static_cast<RealT>(y[WO10]);
        const RealT po1  = static_cast<RealT>(y[PO1]);
        const RealT po2  = static_cast<RealT>(y[PO2]);
        const RealT po3  = static_cast<RealT>(y[PO3]);
        const RealT po4  = static_cast<RealT>(y[PO4]);
        const RealT po5  = static_cast<RealT>(y[PO5]);
        const RealT po6  = static_cast<RealT>(y[PO6]);
        const RealT po7  = static_cast<RealT>(y[PO7]);
        const RealT po8  = static_cast<RealT>(y[PO8]);
        const RealT po9  = static_cast<RealT>(y[PO9]);
        const RealT po10 = static_cast<RealT>(y[PO10]);
        const RealT vtr  = static_cast<RealT>(Vr());
        const RealT vti  = static_cast<RealT>(Vi());
        const RealT ec   = std::sqrt(vtr * vtr + vti * vti);

        if (auto port = ports_.in.template get<RepcbSignalInputs::ir>())
        {
          ir_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<RepcbSignalInputs::ii>())
        {
          ii_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<RepcbSignalInputs::p>())
        {
          pmw_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<RepcbSignalInputs::q>())
        {
          qmv_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<RepcbSignalInputs::freq>())
        {
          freq_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<RepcbSignalInputs::vaux>())
        {
          vaux_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<RepcbSignalInputs::qaux>())
        {
          qaux_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<RepcbSignalInputs::paux>())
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

        ret = std::isfinite(wo1) && std::isfinite(wo2) && std::isfinite(wo3) && std::isfinite(wo4) && std::isfinite(wo5) && std::isfinite(wo6) && std::isfinite(wo7) && std::isfinite(wo8) && std::isfinite(wo9) && std::isfinite(wo10) && std::isfinite(po1) && std::isfinite(po2) && std::isfinite(po3) && std::isfinite(po4) && std::isfinite(po5) && std::isfinite(po6) && std::isfinite(po7) && std::isfinite(po8) && std::isfinite(po9) && std::isfinite(po10) && std::isfinite(ec) && std::isfinite(ir) && std::isfinite(ii) && std::isfinite(pmw) && std::isfinite(qmv) && std::isfinite(freq) && std::isfinite(vaux) && std::isfinite(qaux) && std::isfinite(paux);
        if (!ret)
        {
          Log::error() << "Repcb: initial values must be finite\n";
          return 1;
        }

        ret = ec > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Repcb: initial bus voltage must be nonzero\n";
          return 1;
        }

        W0_               = TWO<RealT> * std::numbers::pi_v<RealT> * static_cast<RealT>(freq_system_base_);
        const RealT vcr   = vtr - Rc_ * ir + Xc_ * ii;
        const RealT vci   = vti - Rc_ * ii - Xc_ * ir;
        const RealT vldc  = std::sqrt(vcr * vcr + vci * vci);
        const RealT vmeas = comp_on_ * vldc + (ONE<RealT> - comp_on_) * (ec + Kc_ * qmv);
        const RealT qmeas = qmv;
        const RealT pmeas = pmw;
        const RealT wext  = (wo1 + wo2 + wo3 + wo4 + wo5 + wo6 + wo7 + wo8 + wo9 + wo10) / (Kw1_ + Kw2_ + Kw3_ + Kw4_ + Kw5_ + Kw6_ + Kw7_ + Kw8_ + Kw9_ + Kw10_);
        RealT       pext  = ZERO<RealT>;
        if (Freqflag_)
        {
          pext = (po1 + po2 + po3 + po4 + po5 + po6 + po7 + po8 + po9 + po10) / (Kz1_ + Kz2_ + Kz3_ + Kz4_ + Kz5_ + Kz6_ + Kz7_ + Kz8_ + Kz9_ + Kz10_);
        }
        const RealT qpi = this->toComponentBase(wext);

        ret = qpi > Qmin_ && qpi < Qmax_;
        if (!ret)
        {
          Log::error() << "Repcb: initial reactive-power command is outside Qmin and Qmax\n";
          return 1;
        }

        const RealT xqlag   = qpi;
        const RealT xpiq    = inverseClamp(qpi, Qmin_, Qmax_);
        RealT       command = Math::clamp(pmeas, Pmin_, Pmax_);
        if (Freqflag_)
        {
          command = this->toComponentBase(pext);
        }

        ret = !Freqflag_ || (command > Pmin_ && command < Pmax_);
        if (!ret)
        {
          Log::error() << "Repcb: initial active-power command is outside Pmin and Pmax\n";
          return 1;
        }

        RealT xpip = command;
        if (Freqflag_)
        {
          xpip = inverseClamp(command, Pmin_, Pmax_);
        }
        const RealT ppi  = Math::clamp(xpip, Pmin_, Pmax_);
        const RealT plag = ppi;
        const RealT erq  = inverseDeadband(inverseClamp(ZERO<RealT>, emin_, emax_), -dbd_, dbd_);
        const RealT erp  = inverseClamp(ZERO<RealT>, femin_, femax_);

        ret = pf_on_ == ZERO<RealT> || pmeas != ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Repcb: power-factor control needs nonzero initial active power\n";
          return 1;
        }

        RealT angle = ZERO<RealT>;
        if (pmeas != ZERO<RealT>)
        {
          angle = std::atan((qmeas + erq) / pmeas);
        }

        ret = (Kw1_ > ZERO<RealT> || wo1 == ZERO<RealT>) && (Kw2_ > ZERO<RealT> || wo2 == ZERO<RealT>) && (Kw3_ > ZERO<RealT> || wo3 == ZERO<RealT>) && (Kw4_ > ZERO<RealT> || wo4 == ZERO<RealT>) && (Kw5_ > ZERO<RealT> || wo5 == ZERO<RealT>) && (Kw6_ > ZERO<RealT> || wo6 == ZERO<RealT>) && (Kw7_ > ZERO<RealT> || wo7 == ZERO<RealT>) && (Kw8_ > ZERO<RealT> || wo8 == ZERO<RealT>) && (Kw9_ > ZERO<RealT> || wo9 == ZERO<RealT>) && (Kw10_ > ZERO<RealT> || wo10 == ZERO<RealT>);
        if (!ret)
        {
          Log::error() << "Repcb: a device with a zero Kw has a nonzero initial command\n";
          return 1;
        }

        ret = (Kz1_ > ZERO<RealT> || po1 == ZERO<RealT>) && (Kz2_ > ZERO<RealT> || po2 == ZERO<RealT>) && (Kz3_ > ZERO<RealT> || po3 == ZERO<RealT>) && (Kz4_ > ZERO<RealT> || po4 == ZERO<RealT>) && (Kz5_ > ZERO<RealT> || po5 == ZERO<RealT>) && (Kz6_ > ZERO<RealT> || po6 == ZERO<RealT>) && (Kz7_ > ZERO<RealT> || po7 == ZERO<RealT>) && (Kz8_ > ZERO<RealT> || po8 == ZERO<RealT>) && (Kz9_ > ZERO<RealT> || po9 == ZERO<RealT>) && (Kz10_ > ZERO<RealT> || po10 == ZERO<RealT>);
        if (!ret)
        {
          Log::error() << "Repcb: a device with a zero Kz has a nonzero initial command\n";
          return 1;
        }

        RealT offsetw1 = ZERO<RealT>;
        if (Kw1_ > ZERO<RealT>)
        {
          offsetw1 = wo1 / Kw1_ - wext;
        }
        RealT offsetz1 = ZERO<RealT>;
        if (Kz1_ > ZERO<RealT>)
        {
          offsetz1 = po1 / Kz1_ - pext;
        }
        RealT offsetw2 = ZERO<RealT>;
        if (Kw2_ > ZERO<RealT>)
        {
          offsetw2 = wo2 / Kw2_ - wext;
        }
        RealT offsetz2 = ZERO<RealT>;
        if (Kz2_ > ZERO<RealT>)
        {
          offsetz2 = po2 / Kz2_ - pext;
        }
        RealT offsetw3 = ZERO<RealT>;
        if (Kw3_ > ZERO<RealT>)
        {
          offsetw3 = wo3 / Kw3_ - wext;
        }
        RealT offsetz3 = ZERO<RealT>;
        if (Kz3_ > ZERO<RealT>)
        {
          offsetz3 = po3 / Kz3_ - pext;
        }
        RealT offsetw4 = ZERO<RealT>;
        if (Kw4_ > ZERO<RealT>)
        {
          offsetw4 = wo4 / Kw4_ - wext;
        }
        RealT offsetz4 = ZERO<RealT>;
        if (Kz4_ > ZERO<RealT>)
        {
          offsetz4 = po4 / Kz4_ - pext;
        }
        RealT offsetw5 = ZERO<RealT>;
        if (Kw5_ > ZERO<RealT>)
        {
          offsetw5 = wo5 / Kw5_ - wext;
        }
        RealT offsetz5 = ZERO<RealT>;
        if (Kz5_ > ZERO<RealT>)
        {
          offsetz5 = po5 / Kz5_ - pext;
        }
        RealT offsetw6 = ZERO<RealT>;
        if (Kw6_ > ZERO<RealT>)
        {
          offsetw6 = wo6 / Kw6_ - wext;
        }
        RealT offsetz6 = ZERO<RealT>;
        if (Kz6_ > ZERO<RealT>)
        {
          offsetz6 = po6 / Kz6_ - pext;
        }
        RealT offsetw7 = ZERO<RealT>;
        if (Kw7_ > ZERO<RealT>)
        {
          offsetw7 = wo7 / Kw7_ - wext;
        }
        RealT offsetz7 = ZERO<RealT>;
        if (Kz7_ > ZERO<RealT>)
        {
          offsetz7 = po7 / Kz7_ - pext;
        }
        RealT offsetw8 = ZERO<RealT>;
        if (Kw8_ > ZERO<RealT>)
        {
          offsetw8 = wo8 / Kw8_ - wext;
        }
        RealT offsetz8 = ZERO<RealT>;
        if (Kz8_ > ZERO<RealT>)
        {
          offsetz8 = po8 / Kz8_ - pext;
        }
        RealT offsetw9 = ZERO<RealT>;
        if (Kw9_ > ZERO<RealT>)
        {
          offsetw9 = wo9 / Kw9_ - wext;
        }
        RealT offsetz9 = ZERO<RealT>;
        if (Kz9_ > ZERO<RealT>)
        {
          offsetz9 = po9 / Kz9_ - pext;
        }
        RealT offsetw10 = ZERO<RealT>;
        if (Kw10_ > ZERO<RealT>)
        {
          offsetw10 = wo10 / Kw10_ - wext;
        }
        RealT offsetz10 = ZERO<RealT>;
        if (Kz10_ > ZERO<RealT>)
        {
          offsetz10 = po10 / Kz10_ - pext;
        }

        y[VMEAS] = vmeas;
        y[QMEAS] = qmeas;
        y[XPIQ]  = xpiq;
        y[XQLAG] = xqlag;
        y[PMEAS] = pmeas;
        y[XPIP]  = xpip;
        y[PLAG]  = plag;
        y[QPI]   = qpi;
        y[PPI]   = ppi;
        y[WEXT]  = wext;
        y[PEXT]  = pext;

        vref_set_ = vmeas + erq - vaux;
        if (auto port = ports_.in.template get<RepcbSignalInputs::vref>())
        {
          port.writeValue(vref_set_);
        }
        qref_set_ = this->toSystemBase(qmeas + erq - qaux);
        if (auto port = ports_.in.template get<RepcbSignalInputs::qref>())
        {
          port.writeValue(qref_set_);
        }
        pfaref_set_ = angle;
        if (auto port = ports_.in.template get<RepcbSignalInputs::pfaref>())
        {
          port.writeValue(pfaref_set_);
        }
        pref_set_ = this->toSystemBase(pmeas + erp - paux);
        if (auto port = ports_.in.template get<RepcbSignalInputs::pref>())
        {
          port.writeValue(pref_set_);
        }
        freqref_set_ = freq + std::midpoint(fdbd1_, fdbd2_);
        if (auto port = ports_.in.template get<RepcbSignalInputs::freqref>())
        {
          port.writeValue(freqref_set_);
        }
        wref1_set_ = offsetw1;
        if (auto port = ports_.in.template get<RepcbSignalInputs::wref1>())
        {
          port.writeValue(wref1_set_);
        }
        wref2_set_ = offsetw2;
        if (auto port = ports_.in.template get<RepcbSignalInputs::wref2>())
        {
          port.writeValue(wref2_set_);
        }
        wref3_set_ = offsetw3;
        if (auto port = ports_.in.template get<RepcbSignalInputs::wref3>())
        {
          port.writeValue(wref3_set_);
        }
        wref4_set_ = offsetw4;
        if (auto port = ports_.in.template get<RepcbSignalInputs::wref4>())
        {
          port.writeValue(wref4_set_);
        }
        wref5_set_ = offsetw5;
        if (auto port = ports_.in.template get<RepcbSignalInputs::wref5>())
        {
          port.writeValue(wref5_set_);
        }
        wref6_set_ = offsetw6;
        if (auto port = ports_.in.template get<RepcbSignalInputs::wref6>())
        {
          port.writeValue(wref6_set_);
        }
        wref7_set_ = offsetw7;
        if (auto port = ports_.in.template get<RepcbSignalInputs::wref7>())
        {
          port.writeValue(wref7_set_);
        }
        wref8_set_ = offsetw8;
        if (auto port = ports_.in.template get<RepcbSignalInputs::wref8>())
        {
          port.writeValue(wref8_set_);
        }
        wref9_set_ = offsetw9;
        if (auto port = ports_.in.template get<RepcbSignalInputs::wref9>())
        {
          port.writeValue(wref9_set_);
        }
        wref10_set_ = offsetw10;
        if (auto port = ports_.in.template get<RepcbSignalInputs::wref10>())
        {
          port.writeValue(wref10_set_);
        }
        pref1_set_ = offsetz1;
        if (auto port = ports_.in.template get<RepcbSignalInputs::pref1>())
        {
          port.writeValue(pref1_set_);
        }
        pref2_set_ = offsetz2;
        if (auto port = ports_.in.template get<RepcbSignalInputs::pref2>())
        {
          port.writeValue(pref2_set_);
        }
        pref3_set_ = offsetz3;
        if (auto port = ports_.in.template get<RepcbSignalInputs::pref3>())
        {
          port.writeValue(pref3_set_);
        }
        pref4_set_ = offsetz4;
        if (auto port = ports_.in.template get<RepcbSignalInputs::pref4>())
        {
          port.writeValue(pref4_set_);
        }
        pref5_set_ = offsetz5;
        if (auto port = ports_.in.template get<RepcbSignalInputs::pref5>())
        {
          port.writeValue(pref5_set_);
        }
        pref6_set_ = offsetz6;
        if (auto port = ports_.in.template get<RepcbSignalInputs::pref6>())
        {
          port.writeValue(pref6_set_);
        }
        pref7_set_ = offsetz7;
        if (auto port = ports_.in.template get<RepcbSignalInputs::pref7>())
        {
          port.writeValue(pref7_set_);
        }
        pref8_set_ = offsetz8;
        if (auto port = ports_.in.template get<RepcbSignalInputs::pref8>())
        {
          port.writeValue(pref8_set_);
        }
        pref9_set_ = offsetz9;
        if (auto port = ports_.in.template get<RepcbSignalInputs::pref9>())
        {
          port.writeValue(pref9_set_);
        }
        pref10_set_ = offsetz10;
        if (auto port = ports_.in.template get<RepcbSignalInputs::pref10>())
        {
          port.writeValue(pref10_set_);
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
      int Repcb<scalar_type, index_type>::tagDifferentiable()
      {
        const auto VMEAS = static_cast<size_t>(RepcbInternalVariables::VMEAS);
        const auto QMEAS = static_cast<size_t>(RepcbInternalVariables::QMEAS);
        const auto XPIQ  = static_cast<size_t>(RepcbInternalVariables::XPIQ);
        const auto XQLAG = static_cast<size_t>(RepcbInternalVariables::XQLAG);
        const auto PMEAS = static_cast<size_t>(RepcbInternalVariables::PMEAS);
        const auto XPIP  = static_cast<size_t>(RepcbInternalVariables::XPIP);
        const auto PLAG  = static_cast<size_t>(RepcbInternalVariables::PLAG);
        const auto WO1   = static_cast<size_t>(RepcbInternalVariables::WO1);
        const auto WO2   = static_cast<size_t>(RepcbInternalVariables::WO2);
        const auto WO3   = static_cast<size_t>(RepcbInternalVariables::WO3);
        const auto WO4   = static_cast<size_t>(RepcbInternalVariables::WO4);
        const auto WO5   = static_cast<size_t>(RepcbInternalVariables::WO5);
        const auto WO6   = static_cast<size_t>(RepcbInternalVariables::WO6);
        const auto WO7   = static_cast<size_t>(RepcbInternalVariables::WO7);
        const auto WO8   = static_cast<size_t>(RepcbInternalVariables::WO8);
        const auto WO9   = static_cast<size_t>(RepcbInternalVariables::WO9);
        const auto WO10  = static_cast<size_t>(RepcbInternalVariables::WO10);
        const auto PO1   = static_cast<size_t>(RepcbInternalVariables::PO1);
        const auto PO2   = static_cast<size_t>(RepcbInternalVariables::PO2);
        const auto PO3   = static_cast<size_t>(RepcbInternalVariables::PO3);
        const auto PO4   = static_cast<size_t>(RepcbInternalVariables::PO4);
        const auto PO5   = static_cast<size_t>(RepcbInternalVariables::PO5);
        const auto PO6   = static_cast<size_t>(RepcbInternalVariables::PO6);
        const auto PO7   = static_cast<size_t>(RepcbInternalVariables::PO7);
        const auto PO8   = static_cast<size_t>(RepcbInternalVariables::PO8);
        const auto PO9   = static_cast<size_t>(RepcbInternalVariables::PO9);
        const auto PO10  = static_cast<size_t>(RepcbInternalVariables::PO10);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VMEAS] = true;
        tag_[QMEAS] = true;
        tag_[XPIQ]  = true;
        tag_[XQLAG] = true;
        tag_[PMEAS] = true;
        tag_[XPIP]  = true;
        tag_[PLAG]  = true;
        tag_[WO1]   = true;
        tag_[WO2]   = true;
        tag_[WO3]   = true;
        tag_[WO4]   = true;
        tag_[WO5]   = true;
        tag_[WO6]   = true;
        tag_[WO7]   = true;
        tag_[WO8]   = true;
        tag_[WO9]   = true;
        tag_[WO10]  = true;
        tag_[PO1]   = true;
        tag_[PO2]   = true;
        tag_[PO3]   = true;
        tag_[PO4]   = true;
        tag_[PO5]   = true;
        tag_[PO6]   = true;
        tag_[PO7]   = true;
        tag_[PO8]   = true;
        tag_[PO9]   = true;
        tag_[PO10]  = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Repcb<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Repcb<scalar_type, index_type>::setSignalIndices()
      {
        const auto IR      = static_cast<size_t>(RepcbExternalVariables::IR);
        const auto II      = static_cast<size_t>(RepcbExternalVariables::II);
        const auto PMW     = static_cast<size_t>(RepcbExternalVariables::PMW);
        const auto QMV     = static_cast<size_t>(RepcbExternalVariables::QMV);
        const auto FREQ    = static_cast<size_t>(RepcbExternalVariables::FREQ);
        const auto VAUX    = static_cast<size_t>(RepcbExternalVariables::VAUX);
        const auto QAUX    = static_cast<size_t>(RepcbExternalVariables::QAUX);
        const auto PAUX    = static_cast<size_t>(RepcbExternalVariables::PAUX);
        const auto VREF    = static_cast<size_t>(RepcbExternalVariables::VREF);
        const auto QREF    = static_cast<size_t>(RepcbExternalVariables::QREF);
        const auto PFAREF  = static_cast<size_t>(RepcbExternalVariables::PFAREF);
        const auto PREF    = static_cast<size_t>(RepcbExternalVariables::PREF);
        const auto FREQREF = static_cast<size_t>(RepcbExternalVariables::FREQREF);
        const auto WREF1   = static_cast<size_t>(RepcbExternalVariables::WREF1);
        const auto WREF2   = static_cast<size_t>(RepcbExternalVariables::WREF2);
        const auto WREF3   = static_cast<size_t>(RepcbExternalVariables::WREF3);
        const auto WREF4   = static_cast<size_t>(RepcbExternalVariables::WREF4);
        const auto WREF5   = static_cast<size_t>(RepcbExternalVariables::WREF5);
        const auto WREF6   = static_cast<size_t>(RepcbExternalVariables::WREF6);
        const auto WREF7   = static_cast<size_t>(RepcbExternalVariables::WREF7);
        const auto WREF8   = static_cast<size_t>(RepcbExternalVariables::WREF8);
        const auto WREF9   = static_cast<size_t>(RepcbExternalVariables::WREF9);
        const auto WREF10  = static_cast<size_t>(RepcbExternalVariables::WREF10);
        const auto PREF1   = static_cast<size_t>(RepcbExternalVariables::PREF1);
        const auto PREF2   = static_cast<size_t>(RepcbExternalVariables::PREF2);
        const auto PREF3   = static_cast<size_t>(RepcbExternalVariables::PREF3);
        const auto PREF4   = static_cast<size_t>(RepcbExternalVariables::PREF4);
        const auto PREF5   = static_cast<size_t>(RepcbExternalVariables::PREF5);
        const auto PREF6   = static_cast<size_t>(RepcbExternalVariables::PREF6);
        const auto PREF7   = static_cast<size_t>(RepcbExternalVariables::PREF7);
        const auto PREF8   = static_cast<size_t>(RepcbExternalVariables::PREF8);
        const auto PREF9   = static_cast<size_t>(RepcbExternalVariables::PREF9);
        const auto PREF10  = static_cast<size_t>(RepcbExternalVariables::PREF10);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<RepcbSignalInputs::ir>())
        {
          ws_indices_[IR] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepcbSignalInputs::ii>())
        {
          ws_indices_[II] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepcbSignalInputs::p>())
        {
          ws_indices_[PMW] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepcbSignalInputs::q>())
        {
          ws_indices_[QMV] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepcbSignalInputs::freq>())
        {
          ws_indices_[FREQ] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepcbSignalInputs::vaux>())
        {
          ws_indices_[VAUX] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepcbSignalInputs::qaux>())
        {
          ws_indices_[QAUX] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepcbSignalInputs::paux>())
        {
          ws_indices_[PAUX] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepcbSignalInputs::vref>())
        {
          ws_indices_[VREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepcbSignalInputs::qref>())
        {
          ws_indices_[QREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepcbSignalInputs::pfaref>())
        {
          ws_indices_[PFAREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepcbSignalInputs::pref>())
        {
          ws_indices_[PREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepcbSignalInputs::freqref>())
        {
          ws_indices_[FREQREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepcbSignalInputs::wref1>())
        {
          ws_indices_[WREF1] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepcbSignalInputs::wref2>())
        {
          ws_indices_[WREF2] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepcbSignalInputs::wref3>())
        {
          ws_indices_[WREF3] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepcbSignalInputs::wref4>())
        {
          ws_indices_[WREF4] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepcbSignalInputs::wref5>())
        {
          ws_indices_[WREF5] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepcbSignalInputs::wref6>())
        {
          ws_indices_[WREF6] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepcbSignalInputs::wref7>())
        {
          ws_indices_[WREF7] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepcbSignalInputs::wref8>())
        {
          ws_indices_[WREF8] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepcbSignalInputs::wref9>())
        {
          ws_indices_[WREF9] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepcbSignalInputs::wref10>())
        {
          ws_indices_[WREF10] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepcbSignalInputs::pref1>())
        {
          ws_indices_[PREF1] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepcbSignalInputs::pref2>())
        {
          ws_indices_[PREF2] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepcbSignalInputs::pref3>())
        {
          ws_indices_[PREF3] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepcbSignalInputs::pref4>())
        {
          ws_indices_[PREF4] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepcbSignalInputs::pref5>())
        {
          ws_indices_[PREF5] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepcbSignalInputs::pref6>())
        {
          ws_indices_[PREF6] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepcbSignalInputs::pref7>())
        {
          ws_indices_[PREF7] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepcbSignalInputs::pref8>())
        {
          ws_indices_[PREF8] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepcbSignalInputs::pref9>())
        {
          ws_indices_[PREF9] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepcbSignalInputs::pref10>())
        {
          ws_indices_[PREF10] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Repcb<scalar_type, index_type>::evaluateResidual()
      {
        const auto IR      = static_cast<size_t>(RepcbExternalVariables::IR);
        const auto II      = static_cast<size_t>(RepcbExternalVariables::II);
        const auto PMW     = static_cast<size_t>(RepcbExternalVariables::PMW);
        const auto QMV     = static_cast<size_t>(RepcbExternalVariables::QMV);
        const auto FREQ    = static_cast<size_t>(RepcbExternalVariables::FREQ);
        const auto VAUX    = static_cast<size_t>(RepcbExternalVariables::VAUX);
        const auto QAUX    = static_cast<size_t>(RepcbExternalVariables::QAUX);
        const auto PAUX    = static_cast<size_t>(RepcbExternalVariables::PAUX);
        const auto VREF    = static_cast<size_t>(RepcbExternalVariables::VREF);
        const auto QREF    = static_cast<size_t>(RepcbExternalVariables::QREF);
        const auto PFAREF  = static_cast<size_t>(RepcbExternalVariables::PFAREF);
        const auto PREF    = static_cast<size_t>(RepcbExternalVariables::PREF);
        const auto FREQREF = static_cast<size_t>(RepcbExternalVariables::FREQREF);
        const auto WREF1   = static_cast<size_t>(RepcbExternalVariables::WREF1);
        const auto WREF2   = static_cast<size_t>(RepcbExternalVariables::WREF2);
        const auto WREF3   = static_cast<size_t>(RepcbExternalVariables::WREF3);
        const auto WREF4   = static_cast<size_t>(RepcbExternalVariables::WREF4);
        const auto WREF5   = static_cast<size_t>(RepcbExternalVariables::WREF5);
        const auto WREF6   = static_cast<size_t>(RepcbExternalVariables::WREF6);
        const auto WREF7   = static_cast<size_t>(RepcbExternalVariables::WREF7);
        const auto WREF8   = static_cast<size_t>(RepcbExternalVariables::WREF8);
        const auto WREF9   = static_cast<size_t>(RepcbExternalVariables::WREF9);
        const auto WREF10  = static_cast<size_t>(RepcbExternalVariables::WREF10);
        const auto PREF1   = static_cast<size_t>(RepcbExternalVariables::PREF1);
        const auto PREF2   = static_cast<size_t>(RepcbExternalVariables::PREF2);
        const auto PREF3   = static_cast<size_t>(RepcbExternalVariables::PREF3);
        const auto PREF4   = static_cast<size_t>(RepcbExternalVariables::PREF4);
        const auto PREF5   = static_cast<size_t>(RepcbExternalVariables::PREF5);
        const auto PREF6   = static_cast<size_t>(RepcbExternalVariables::PREF6);
        const auto PREF7   = static_cast<size_t>(RepcbExternalVariables::PREF7);
        const auto PREF8   = static_cast<size_t>(RepcbExternalVariables::PREF8);
        const auto PREF9   = static_cast<size_t>(RepcbExternalVariables::PREF9);
        const auto PREF10  = static_cast<size_t>(RepcbExternalVariables::PREF10);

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
        ws[PFAREF]  = pfaref_set_;
        ws[PREF]    = pref_set_;
        ws[FREQREF] = freqref_set_;
        ws[WREF1]   = wref1_set_;
        ws[WREF2]   = wref2_set_;
        ws[WREF3]   = wref3_set_;
        ws[WREF4]   = wref4_set_;
        ws[WREF5]   = wref5_set_;
        ws[WREF6]   = wref6_set_;
        ws[WREF7]   = wref7_set_;
        ws[WREF8]   = wref8_set_;
        ws[WREF9]   = wref9_set_;
        ws[WREF10]  = wref10_set_;
        ws[PREF1]   = pref1_set_;
        ws[PREF2]   = pref2_set_;
        ws[PREF3]   = pref3_set_;
        ws[PREF4]   = pref4_set_;
        ws[PREF5]   = pref5_set_;
        ws[PREF6]   = pref6_set_;
        ws[PREF7]   = pref7_set_;
        ws[PREF8]   = pref8_set_;
        ws[PREF9]   = pref9_set_;
        ws[PREF10]  = pref10_set_;

        if (auto port = ports_.in.template get<RepcbSignalInputs::ir>())
        {
          ws[IR] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepcbSignalInputs::ii>())
        {
          ws[II] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepcbSignalInputs::p>())
        {
          ws[PMW] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepcbSignalInputs::q>())
        {
          ws[QMV] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepcbSignalInputs::freq>())
        {
          ws[FREQ] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepcbSignalInputs::vaux>())
        {
          ws[VAUX] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepcbSignalInputs::qaux>())
        {
          ws[QAUX] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepcbSignalInputs::paux>())
        {
          ws[PAUX] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepcbSignalInputs::vref>())
        {
          ws[VREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepcbSignalInputs::qref>())
        {
          ws[QREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepcbSignalInputs::pfaref>())
        {
          ws[PFAREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepcbSignalInputs::pref>())
        {
          ws[PREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepcbSignalInputs::freqref>())
        {
          ws[FREQREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepcbSignalInputs::wref1>())
        {
          ws[WREF1] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepcbSignalInputs::wref2>())
        {
          ws[WREF2] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepcbSignalInputs::wref3>())
        {
          ws[WREF3] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepcbSignalInputs::wref4>())
        {
          ws[WREF4] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepcbSignalInputs::wref5>())
        {
          ws[WREF5] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepcbSignalInputs::wref6>())
        {
          ws[WREF6] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepcbSignalInputs::wref7>())
        {
          ws[WREF7] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepcbSignalInputs::wref8>())
        {
          ws[WREF8] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepcbSignalInputs::wref9>())
        {
          ws[WREF9] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepcbSignalInputs::wref10>())
        {
          ws[WREF10] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepcbSignalInputs::pref1>())
        {
          ws[PREF1] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepcbSignalInputs::pref2>())
        {
          ws[PREF2] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepcbSignalInputs::pref3>())
        {
          ws[PREF3] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepcbSignalInputs::pref4>())
        {
          ws[PREF4] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepcbSignalInputs::pref5>())
        {
          ws[PREF5] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepcbSignalInputs::pref6>())
        {
          ws[PREF6] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepcbSignalInputs::pref7>())
        {
          ws[PREF7] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepcbSignalInputs::pref8>())
        {
          ws[PREF8] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepcbSignalInputs::pref9>())
        {
          ws[PREF9] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepcbSignalInputs::pref10>())
        {
          ws[PREF10] = port.readSignal();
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
      const Model::VariableMonitorBase* Repcb<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Repcb<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto VMEAS = static_cast<size_t>(RepcbInternalVariables::VMEAS);
        const auto QMEAS = static_cast<size_t>(RepcbInternalVariables::QMEAS);
        const auto XPIQ  = static_cast<size_t>(RepcbInternalVariables::XPIQ);
        const auto XQLAG = static_cast<size_t>(RepcbInternalVariables::XQLAG);
        const auto PMEAS = static_cast<size_t>(RepcbInternalVariables::PMEAS);
        const auto XPIP  = static_cast<size_t>(RepcbInternalVariables::XPIP);
        const auto PLAG  = static_cast<size_t>(RepcbInternalVariables::PLAG);
        const auto WO1   = static_cast<size_t>(RepcbInternalVariables::WO1);
        const auto WO2   = static_cast<size_t>(RepcbInternalVariables::WO2);
        const auto WO3   = static_cast<size_t>(RepcbInternalVariables::WO3);
        const auto WO4   = static_cast<size_t>(RepcbInternalVariables::WO4);
        const auto WO5   = static_cast<size_t>(RepcbInternalVariables::WO5);
        const auto WO6   = static_cast<size_t>(RepcbInternalVariables::WO6);
        const auto WO7   = static_cast<size_t>(RepcbInternalVariables::WO7);
        const auto WO8   = static_cast<size_t>(RepcbInternalVariables::WO8);
        const auto WO9   = static_cast<size_t>(RepcbInternalVariables::WO9);
        const auto WO10  = static_cast<size_t>(RepcbInternalVariables::WO10);
        const auto PO1   = static_cast<size_t>(RepcbInternalVariables::PO1);
        const auto PO2   = static_cast<size_t>(RepcbInternalVariables::PO2);
        const auto PO3   = static_cast<size_t>(RepcbInternalVariables::PO3);
        const auto PO4   = static_cast<size_t>(RepcbInternalVariables::PO4);
        const auto PO5   = static_cast<size_t>(RepcbInternalVariables::PO5);
        const auto PO6   = static_cast<size_t>(RepcbInternalVariables::PO6);
        const auto PO7   = static_cast<size_t>(RepcbInternalVariables::PO7);
        const auto PO8   = static_cast<size_t>(RepcbInternalVariables::PO8);
        const auto PO9   = static_cast<size_t>(RepcbInternalVariables::PO9);
        const auto PO10  = static_cast<size_t>(RepcbInternalVariables::PO10);
        const auto QPI   = static_cast<size_t>(RepcbInternalVariables::QPI);
        const auto PPI   = static_cast<size_t>(RepcbInternalVariables::PPI);
        const auto WEXT  = static_cast<size_t>(RepcbInternalVariables::WEXT);
        const auto PEXT  = static_cast<size_t>(RepcbInternalVariables::PEXT);

        const auto IR      = static_cast<size_t>(RepcbExternalVariables::IR);
        const auto II      = static_cast<size_t>(RepcbExternalVariables::II);
        const auto PMW     = static_cast<size_t>(RepcbExternalVariables::PMW);
        const auto QMV     = static_cast<size_t>(RepcbExternalVariables::QMV);
        const auto FREQ    = static_cast<size_t>(RepcbExternalVariables::FREQ);
        const auto VAUX    = static_cast<size_t>(RepcbExternalVariables::VAUX);
        const auto QAUX    = static_cast<size_t>(RepcbExternalVariables::QAUX);
        const auto PAUX    = static_cast<size_t>(RepcbExternalVariables::PAUX);
        const auto VREF    = static_cast<size_t>(RepcbExternalVariables::VREF);
        const auto QREF    = static_cast<size_t>(RepcbExternalVariables::QREF);
        const auto PFAREF  = static_cast<size_t>(RepcbExternalVariables::PFAREF);
        const auto PREF    = static_cast<size_t>(RepcbExternalVariables::PREF);
        const auto FREQREF = static_cast<size_t>(RepcbExternalVariables::FREQREF);
        const auto WREF1   = static_cast<size_t>(RepcbExternalVariables::WREF1);
        const auto WREF2   = static_cast<size_t>(RepcbExternalVariables::WREF2);
        const auto WREF3   = static_cast<size_t>(RepcbExternalVariables::WREF3);
        const auto WREF4   = static_cast<size_t>(RepcbExternalVariables::WREF4);
        const auto WREF5   = static_cast<size_t>(RepcbExternalVariables::WREF5);
        const auto WREF6   = static_cast<size_t>(RepcbExternalVariables::WREF6);
        const auto WREF7   = static_cast<size_t>(RepcbExternalVariables::WREF7);
        const auto WREF8   = static_cast<size_t>(RepcbExternalVariables::WREF8);
        const auto WREF9   = static_cast<size_t>(RepcbExternalVariables::WREF9);
        const auto WREF10  = static_cast<size_t>(RepcbExternalVariables::WREF10);
        const auto PREF1   = static_cast<size_t>(RepcbExternalVariables::PREF1);
        const auto PREF2   = static_cast<size_t>(RepcbExternalVariables::PREF2);
        const auto PREF3   = static_cast<size_t>(RepcbExternalVariables::PREF3);
        const auto PREF4   = static_cast<size_t>(RepcbExternalVariables::PREF4);
        const auto PREF5   = static_cast<size_t>(RepcbExternalVariables::PREF5);
        const auto PREF6   = static_cast<size_t>(RepcbExternalVariables::PREF6);
        const auto PREF7   = static_cast<size_t>(RepcbExternalVariables::PREF7);
        const auto PREF8   = static_cast<size_t>(RepcbExternalVariables::PREF8);
        const auto PREF9   = static_cast<size_t>(RepcbExternalVariables::PREF9);
        const auto PREF10  = static_cast<size_t>(RepcbExternalVariables::PREF10);

        const ScalarT vmeas = y[VMEAS];
        const ScalarT qmeas = y[QMEAS];
        const ScalarT xpiq  = y[XPIQ];
        const ScalarT xqlag = y[XQLAG];
        const ScalarT pmeas = y[PMEAS];
        const ScalarT xpip  = y[XPIP];
        const ScalarT plag  = y[PLAG];
        const ScalarT wo1   = y[WO1];
        const ScalarT wo2   = y[WO2];
        const ScalarT wo3   = y[WO3];
        const ScalarT wo4   = y[WO4];
        const ScalarT wo5   = y[WO5];
        const ScalarT wo6   = y[WO6];
        const ScalarT wo7   = y[WO7];
        const ScalarT wo8   = y[WO8];
        const ScalarT wo9   = y[WO9];
        const ScalarT wo10  = y[WO10];
        const ScalarT po1   = y[PO1];
        const ScalarT po2   = y[PO2];
        const ScalarT po3   = y[PO3];
        const ScalarT po4   = y[PO4];
        const ScalarT po5   = y[PO5];
        const ScalarT po6   = y[PO6];
        const ScalarT po7   = y[PO7];
        const ScalarT po8   = y[PO8];
        const ScalarT po9   = y[PO9];
        const ScalarT po10  = y[PO10];
        const ScalarT qpi   = y[QPI];
        const ScalarT ppi   = y[PPI];
        const ScalarT wext  = y[WEXT];
        const ScalarT pext  = y[PEXT];

        const ScalarT vmeas_dot = yp[VMEAS];
        const ScalarT qmeas_dot = yp[QMEAS];
        const ScalarT xpiq_dot  = yp[XPIQ];
        const ScalarT xqlag_dot = yp[XQLAG];
        const ScalarT pmeas_dot = yp[PMEAS];
        const ScalarT xpip_dot  = yp[XPIP];
        const ScalarT plag_dot  = yp[PLAG];
        const ScalarT wo1_dot   = yp[WO1];
        const ScalarT wo2_dot   = yp[WO2];
        const ScalarT wo3_dot   = yp[WO3];
        const ScalarT wo4_dot   = yp[WO4];
        const ScalarT wo5_dot   = yp[WO5];
        const ScalarT wo6_dot   = yp[WO6];
        const ScalarT wo7_dot   = yp[WO7];
        const ScalarT wo8_dot   = yp[WO8];
        const ScalarT wo9_dot   = yp[WO9];
        const ScalarT wo10_dot  = yp[WO10];
        const ScalarT po1_dot   = yp[PO1];
        const ScalarT po2_dot   = yp[PO2];
        const ScalarT po3_dot   = yp[PO3];
        const ScalarT po4_dot   = yp[PO4];
        const ScalarT po5_dot   = yp[PO5];
        const ScalarT po6_dot   = yp[PO6];
        const ScalarT po7_dot   = yp[PO7];
        const ScalarT po8_dot   = yp[PO8];
        const ScalarT po9_dot   = yp[PO9];
        const ScalarT po10_dot  = yp[PO10];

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
        const ScalarT pfaref  = ws[PFAREF];
        const ScalarT pref    = this->toComponentBase(ws[PREF]);
        const ScalarT freqref = ws[FREQREF];
        const ScalarT wref1   = ws[WREF1];
        const ScalarT wref2   = ws[WREF2];
        const ScalarT wref3   = ws[WREF3];
        const ScalarT wref4   = ws[WREF4];
        const ScalarT wref5   = ws[WREF5];
        const ScalarT wref6   = ws[WREF6];
        const ScalarT wref7   = ws[WREF7];
        const ScalarT wref8   = ws[WREF8];
        const ScalarT wref9   = ws[WREF9];
        const ScalarT wref10  = ws[WREF10];
        const ScalarT pref1   = ws[PREF1];
        const ScalarT pref2   = ws[PREF2];
        const ScalarT pref3   = ws[PREF3];
        const ScalarT pref4   = ws[PREF4];
        const ScalarT pref5   = ws[PREF5];
        const ScalarT pref6   = ws[PREF6];
        const ScalarT pref7   = ws[PREF7];
        const ScalarT pref8   = ws[PREF8];
        const ScalarT pref9   = ws[PREF9];
        const ScalarT pref10  = ws[PREF10];

        const ScalarT ec  = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);
        const ScalarT vtr = wb[0];
        const ScalarT vti = wb[1];

        const ScalarT vcr  = vtr - Rc_ * ir + Xc_ * ii;
        const ScalarT vci  = vti - Rc_ * ii - Xc_ * ir;
        const ScalarT vldc = std::sqrt(vcr * vcr + vci * vci);
        const ScalarT sfrz = Math::above(ec, Vfrz_);
        const ScalarT erq  = v_on_ * (vref + vaux - vmeas) + q_on_ * (qref + qaux - qmeas) + pf_on_ * (pmeas * std::tan(pfaref) - qmeas);
        const ScalarT eql  = Math::clamp(Math::deadband2(erq, -dbd_, dbd_), emin_, emax_);
        const ScalarT ef   = Math::deadband2(W0_ * (freqref - freq), W0_ * fdbd1_, W0_ * fdbd2_);
        const ScalarT epl  = freq_on_ * Math::clamp(pref + paux - pmeas + droop(ef, Ddn_, Dup_) / W0_, femin_, femax_);

        f[VMEAS] = -vmeas_dot + (comp_on_ * vldc + (ONE<RealT> - comp_on_) * (ec + Kc_ * qmv) - vmeas) / Tfltr_;
        f[QMEAS] = -qmeas_dot + (qmv - qmeas) / Tfltr_;
        f[XPIQ]  = -xpiq_dot + sfrz * (rateq_ * (qpi - Math::clamp(xpiq, Qmin_, Qmax_)) + intq_ * Math::antiwindup(xpiq, eql, Qmin_, Qmax_));
        f[XQLAG] = -xqlag_dot + (qpi - xqlag) / Tfv_;
        f[PMEAS] = -pmeas_dot + (pmw - pmeas) / Tp_;
        f[XPIP]  = -xpip_dot + ratep_ * (ppi - Math::clamp(xpip, Pmin_, Pmax_)) + intp_ * Math::antiwindup(xpip, epl, Pmin_, Pmax_);
        f[PLAG]  = -plag_dot + (ppi - plag) / Tlag_;
        f[WO1]   = -wo1_dot + (Kw1_ * (wref1 + wext) - wo1) / Tw1_;
        f[WO2]   = -wo2_dot + (Kw2_ * (wref2 + wext) - wo2) / Tw2_;
        f[WO3]   = -wo3_dot + (Kw3_ * (wref3 + wext) - wo3) / Tw3_;
        f[WO4]   = -wo4_dot + (Kw4_ * (wref4 + wext) - wo4) / Tw4_;
        f[WO5]   = -wo5_dot + (Kw5_ * (wref5 + wext) - wo5) / Tw5_;
        f[WO6]   = -wo6_dot + (Kw6_ * (wref6 + wext) - wo6) / Tw6_;
        f[WO7]   = -wo7_dot + (Kw7_ * (wref7 + wext) - wo7) / Tw7_;
        f[WO8]   = -wo8_dot + (Kw8_ * (wref8 + wext) - wo8) / Tw8_;
        f[WO9]   = -wo9_dot + (Kw9_ * (wref9 + wext) - wo9) / Tw9_;
        f[WO10]  = -wo10_dot + (Kw10_ * (wref10 + wext) - wo10) / Tw10_;
        f[PO1]   = -po1_dot + (Kz1_ * (pref1 + pext) - po1) / Tw1_;
        f[PO2]   = -po2_dot + (Kz2_ * (pref2 + pext) - po2) / Tw2_;
        f[PO3]   = -po3_dot + (Kz3_ * (pref3 + pext) - po3) / Tw3_;
        f[PO4]   = -po4_dot + (Kz4_ * (pref4 + pext) - po4) / Tw4_;
        f[PO5]   = -po5_dot + (Kz5_ * (pref5 + pext) - po5) / Tw5_;
        f[PO6]   = -po6_dot + (Kz6_ * (pref6 + pext) - po6) / Tw6_;
        f[PO7]   = -po7_dot + (Kz7_ * (pref7 + pext) - po7) / Tw7_;
        f[PO8]   = -po8_dot + (Kz8_ * (pref8 + pext) - po8) / Tw8_;
        f[PO9]   = -po9_dot + (Kz9_ * (pref9 + pext) - po9) / Tw9_;
        f[PO10]  = -po10_dot + (Kz10_ * (pref10 + pext) - po10) / Tw10_;
        f[QPI]   = -qpi + Math::clamp(Kp_ * eql + xpiq, Qmin_, Qmax_);
        f[PPI]   = -ppi + Math::clamp(Kpg_ * epl + xpip, Pmin_, Pmax_);
        f[WEXT]  = -this->toComponentBase(wext) + Math::leadlag(qpi, xqlag, Tft_, Tfv_);
        f[PEXT]  = -this->toComponentBase(pext) + freq_on_ * plag;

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
      typename Repcb<scalar_type, index_type>::RealT Repcb<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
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
      __attribute__((always_inline)) inline scalar_type Repcb<scalar_type, index_type>::droop(ScalarT error, RealT down, RealT up)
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
      typename Repcb<scalar_type, index_type>::RealT Repcb<scalar_type, index_type>::bisect(RealT a, RealT b, FuncT residual)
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
      typename Repcb<scalar_type, index_type>::RealT Repcb<scalar_type, index_type>::inverseDeadband(RealT value, RealT lower, RealT upper)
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
      void Repcb<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Repcb");

        MVABase_   = reader.readReal(Params::MVABase).value_or(MVABase_);
        RefFlag_   = reader.readInteger(Params::RefFlag).value_or(RefFlag_);
        VcompFlag_ = reader.readBool(Params::VcompFlag).value_or(VcompFlag_);
        Freqflag_  = reader.readBool(Params::Freqflag).value_or(Freqflag_);
        Tfltr_     = reader.readNonNegative(Params::Tfltr).value_or(Tfltr_);
        Kp_        = reader.readNonNegative(Params::Kp).value_or(Kp_);
        Ki_        = reader.readNonNegative(Params::Ki).value_or(Ki_);
        Tft_       = reader.readNonNegative(Params::Tft).value_or(Tft_);
        Tfv_       = reader.readNonNegative(Params::Tfv).value_or(Tfv_);
        Vfrz_      = reader.readNonNegative(Params::Vfrz).value_or(Vfrz_);
        Rc_        = reader.readReal(Params::Rc).value_or(Rc_);
        Xc_        = reader.readReal(Params::Xc).value_or(Xc_);
        Kc_        = reader.readReal(Params::Kc).value_or(Kc_);
        emax_      = reader.readReal(Params::emax).value_or(emax_);
        emin_      = reader.readReal(Params::emin).value_or(emin_);
        dbd_       = reader.readNonNegative(Params::dbd).value_or(dbd_);
        Qmax_      = reader.readReal(Params::Qmax).value_or(Qmax_);
        Qmin_      = reader.readReal(Params::Qmin).value_or(Qmin_);
        Kpg_       = reader.readNonNegative(Params::Kpg).value_or(Kpg_);
        Kig_       = reader.readNonNegative(Params::Kig).value_or(Kig_);
        Tp_        = reader.readNonNegative(Params::Tp).value_or(Tp_);
        fdbd1_     = reader.readReal(Params::fdbd1).value_or(fdbd1_);
        fdbd2_     = reader.readNonNegative(Params::fdbd2).value_or(fdbd2_);
        femax_     = reader.readReal(Params::femax).value_or(femax_);
        femin_     = reader.readReal(Params::femin).value_or(femin_);
        Pmax_      = reader.readReal(Params::Pmax).value_or(Pmax_);
        Pmin_      = reader.readReal(Params::Pmin).value_or(Pmin_);
        Tlag_      = reader.readNonNegative(Params::Tlag).value_or(Tlag_);
        Ddn_       = reader.readNonNegative(Params::Ddn).value_or(Ddn_);
        Dup_       = reader.readNonNegative(Params::Dup).value_or(Dup_);
        Kw1_       = reader.readNonNegative(Params::Kw1).value_or(Kw1_);
        Kz1_       = reader.readNonNegative(Params::Kz1).value_or(Kz1_);
        Tw1_       = reader.readNonNegative(Params::Tw1).value_or(Tw1_);
        Kw2_       = reader.readNonNegative(Params::Kw2).value_or(Kw2_);
        Kz2_       = reader.readNonNegative(Params::Kz2).value_or(Kz2_);
        Tw2_       = reader.readNonNegative(Params::Tw2).value_or(Tw2_);
        Kw3_       = reader.readNonNegative(Params::Kw3).value_or(Kw3_);
        Kz3_       = reader.readNonNegative(Params::Kz3).value_or(Kz3_);
        Tw3_       = reader.readNonNegative(Params::Tw3).value_or(Tw3_);
        Kw4_       = reader.readNonNegative(Params::Kw4).value_or(Kw4_);
        Kz4_       = reader.readNonNegative(Params::Kz4).value_or(Kz4_);
        Tw4_       = reader.readNonNegative(Params::Tw4).value_or(Tw4_);
        Kw5_       = reader.readNonNegative(Params::Kw5).value_or(Kw5_);
        Kz5_       = reader.readNonNegative(Params::Kz5).value_or(Kz5_);
        Tw5_       = reader.readNonNegative(Params::Tw5).value_or(Tw5_);
        Kw6_       = reader.readNonNegative(Params::Kw6).value_or(Kw6_);
        Kz6_       = reader.readNonNegative(Params::Kz6).value_or(Kz6_);
        Tw6_       = reader.readNonNegative(Params::Tw6).value_or(Tw6_);
        Kw7_       = reader.readNonNegative(Params::Kw7).value_or(Kw7_);
        Kz7_       = reader.readNonNegative(Params::Kz7).value_or(Kz7_);
        Tw7_       = reader.readNonNegative(Params::Tw7).value_or(Tw7_);
        Kw8_       = reader.readNonNegative(Params::Kw8).value_or(Kw8_);
        Kz8_       = reader.readNonNegative(Params::Kz8).value_or(Kz8_);
        Tw8_       = reader.readNonNegative(Params::Tw8).value_or(Tw8_);
        Kw9_       = reader.readNonNegative(Params::Kw9).value_or(Kw9_);
        Kz9_       = reader.readNonNegative(Params::Kz9).value_or(Kz9_);
        Tw9_       = reader.readNonNegative(Params::Tw9).value_or(Tw9_);
        Kw10_      = reader.readNonNegative(Params::Kw10).value_or(Kw10_);
        Kz10_      = reader.readNonNegative(Params::Kz10).value_or(Kz10_);
        Tw10_      = reader.readNonNegative(Params::Tw10).value_or(Tw10_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Repcb<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::wext, [this]
                      { return y_.getData()[static_cast<size_t>(RepcbInternalVariables::WEXT)]; });
        monitor_->set(Variable::pext, [this]
                      { return y_.getData()[static_cast<size_t>(RepcbInternalVariables::PEXT)]; });
        monitor_->set(Variable::vmeas, [this]
                      { return y_.getData()[static_cast<size_t>(RepcbInternalVariables::VMEAS)]; });
        monitor_->set(Variable::qmeas, [this]
                      { return y_.getData()[static_cast<size_t>(RepcbInternalVariables::QMEAS)]; });
        monitor_->set(Variable::pmeas, [this]
                      { return y_.getData()[static_cast<size_t>(RepcbInternalVariables::PMEAS)]; });
        monitor_->set(Variable::wo1, [this]
                      { return y_.getData()[static_cast<size_t>(RepcbInternalVariables::WO1)]; });
        monitor_->set(Variable::wo2, [this]
                      { return y_.getData()[static_cast<size_t>(RepcbInternalVariables::WO2)]; });
        monitor_->set(Variable::wo3, [this]
                      { return y_.getData()[static_cast<size_t>(RepcbInternalVariables::WO3)]; });
        monitor_->set(Variable::wo4, [this]
                      { return y_.getData()[static_cast<size_t>(RepcbInternalVariables::WO4)]; });
        monitor_->set(Variable::wo5, [this]
                      { return y_.getData()[static_cast<size_t>(RepcbInternalVariables::WO5)]; });
        monitor_->set(Variable::wo6, [this]
                      { return y_.getData()[static_cast<size_t>(RepcbInternalVariables::WO6)]; });
        monitor_->set(Variable::wo7, [this]
                      { return y_.getData()[static_cast<size_t>(RepcbInternalVariables::WO7)]; });
        monitor_->set(Variable::wo8, [this]
                      { return y_.getData()[static_cast<size_t>(RepcbInternalVariables::WO8)]; });
        monitor_->set(Variable::wo9, [this]
                      { return y_.getData()[static_cast<size_t>(RepcbInternalVariables::WO9)]; });
        monitor_->set(Variable::wo10, [this]
                      { return y_.getData()[static_cast<size_t>(RepcbInternalVariables::WO10)]; });
        monitor_->set(Variable::po1, [this]
                      { return y_.getData()[static_cast<size_t>(RepcbInternalVariables::PO1)]; });
        monitor_->set(Variable::po2, [this]
                      { return y_.getData()[static_cast<size_t>(RepcbInternalVariables::PO2)]; });
        monitor_->set(Variable::po3, [this]
                      { return y_.getData()[static_cast<size_t>(RepcbInternalVariables::PO3)]; });
        monitor_->set(Variable::po4, [this]
                      { return y_.getData()[static_cast<size_t>(RepcbInternalVariables::PO4)]; });
        monitor_->set(Variable::po5, [this]
                      { return y_.getData()[static_cast<size_t>(RepcbInternalVariables::PO5)]; });
        monitor_->set(Variable::po6, [this]
                      { return y_.getData()[static_cast<size_t>(RepcbInternalVariables::PO6)]; });
        monitor_->set(Variable::po7, [this]
                      { return y_.getData()[static_cast<size_t>(RepcbInternalVariables::PO7)]; });
        monitor_->set(Variable::po8, [this]
                      { return y_.getData()[static_cast<size_t>(RepcbInternalVariables::PO8)]; });
        monitor_->set(Variable::po9, [this]
                      { return y_.getData()[static_cast<size_t>(RepcbInternalVariables::PO9)]; });
        monitor_->set(Variable::po10, [this]
                      { return y_.getData()[static_cast<size_t>(RepcbInternalVariables::PO10)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Repcb<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Repcb: Tfltr, Tfv, Tp, Tlag, Tw1, Tw2, Tw3, Tw4, Tw5, Tw6, Tw7, Tw8, Tw9, and Tw10 below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Repcb<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tfltr_ < TIME_CONSTANT_MINIMUM || Tfv_ < TIME_CONSTANT_MINIMUM || Tp_ < TIME_CONSTANT_MINIMUM || Tlag_ < TIME_CONSTANT_MINIMUM || Tw1_ < TIME_CONSTANT_MINIMUM || Tw2_ < TIME_CONSTANT_MINIMUM || Tw3_ < TIME_CONSTANT_MINIMUM || Tw4_ < TIME_CONSTANT_MINIMUM || Tw5_ < TIME_CONSTANT_MINIMUM || Tw6_ < TIME_CONSTANT_MINIMUM || Tw7_ < TIME_CONSTANT_MINIMUM || Tw8_ < TIME_CONSTANT_MINIMUM || Tw9_ < TIME_CONSTANT_MINIMUM || Tw10_ < TIME_CONSTANT_MINIMUM)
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
        Tw1_   = std::max(Tw1_, TIME_CONSTANT_MINIMUM);
        Tw2_   = std::max(Tw2_, TIME_CONSTANT_MINIMUM);
        Tw3_   = std::max(Tw3_, TIME_CONSTANT_MINIMUM);
        Tw4_   = std::max(Tw4_, TIME_CONSTANT_MINIMUM);
        Tw5_   = std::max(Tw5_, TIME_CONSTANT_MINIMUM);
        Tw6_   = std::max(Tw6_, TIME_CONSTANT_MINIMUM);
        Tw7_   = std::max(Tw7_, TIME_CONSTANT_MINIMUM);
        Tw8_   = std::max(Tw8_, TIME_CONSTANT_MINIMUM);
        Tw9_   = std::max(Tw9_, TIME_CONSTANT_MINIMUM);
        Tw10_  = std::max(Tw10_, TIME_CONSTANT_MINIMUM);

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
      scalar_type& Repcb<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Repcb<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
