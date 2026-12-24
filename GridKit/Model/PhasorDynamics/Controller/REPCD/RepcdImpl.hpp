/**
 * @file RepcdImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the REPCD plant control model.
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
#include <GridKit/Model/PhasorDynamics/Controller/REPCD/Repcd.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REPCD/RepcdData.hpp>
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
       * @brief Construct a REPCD plant control from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Repcd<scalar_type, index_type>::Repcd(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<RepcdInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Repcd<scalar_type, index_type>::~Repcd()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Repcd<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Repcd<scalar_type, index_type>::allocate()
      {
        const auto QO1 = static_cast<size_t>(RepcdInternalVariables::QO1);
        const auto QO2 = static_cast<size_t>(RepcdInternalVariables::QO2);
        const auto QO3 = static_cast<size_t>(RepcdInternalVariables::QO3);
        const auto QO4 = static_cast<size_t>(RepcdInternalVariables::QO4);
        const auto QO5 = static_cast<size_t>(RepcdInternalVariables::QO5);
        const auto QO6 = static_cast<size_t>(RepcdInternalVariables::QO6);
        const auto PO1 = static_cast<size_t>(RepcdInternalVariables::PO1);
        const auto PO2 = static_cast<size_t>(RepcdInternalVariables::PO2);
        const auto PO3 = static_cast<size_t>(RepcdInternalVariables::PO3);
        const auto PO4 = static_cast<size_t>(RepcdInternalVariables::PO4);
        const auto PO5 = static_cast<size_t>(RepcdInternalVariables::PO5);
        const auto PO6 = static_cast<size_t>(RepcdInternalVariables::PO6);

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

        const auto signal_size = Utilities::enum_size<RepcdExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<RepcdSignalOutputs::qo1>())
        {
          port.link(&y[QO1], &(this->getVariableIndex(static_cast<IdxT>(QO1))));
        }
        if (auto port = ports_.out.template get<RepcdSignalOutputs::qo2>())
        {
          port.link(&y[QO2], &(this->getVariableIndex(static_cast<IdxT>(QO2))));
        }
        if (auto port = ports_.out.template get<RepcdSignalOutputs::qo3>())
        {
          port.link(&y[QO3], &(this->getVariableIndex(static_cast<IdxT>(QO3))));
        }
        if (auto port = ports_.out.template get<RepcdSignalOutputs::qo4>())
        {
          port.link(&y[QO4], &(this->getVariableIndex(static_cast<IdxT>(QO4))));
        }
        if (auto port = ports_.out.template get<RepcdSignalOutputs::qo5>())
        {
          port.link(&y[QO5], &(this->getVariableIndex(static_cast<IdxT>(QO5))));
        }
        if (auto port = ports_.out.template get<RepcdSignalOutputs::qo6>())
        {
          port.link(&y[QO6], &(this->getVariableIndex(static_cast<IdxT>(QO6))));
        }
        if (auto port = ports_.out.template get<RepcdSignalOutputs::po1>())
        {
          port.link(&y[PO1], &(this->getVariableIndex(static_cast<IdxT>(PO1))));
        }
        if (auto port = ports_.out.template get<RepcdSignalOutputs::po2>())
        {
          port.link(&y[PO2], &(this->getVariableIndex(static_cast<IdxT>(PO2))));
        }
        if (auto port = ports_.out.template get<RepcdSignalOutputs::po3>())
        {
          port.link(&y[PO3], &(this->getVariableIndex(static_cast<IdxT>(PO3))));
        }
        if (auto port = ports_.out.template get<RepcdSignalOutputs::po4>())
        {
          port.link(&y[PO4], &(this->getVariableIndex(static_cast<IdxT>(PO4))));
        }
        if (auto port = ports_.out.template get<RepcdSignalOutputs::po5>())
        {
          port.link(&y[PO5], &(this->getVariableIndex(static_cast<IdxT>(PO5))));
        }
        if (auto port = ports_.out.template get<RepcdSignalOutputs::po6>())
        {
          port.link(&y[PO6], &(this->getVariableIndex(static_cast<IdxT>(PO6))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the REPCD configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Repcd<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Repcd");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "MVABase must be positive");
        checks.check(RefFlag_ == 0 || RefFlag_ == 1 || RefFlag_ == 2, "RefFlag must be 0, 1 or 2");
        checks.check(MSSFlag_ == 0, "MSSFlag must be 0; shunt switching is not modeled");
        checks.check(Tfrz_ == ZERO<RealT>, "Tfrz must be 0; the release delay is not modeled");
        checks.check(Pefd_Flag_ || (Kig_ == ZERO<RealT> && Kpg_ > ZERO<RealT>), "Pefd_Flag = 0 needs a zero Kig and a positive Kpg");
        checks.check(!Ffwrd_Flag_ || (Pefd_Flag_ && Kig_ > ZERO<RealT>), "Ffwrd_Flag needs Pefd_Flag and a positive Kig");
        checks.check(emin_ < ZERO<RealT> && emax_ > ZERO<RealT>, "emin must be negative and emax positive");
        checks.check(dbd1_ <= ZERO<RealT>, "dbd1 must not be positive");
        checks.check(Vfrz_ < Vfrzhigh_, "Vfrz must be less than Vfrzhigh");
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
        checks.check((MVABase1_ > ZERO<RealT> || (Kw1_ == ZERO<RealT> && Kz1_ == ZERO<RealT>) ) && (MVABase2_ > ZERO<RealT> || (Kw2_ == ZERO<RealT> && Kz2_ == ZERO<RealT>) ) && (MVABase3_ > ZERO<RealT> || (Kw3_ == ZERO<RealT> && Kz3_ == ZERO<RealT>) ) && (MVABase4_ > ZERO<RealT> || (Kw4_ == ZERO<RealT> && Kz4_ == ZERO<RealT>) ) && (MVABase5_ > ZERO<RealT> || (Kw5_ == ZERO<RealT> && Kz5_ == ZERO<RealT>) ) && (MVABase6_ > ZERO<RealT> || (Kw6_ == ZERO<RealT> && Kz6_ == ZERO<RealT>) ), "a device with a weight needs a positive MVABase");
        checks.check((Kw1_ >= ZERO<RealT> && Kw2_ >= ZERO<RealT> && Kw3_ >= ZERO<RealT> && Kw4_ >= ZERO<RealT> && Kw5_ >= ZERO<RealT> && Kw6_ >= ZERO<RealT>) || ((Kw1_ < ZERO<RealT> || MVABase1_ == ZERO<RealT>) && (Kw2_ < ZERO<RealT> || MVABase2_ == ZERO<RealT>) && (Kw3_ < ZERO<RealT> || MVABase3_ == ZERO<RealT>) && (Kw4_ < ZERO<RealT> || MVABase4_ == ZERO<RealT>) && (Kw5_ < ZERO<RealT> || MVABase5_ == ZERO<RealT>) && (Kw6_ < ZERO<RealT> || MVABase6_ == ZERO<RealT>) ), "Kw must be nonnegative, or negative for every device");
        checks.check(!QVFlag_ || Kw1_ != ZERO<RealT> || Kw2_ != ZERO<RealT> || Kw3_ != ZERO<RealT> || Kw4_ != ZERO<RealT> || Kw5_ != ZERO<RealT> || Kw6_ != ZERO<RealT>, "QVFlag needs a nonzero Kw");
        checks.check(!Freqflag_ || Kz1_ > ZERO<RealT> || Kz2_ > ZERO<RealT> || Kz3_ > ZERO<RealT> || Kz4_ > ZERO<RealT> || Kz5_ > ZERO<RealT> || Kz6_ > ZERO<RealT>, "Freqflag needs a positive Kz");
        checks.check(Qmin1_ <= Qmax1_ && Pmin1_ <= Pmax1_ && Qmin2_ <= Qmax2_ && Pmin2_ <= Pmax2_ && Qmin3_ <= Qmax3_ && Pmin3_ <= Pmax3_ && Qmin4_ <= Qmax4_ && Pmin4_ <= Pmax4_ && Qmin5_ <= Qmax5_ && Pmin5_ <= Pmax5_ && Qmin6_ <= Qmax6_ && Pmin6_ <= Pmax6_, "the device minimum limits must not exceed the maximum limits");
        checks.check(ports_.in.template get<RepcdSignalInputs::ir>().connected(), "ir input signal must be assigned");
        checks.check(ports_.in.template get<RepcdSignalInputs::ii>().connected(), "ii input signal must be assigned");
        checks.check(ports_.in.template get<RepcdSignalInputs::p>().connected(), "p input signal must be assigned");
        checks.check(ports_.in.template get<RepcdSignalInputs::q>().connected(), "q input signal must be assigned");

        auto check_attached_signal = [&]<RepcdSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<RepcdSignalInputs::ir>("ir");
        check_attached_signal.template operator()<RepcdSignalInputs::ii>("ii");
        check_attached_signal.template operator()<RepcdSignalInputs::p>("p");
        check_attached_signal.template operator()<RepcdSignalInputs::q>("q");
        check_attached_signal.template operator()<RepcdSignalInputs::freq>("freq");
        check_attached_signal.template operator()<RepcdSignalInputs::vaux>("vaux");
        check_attached_signal.template operator()<RepcdSignalInputs::qaux>("qaux");
        check_attached_signal.template operator()<RepcdSignalInputs::paux>("paux");
        check_attached_signal.template operator()<RepcdSignalInputs::vref>("vref");
        check_attached_signal.template operator()<RepcdSignalInputs::qref>("qref");
        check_attached_signal.template operator()<RepcdSignalInputs::qpratio>("qpratio");
        check_attached_signal.template operator()<RepcdSignalInputs::pref>("pref");
        check_attached_signal.template operator()<RepcdSignalInputs::freqref>("freqref");
        check_attached_signal.template operator()<RepcdSignalInputs::qref1>("qref1");
        check_attached_signal.template operator()<RepcdSignalInputs::qref2>("qref2");
        check_attached_signal.template operator()<RepcdSignalInputs::qref3>("qref3");
        check_attached_signal.template operator()<RepcdSignalInputs::qref4>("qref4");
        check_attached_signal.template operator()<RepcdSignalInputs::qref5>("qref5");
        check_attached_signal.template operator()<RepcdSignalInputs::qref6>("qref6");
        check_attached_signal.template operator()<RepcdSignalInputs::pref1>("pref1");
        check_attached_signal.template operator()<RepcdSignalInputs::pref2>("pref2");
        check_attached_signal.template operator()<RepcdSignalInputs::pref3>("pref3");
        check_attached_signal.template operator()<RepcdSignalInputs::pref4>("pref4");
        check_attached_signal.template operator()<RepcdSignalInputs::pref5>("pref5");
        check_attached_signal.template operator()<RepcdSignalInputs::pref6>("pref6");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Repcd<scalar_type, index_type>::initialize()
      {
        const auto VMEAS = static_cast<size_t>(RepcdInternalVariables::VMEAS);
        const auto QMEAS = static_cast<size_t>(RepcdInternalVariables::QMEAS);
        const auto XPIQ  = static_cast<size_t>(RepcdInternalVariables::XPIQ);
        const auto XQLAG = static_cast<size_t>(RepcdInternalVariables::XQLAG);
        const auto PMEAS = static_cast<size_t>(RepcdInternalVariables::PMEAS);
        const auto XPIP  = static_cast<size_t>(RepcdInternalVariables::XPIP);
        const auto PLAG  = static_cast<size_t>(RepcdInternalVariables::PLAG);
        const auto QCOMP = static_cast<size_t>(RepcdInternalVariables::QCOMP);
        const auto VREG  = static_cast<size_t>(RepcdInternalVariables::VREG);
        const auto FMEAS = static_cast<size_t>(RepcdInternalVariables::FMEAS);
        const auto PSET  = static_cast<size_t>(RepcdInternalVariables::PSET);
        const auto QSET  = static_cast<size_t>(RepcdInternalVariables::QSET);
        const auto QRL   = static_cast<size_t>(RepcdInternalVariables::QRL);
        const auto QO1   = static_cast<size_t>(RepcdInternalVariables::QO1);
        const auto QO2   = static_cast<size_t>(RepcdInternalVariables::QO2);
        const auto QO3   = static_cast<size_t>(RepcdInternalVariables::QO3);
        const auto QO4   = static_cast<size_t>(RepcdInternalVariables::QO4);
        const auto QO5   = static_cast<size_t>(RepcdInternalVariables::QO5);
        const auto QO6   = static_cast<size_t>(RepcdInternalVariables::QO6);
        const auto PO1   = static_cast<size_t>(RepcdInternalVariables::PO1);
        const auto PO2   = static_cast<size_t>(RepcdInternalVariables::PO2);
        const auto PO3   = static_cast<size_t>(RepcdInternalVariables::PO3);
        const auto PO4   = static_cast<size_t>(RepcdInternalVariables::PO4);
        const auto PO5   = static_cast<size_t>(RepcdInternalVariables::PO5);
        const auto PO6   = static_cast<size_t>(RepcdInternalVariables::PO6);
        const auto QPI   = static_cast<size_t>(RepcdInternalVariables::QPI);
        const auto PPI   = static_cast<size_t>(RepcdInternalVariables::PPI);
        const auto QEXT  = static_cast<size_t>(RepcdInternalVariables::QEXT);
        const auto PEXT  = static_cast<size_t>(RepcdInternalVariables::PEXT);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Repcd: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT qo1 = static_cast<RealT>(y[QO1]);
        const RealT qo2 = static_cast<RealT>(y[QO2]);
        const RealT qo3 = static_cast<RealT>(y[QO3]);
        const RealT qo4 = static_cast<RealT>(y[QO4]);
        const RealT qo5 = static_cast<RealT>(y[QO5]);
        const RealT qo6 = static_cast<RealT>(y[QO6]);
        const RealT po1 = static_cast<RealT>(y[PO1]);
        const RealT po2 = static_cast<RealT>(y[PO2]);
        const RealT po3 = static_cast<RealT>(y[PO3]);
        const RealT po4 = static_cast<RealT>(y[PO4]);
        const RealT po5 = static_cast<RealT>(y[PO5]);
        const RealT po6 = static_cast<RealT>(y[PO6]);
        const RealT vtr = static_cast<RealT>(Vr());
        const RealT vti = static_cast<RealT>(Vi());
        const RealT ec  = std::sqrt(vtr * vtr + vti * vti);

        if (auto port = ports_.in.template get<RepcdSignalInputs::ir>())
        {
          ir_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<RepcdSignalInputs::ii>())
        {
          ii_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<RepcdSignalInputs::p>())
        {
          pmw_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<RepcdSignalInputs::q>())
        {
          qmv_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<RepcdSignalInputs::freq>())
        {
          freq_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<RepcdSignalInputs::vaux>())
        {
          vaux_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<RepcdSignalInputs::qaux>())
        {
          qaux_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<RepcdSignalInputs::paux>())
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

        ret = std::isfinite(qo1) && std::isfinite(qo2) && std::isfinite(qo3) && std::isfinite(qo4) && std::isfinite(qo5) && std::isfinite(qo6) && std::isfinite(po1) && std::isfinite(po2) && std::isfinite(po3) && std::isfinite(po4) && std::isfinite(po5) && std::isfinite(po6) && std::isfinite(ec) && std::isfinite(ir) && std::isfinite(ii) && std::isfinite(pmw) && std::isfinite(qmv) && std::isfinite(freq) && std::isfinite(vaux) && std::isfinite(qaux) && std::isfinite(paux);
        if (!ret)
        {
          Log::error() << "Repcd: initial values must be finite\n";
          return 1;
        }

        ret = ec > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Repcd: initial bus voltage must be nonzero\n";
          return 1;
        }

        Qhi1_ = this->toSystemBase(Qmax1_ * MVABase1_ / MVABase_);
        Qlo1_ = this->toSystemBase(Qmin1_ * MVABase1_ / MVABase_);
        Phi1_ = this->toSystemBase(Pmax1_ * MVABase1_ / MVABase_);
        Plo1_ = this->toSystemBase(Pmin1_ * MVABase1_ / MVABase_);
        Qhi2_ = this->toSystemBase(Qmax2_ * MVABase2_ / MVABase_);
        Qlo2_ = this->toSystemBase(Qmin2_ * MVABase2_ / MVABase_);
        Phi2_ = this->toSystemBase(Pmax2_ * MVABase2_ / MVABase_);
        Plo2_ = this->toSystemBase(Pmin2_ * MVABase2_ / MVABase_);
        Qhi3_ = this->toSystemBase(Qmax3_ * MVABase3_ / MVABase_);
        Qlo3_ = this->toSystemBase(Qmin3_ * MVABase3_ / MVABase_);
        Phi3_ = this->toSystemBase(Pmax3_ * MVABase3_ / MVABase_);
        Plo3_ = this->toSystemBase(Pmin3_ * MVABase3_ / MVABase_);
        Qhi4_ = this->toSystemBase(Qmax4_ * MVABase4_ / MVABase_);
        Qlo4_ = this->toSystemBase(Qmin4_ * MVABase4_ / MVABase_);
        Phi4_ = this->toSystemBase(Pmax4_ * MVABase4_ / MVABase_);
        Plo4_ = this->toSystemBase(Pmin4_ * MVABase4_ / MVABase_);
        Qhi5_ = this->toSystemBase(Qmax5_ * MVABase5_ / MVABase_);
        Qlo5_ = this->toSystemBase(Qmin5_ * MVABase5_ / MVABase_);
        Phi5_ = this->toSystemBase(Pmax5_ * MVABase5_ / MVABase_);
        Plo5_ = this->toSystemBase(Pmin5_ * MVABase5_ / MVABase_);
        Qhi6_ = this->toSystemBase(Qmax6_ * MVABase6_ / MVABase_);
        Qlo6_ = this->toSystemBase(Qmin6_ * MVABase6_ / MVABase_);
        Phi6_ = this->toSystemBase(Pmax6_ * MVABase6_ / MVABase_);
        Plo6_ = this->toSystemBase(Pmin6_ * MVABase6_ / MVABase_);
        Cq_   = this->toSystemBase(ONE<RealT>);
        Qext_ = qo1 + qo2 + qo3 + qo4 + qo5 + qo6;
        if (volt_on_ > ZERO<RealT>)
        {
          const RealT unlimited  = static_cast<RealT>(1000.0);
          Qhi1_                  = unlimited;
          Qlo1_                  = -unlimited;
          Qhi2_                  = unlimited;
          Qlo2_                  = -unlimited;
          Qhi3_                  = unlimited;
          Qlo3_                  = -unlimited;
          Qhi4_                  = unlimited;
          Qlo4_                  = -unlimited;
          Qhi5_                  = unlimited;
          Qlo5_                  = -unlimited;
          Qhi6_                  = unlimited;
          Qlo6_                  = -unlimited;
          Cq_                    = ONE<RealT>;
          Qext_                 /= Wq1_ + Wq2_ + Wq3_ + Wq4_ + Wq5_ + Wq6_;
        }
        Pext_ = po1 + po2 + po3 + po4 + po5 + po6;

        ret = qo1 >= Qlo1_ && qo1 <= Qhi1_ && po1 >= Plo1_ && po1 <= Phi1_ && qo2 >= Qlo2_ && qo2 <= Qhi2_ && po2 >= Plo2_ && po2 <= Phi2_ && qo3 >= Qlo3_ && qo3 <= Qhi3_ && po3 >= Plo3_ && po3 <= Phi3_ && qo4 >= Qlo4_ && qo4 <= Qhi4_ && po4 >= Plo4_ && po4 <= Phi4_ && qo5 >= Qlo5_ && qo5 <= Qhi5_ && po5 >= Plo5_ && po5 <= Phi5_ && qo6 >= Qlo6_ && qo6 <= Qhi6_ && po6 >= Plo6_ && po6 <= Phi6_;
        if (!ret)
        {
          Log::error() << "Repcd: an initial device command is outside the limits of the device\n";
          return 1;
        }

        const RealT qext    = Qext_;
        const RealT pext    = Pext_;
        const RealT qrl     = qext / Cq_;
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
          Log::error() << "Repcd: initial reactive-power command is outside Qvmin and Qvmax\n";
          return 1;
        }

        RealT xpiq = Math::clamp(qtarget, Qvmin_, Qvmax_);
        if (QVFlag_)
        {
          xpiq = inverseClamp(qtarget, Qvmin_, Qvmax_);
        }
        const RealT qpi    = Math::clamp(xpiq, Qvmin_, Qvmax_);
        const RealT xqlag  = qpi;
        const RealT erq    = inverseDeadband(inverseClamp(ZERO<RealT>, emin_, emax_), dbd1_, dbd2_);
        const RealT vlevel = vctrl + erq - vaux;

        ret = v_on_ == ZERO<RealT> || !QVFlag_ || (vlevel > Vrefmin_ && vlevel < Vrefmax_);
        if (!ret)
        {
          Log::error() << "Repcd: initial voltage reference is outside Vrefmin and Vrefmax\n";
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
          Log::error() << "Repcd: initial reactive-power reference is outside Qrefmin and Qrefmax\n";
          return 1;
        }

        ret = pf_on_ == ZERO<RealT> || !QVFlag_ || pmeas != ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Repcd: power-factor control needs nonzero initial active power\n";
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
          Log::error() << "Repcd: initial ratio of reactive to active power is outside the power-factor limits\n";
          return 1;
        }

        const RealT erp     = inverseClamp(ZERO<RealT>, femin_, femax_);
        const RealT ptarget = plag + Tlag_ * inverseClamp(ZERO<RealT>, Prmin_, Prmax_);

        ret = !Freqflag_ || (ptarget > Pmin_ && ptarget < Pmax_);
        if (!ret)
        {
          Log::error() << "Repcd: initial active-power command is outside Pmin and Pmax\n";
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
            Log::error() << "Repcd: initial active-loop output is outside its limits\n";
            return 1;
          }
          xpip = inverseClamp(output, Lmin_, Lmax_);
          if (!Pefd_Flag_)
          {
            const RealT error = xpip / Kpg_;
            ret               = error > femin_ && error < femax_;
            if (!ret)
            {
              Log::error() << "Repcd: initial active-loop error is outside femin and femax\n";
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
        y[QEXT]  = qext;
        y[PEXT]  = pext;

        vref_set_ = voltage;
        if (auto port = ports_.in.template get<RepcdSignalInputs::vref>())
        {
          port.writeValue(vref_set_);
        }
        qref_set_ = this->toSystemBase(reactive);
        if (auto port = ports_.in.template get<RepcdSignalInputs::qref>())
        {
          port.writeValue(qref_set_);
        }
        qpratio_set_ = quotient;
        if (auto port = ports_.in.template get<RepcdSignalInputs::qpratio>())
        {
          port.writeValue(qpratio_set_);
        }
        pref_set_ = this->toSystemBase(pset + Trl_ * inverseClamp(ZERO<RealT>, dprmin_, dprmax_));
        if (auto port = ports_.in.template get<RepcdSignalInputs::pref>())
        {
          port.writeValue(pref_set_);
        }
        freqref_set_ = fmeas + ferror;
        if (auto port = ports_.in.template get<RepcdSignalInputs::freqref>())
        {
          port.writeValue(freqref_set_);
        }
        qref1_set_ = qo1;
        if (auto port = ports_.in.template get<RepcdSignalInputs::qref1>())
        {
          port.writeValue(qref1_set_);
        }
        qref2_set_ = qo2;
        if (auto port = ports_.in.template get<RepcdSignalInputs::qref2>())
        {
          port.writeValue(qref2_set_);
        }
        qref3_set_ = qo3;
        if (auto port = ports_.in.template get<RepcdSignalInputs::qref3>())
        {
          port.writeValue(qref3_set_);
        }
        qref4_set_ = qo4;
        if (auto port = ports_.in.template get<RepcdSignalInputs::qref4>())
        {
          port.writeValue(qref4_set_);
        }
        qref5_set_ = qo5;
        if (auto port = ports_.in.template get<RepcdSignalInputs::qref5>())
        {
          port.writeValue(qref5_set_);
        }
        qref6_set_ = qo6;
        if (auto port = ports_.in.template get<RepcdSignalInputs::qref6>())
        {
          port.writeValue(qref6_set_);
        }
        pref1_set_ = po1;
        if (auto port = ports_.in.template get<RepcdSignalInputs::pref1>())
        {
          port.writeValue(pref1_set_);
        }
        pref2_set_ = po2;
        if (auto port = ports_.in.template get<RepcdSignalInputs::pref2>())
        {
          port.writeValue(pref2_set_);
        }
        pref3_set_ = po3;
        if (auto port = ports_.in.template get<RepcdSignalInputs::pref3>())
        {
          port.writeValue(pref3_set_);
        }
        pref4_set_ = po4;
        if (auto port = ports_.in.template get<RepcdSignalInputs::pref4>())
        {
          port.writeValue(pref4_set_);
        }
        pref5_set_ = po5;
        if (auto port = ports_.in.template get<RepcdSignalInputs::pref5>())
        {
          port.writeValue(pref5_set_);
        }
        pref6_set_ = po6;
        if (auto port = ports_.in.template get<RepcdSignalInputs::pref6>())
        {
          port.writeValue(pref6_set_);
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
      int Repcd<scalar_type, index_type>::tagDifferentiable()
      {
        const auto VMEAS = static_cast<size_t>(RepcdInternalVariables::VMEAS);
        const auto QMEAS = static_cast<size_t>(RepcdInternalVariables::QMEAS);
        const auto XPIQ  = static_cast<size_t>(RepcdInternalVariables::XPIQ);
        const auto XQLAG = static_cast<size_t>(RepcdInternalVariables::XQLAG);
        const auto PMEAS = static_cast<size_t>(RepcdInternalVariables::PMEAS);
        const auto XPIP  = static_cast<size_t>(RepcdInternalVariables::XPIP);
        const auto PLAG  = static_cast<size_t>(RepcdInternalVariables::PLAG);
        const auto QCOMP = static_cast<size_t>(RepcdInternalVariables::QCOMP);
        const auto VREG  = static_cast<size_t>(RepcdInternalVariables::VREG);
        const auto FMEAS = static_cast<size_t>(RepcdInternalVariables::FMEAS);
        const auto PSET  = static_cast<size_t>(RepcdInternalVariables::PSET);
        const auto QSET  = static_cast<size_t>(RepcdInternalVariables::QSET);
        const auto QRL   = static_cast<size_t>(RepcdInternalVariables::QRL);
        const auto QO1   = static_cast<size_t>(RepcdInternalVariables::QO1);
        const auto QO2   = static_cast<size_t>(RepcdInternalVariables::QO2);
        const auto QO3   = static_cast<size_t>(RepcdInternalVariables::QO3);
        const auto QO4   = static_cast<size_t>(RepcdInternalVariables::QO4);
        const auto QO5   = static_cast<size_t>(RepcdInternalVariables::QO5);
        const auto QO6   = static_cast<size_t>(RepcdInternalVariables::QO6);
        const auto PO1   = static_cast<size_t>(RepcdInternalVariables::PO1);
        const auto PO2   = static_cast<size_t>(RepcdInternalVariables::PO2);
        const auto PO3   = static_cast<size_t>(RepcdInternalVariables::PO3);
        const auto PO4   = static_cast<size_t>(RepcdInternalVariables::PO4);
        const auto PO5   = static_cast<size_t>(RepcdInternalVariables::PO5);
        const auto PO6   = static_cast<size_t>(RepcdInternalVariables::PO6);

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
        tag_[QO1]   = true;
        tag_[QO2]   = true;
        tag_[QO3]   = true;
        tag_[QO4]   = true;
        tag_[QO5]   = true;
        tag_[QO6]   = true;
        tag_[PO1]   = true;
        tag_[PO2]   = true;
        tag_[PO3]   = true;
        tag_[PO4]   = true;
        tag_[PO5]   = true;
        tag_[PO6]   = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Repcd<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Repcd<scalar_type, index_type>::setSignalIndices()
      {
        const auto IR      = static_cast<size_t>(RepcdExternalVariables::IR);
        const auto II      = static_cast<size_t>(RepcdExternalVariables::II);
        const auto PMW     = static_cast<size_t>(RepcdExternalVariables::PMW);
        const auto QMV     = static_cast<size_t>(RepcdExternalVariables::QMV);
        const auto FREQ    = static_cast<size_t>(RepcdExternalVariables::FREQ);
        const auto VAUX    = static_cast<size_t>(RepcdExternalVariables::VAUX);
        const auto QAUX    = static_cast<size_t>(RepcdExternalVariables::QAUX);
        const auto PAUX    = static_cast<size_t>(RepcdExternalVariables::PAUX);
        const auto VREF    = static_cast<size_t>(RepcdExternalVariables::VREF);
        const auto QREF    = static_cast<size_t>(RepcdExternalVariables::QREF);
        const auto QPRATIO = static_cast<size_t>(RepcdExternalVariables::QPRATIO);
        const auto PREF    = static_cast<size_t>(RepcdExternalVariables::PREF);
        const auto FREQREF = static_cast<size_t>(RepcdExternalVariables::FREQREF);
        const auto QREF1   = static_cast<size_t>(RepcdExternalVariables::QREF1);
        const auto QREF2   = static_cast<size_t>(RepcdExternalVariables::QREF2);
        const auto QREF3   = static_cast<size_t>(RepcdExternalVariables::QREF3);
        const auto QREF4   = static_cast<size_t>(RepcdExternalVariables::QREF4);
        const auto QREF5   = static_cast<size_t>(RepcdExternalVariables::QREF5);
        const auto QREF6   = static_cast<size_t>(RepcdExternalVariables::QREF6);
        const auto PREF1   = static_cast<size_t>(RepcdExternalVariables::PREF1);
        const auto PREF2   = static_cast<size_t>(RepcdExternalVariables::PREF2);
        const auto PREF3   = static_cast<size_t>(RepcdExternalVariables::PREF3);
        const auto PREF4   = static_cast<size_t>(RepcdExternalVariables::PREF4);
        const auto PREF5   = static_cast<size_t>(RepcdExternalVariables::PREF5);
        const auto PREF6   = static_cast<size_t>(RepcdExternalVariables::PREF6);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<RepcdSignalInputs::ir>())
        {
          ws_indices_[IR] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepcdSignalInputs::ii>())
        {
          ws_indices_[II] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepcdSignalInputs::p>())
        {
          ws_indices_[PMW] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepcdSignalInputs::q>())
        {
          ws_indices_[QMV] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepcdSignalInputs::freq>())
        {
          ws_indices_[FREQ] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepcdSignalInputs::vaux>())
        {
          ws_indices_[VAUX] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepcdSignalInputs::qaux>())
        {
          ws_indices_[QAUX] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepcdSignalInputs::paux>())
        {
          ws_indices_[PAUX] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepcdSignalInputs::vref>())
        {
          ws_indices_[VREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepcdSignalInputs::qref>())
        {
          ws_indices_[QREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepcdSignalInputs::qpratio>())
        {
          ws_indices_[QPRATIO] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepcdSignalInputs::pref>())
        {
          ws_indices_[PREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepcdSignalInputs::freqref>())
        {
          ws_indices_[FREQREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepcdSignalInputs::qref1>())
        {
          ws_indices_[QREF1] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepcdSignalInputs::qref2>())
        {
          ws_indices_[QREF2] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepcdSignalInputs::qref3>())
        {
          ws_indices_[QREF3] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepcdSignalInputs::qref4>())
        {
          ws_indices_[QREF4] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepcdSignalInputs::qref5>())
        {
          ws_indices_[QREF5] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepcdSignalInputs::qref6>())
        {
          ws_indices_[QREF6] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepcdSignalInputs::pref1>())
        {
          ws_indices_[PREF1] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepcdSignalInputs::pref2>())
        {
          ws_indices_[PREF2] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepcdSignalInputs::pref3>())
        {
          ws_indices_[PREF3] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepcdSignalInputs::pref4>())
        {
          ws_indices_[PREF4] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepcdSignalInputs::pref5>())
        {
          ws_indices_[PREF5] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<RepcdSignalInputs::pref6>())
        {
          ws_indices_[PREF6] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Repcd<scalar_type, index_type>::evaluateResidual()
      {
        const auto IR      = static_cast<size_t>(RepcdExternalVariables::IR);
        const auto II      = static_cast<size_t>(RepcdExternalVariables::II);
        const auto PMW     = static_cast<size_t>(RepcdExternalVariables::PMW);
        const auto QMV     = static_cast<size_t>(RepcdExternalVariables::QMV);
        const auto FREQ    = static_cast<size_t>(RepcdExternalVariables::FREQ);
        const auto VAUX    = static_cast<size_t>(RepcdExternalVariables::VAUX);
        const auto QAUX    = static_cast<size_t>(RepcdExternalVariables::QAUX);
        const auto PAUX    = static_cast<size_t>(RepcdExternalVariables::PAUX);
        const auto VREF    = static_cast<size_t>(RepcdExternalVariables::VREF);
        const auto QREF    = static_cast<size_t>(RepcdExternalVariables::QREF);
        const auto QPRATIO = static_cast<size_t>(RepcdExternalVariables::QPRATIO);
        const auto PREF    = static_cast<size_t>(RepcdExternalVariables::PREF);
        const auto FREQREF = static_cast<size_t>(RepcdExternalVariables::FREQREF);
        const auto QREF1   = static_cast<size_t>(RepcdExternalVariables::QREF1);
        const auto QREF2   = static_cast<size_t>(RepcdExternalVariables::QREF2);
        const auto QREF3   = static_cast<size_t>(RepcdExternalVariables::QREF3);
        const auto QREF4   = static_cast<size_t>(RepcdExternalVariables::QREF4);
        const auto QREF5   = static_cast<size_t>(RepcdExternalVariables::QREF5);
        const auto QREF6   = static_cast<size_t>(RepcdExternalVariables::QREF6);
        const auto PREF1   = static_cast<size_t>(RepcdExternalVariables::PREF1);
        const auto PREF2   = static_cast<size_t>(RepcdExternalVariables::PREF2);
        const auto PREF3   = static_cast<size_t>(RepcdExternalVariables::PREF3);
        const auto PREF4   = static_cast<size_t>(RepcdExternalVariables::PREF4);
        const auto PREF5   = static_cast<size_t>(RepcdExternalVariables::PREF5);
        const auto PREF6   = static_cast<size_t>(RepcdExternalVariables::PREF6);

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
        ws[QREF1]   = qref1_set_;
        ws[QREF2]   = qref2_set_;
        ws[QREF3]   = qref3_set_;
        ws[QREF4]   = qref4_set_;
        ws[QREF5]   = qref5_set_;
        ws[QREF6]   = qref6_set_;
        ws[PREF1]   = pref1_set_;
        ws[PREF2]   = pref2_set_;
        ws[PREF3]   = pref3_set_;
        ws[PREF4]   = pref4_set_;
        ws[PREF5]   = pref5_set_;
        ws[PREF6]   = pref6_set_;

        if (auto port = ports_.in.template get<RepcdSignalInputs::ir>())
        {
          ws[IR] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepcdSignalInputs::ii>())
        {
          ws[II] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepcdSignalInputs::p>())
        {
          ws[PMW] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepcdSignalInputs::q>())
        {
          ws[QMV] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepcdSignalInputs::freq>())
        {
          ws[FREQ] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepcdSignalInputs::vaux>())
        {
          ws[VAUX] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepcdSignalInputs::qaux>())
        {
          ws[QAUX] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepcdSignalInputs::paux>())
        {
          ws[PAUX] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepcdSignalInputs::vref>())
        {
          ws[VREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepcdSignalInputs::qref>())
        {
          ws[QREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepcdSignalInputs::qpratio>())
        {
          ws[QPRATIO] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepcdSignalInputs::pref>())
        {
          ws[PREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepcdSignalInputs::freqref>())
        {
          ws[FREQREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepcdSignalInputs::qref1>())
        {
          ws[QREF1] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepcdSignalInputs::qref2>())
        {
          ws[QREF2] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepcdSignalInputs::qref3>())
        {
          ws[QREF3] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepcdSignalInputs::qref4>())
        {
          ws[QREF4] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepcdSignalInputs::qref5>())
        {
          ws[QREF5] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepcdSignalInputs::qref6>())
        {
          ws[QREF6] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepcdSignalInputs::pref1>())
        {
          ws[PREF1] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepcdSignalInputs::pref2>())
        {
          ws[PREF2] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepcdSignalInputs::pref3>())
        {
          ws[PREF3] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepcdSignalInputs::pref4>())
        {
          ws[PREF4] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepcdSignalInputs::pref5>())
        {
          ws[PREF5] = port.readSignal();
        }
        if (auto port = ports_.in.template get<RepcdSignalInputs::pref6>())
        {
          ws[PREF6] = port.readSignal();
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
      const Model::VariableMonitorBase* Repcd<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Repcd<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto VMEAS = static_cast<size_t>(RepcdInternalVariables::VMEAS);
        const auto QMEAS = static_cast<size_t>(RepcdInternalVariables::QMEAS);
        const auto XPIQ  = static_cast<size_t>(RepcdInternalVariables::XPIQ);
        const auto XQLAG = static_cast<size_t>(RepcdInternalVariables::XQLAG);
        const auto PMEAS = static_cast<size_t>(RepcdInternalVariables::PMEAS);
        const auto XPIP  = static_cast<size_t>(RepcdInternalVariables::XPIP);
        const auto PLAG  = static_cast<size_t>(RepcdInternalVariables::PLAG);
        const auto QCOMP = static_cast<size_t>(RepcdInternalVariables::QCOMP);
        const auto VREG  = static_cast<size_t>(RepcdInternalVariables::VREG);
        const auto FMEAS = static_cast<size_t>(RepcdInternalVariables::FMEAS);
        const auto PSET  = static_cast<size_t>(RepcdInternalVariables::PSET);
        const auto QSET  = static_cast<size_t>(RepcdInternalVariables::QSET);
        const auto QRL   = static_cast<size_t>(RepcdInternalVariables::QRL);
        const auto QO1   = static_cast<size_t>(RepcdInternalVariables::QO1);
        const auto QO2   = static_cast<size_t>(RepcdInternalVariables::QO2);
        const auto QO3   = static_cast<size_t>(RepcdInternalVariables::QO3);
        const auto QO4   = static_cast<size_t>(RepcdInternalVariables::QO4);
        const auto QO5   = static_cast<size_t>(RepcdInternalVariables::QO5);
        const auto QO6   = static_cast<size_t>(RepcdInternalVariables::QO6);
        const auto PO1   = static_cast<size_t>(RepcdInternalVariables::PO1);
        const auto PO2   = static_cast<size_t>(RepcdInternalVariables::PO2);
        const auto PO3   = static_cast<size_t>(RepcdInternalVariables::PO3);
        const auto PO4   = static_cast<size_t>(RepcdInternalVariables::PO4);
        const auto PO5   = static_cast<size_t>(RepcdInternalVariables::PO5);
        const auto PO6   = static_cast<size_t>(RepcdInternalVariables::PO6);
        const auto QPI   = static_cast<size_t>(RepcdInternalVariables::QPI);
        const auto PPI   = static_cast<size_t>(RepcdInternalVariables::PPI);
        const auto QEXT  = static_cast<size_t>(RepcdInternalVariables::QEXT);
        const auto PEXT  = static_cast<size_t>(RepcdInternalVariables::PEXT);

        const auto IR      = static_cast<size_t>(RepcdExternalVariables::IR);
        const auto II      = static_cast<size_t>(RepcdExternalVariables::II);
        const auto PMW     = static_cast<size_t>(RepcdExternalVariables::PMW);
        const auto QMV     = static_cast<size_t>(RepcdExternalVariables::QMV);
        const auto FREQ    = static_cast<size_t>(RepcdExternalVariables::FREQ);
        const auto VAUX    = static_cast<size_t>(RepcdExternalVariables::VAUX);
        const auto QAUX    = static_cast<size_t>(RepcdExternalVariables::QAUX);
        const auto PAUX    = static_cast<size_t>(RepcdExternalVariables::PAUX);
        const auto VREF    = static_cast<size_t>(RepcdExternalVariables::VREF);
        const auto QREF    = static_cast<size_t>(RepcdExternalVariables::QREF);
        const auto QPRATIO = static_cast<size_t>(RepcdExternalVariables::QPRATIO);
        const auto PREF    = static_cast<size_t>(RepcdExternalVariables::PREF);
        const auto FREQREF = static_cast<size_t>(RepcdExternalVariables::FREQREF);
        const auto QREF1   = static_cast<size_t>(RepcdExternalVariables::QREF1);
        const auto QREF2   = static_cast<size_t>(RepcdExternalVariables::QREF2);
        const auto QREF3   = static_cast<size_t>(RepcdExternalVariables::QREF3);
        const auto QREF4   = static_cast<size_t>(RepcdExternalVariables::QREF4);
        const auto QREF5   = static_cast<size_t>(RepcdExternalVariables::QREF5);
        const auto QREF6   = static_cast<size_t>(RepcdExternalVariables::QREF6);
        const auto PREF1   = static_cast<size_t>(RepcdExternalVariables::PREF1);
        const auto PREF2   = static_cast<size_t>(RepcdExternalVariables::PREF2);
        const auto PREF3   = static_cast<size_t>(RepcdExternalVariables::PREF3);
        const auto PREF4   = static_cast<size_t>(RepcdExternalVariables::PREF4);
        const auto PREF5   = static_cast<size_t>(RepcdExternalVariables::PREF5);
        const auto PREF6   = static_cast<size_t>(RepcdExternalVariables::PREF6);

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
        const ScalarT qo1   = y[QO1];
        const ScalarT qo2   = y[QO2];
        const ScalarT qo3   = y[QO3];
        const ScalarT qo4   = y[QO4];
        const ScalarT qo5   = y[QO5];
        const ScalarT qo6   = y[QO6];
        const ScalarT po1   = y[PO1];
        const ScalarT po2   = y[PO2];
        const ScalarT po3   = y[PO3];
        const ScalarT po4   = y[PO4];
        const ScalarT po5   = y[PO5];
        const ScalarT po6   = y[PO6];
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
        const ScalarT qo1_dot   = yp[QO1];
        const ScalarT qo2_dot   = yp[QO2];
        const ScalarT qo3_dot   = yp[QO3];
        const ScalarT qo4_dot   = yp[QO4];
        const ScalarT qo5_dot   = yp[QO5];
        const ScalarT qo6_dot   = yp[QO6];
        const ScalarT po1_dot   = yp[PO1];
        const ScalarT po2_dot   = yp[PO2];
        const ScalarT po3_dot   = yp[PO3];
        const ScalarT po4_dot   = yp[PO4];
        const ScalarT po5_dot   = yp[PO5];
        const ScalarT po6_dot   = yp[PO6];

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
        const ScalarT qref1   = ws[QREF1];
        const ScalarT qref2   = ws[QREF2];
        const ScalarT qref3   = ws[QREF3];
        const ScalarT qref4   = ws[QREF4];
        const ScalarT qref5   = ws[QREF5];
        const ScalarT qref6   = ws[QREF6];
        const ScalarT pref1   = ws[PREF1];
        const ScalarT pref2   = ws[PREF2];
        const ScalarT pref3   = ws[PREF3];
        const ScalarT pref4   = ws[PREF4];
        const ScalarT pref5   = ws[PREF5];
        const ScalarT pref6   = ws[PREF6];

        const ScalarT ec  = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);
        const ScalarT vtr = wb[0];
        const ScalarT vti = wb[1];

        const ScalarT vcr   = vtr - Rc_ * ir + Xc_ * ii;
        const ScalarT vci   = vti - Rc_ * ii - Xc_ * ir;
        const ScalarT vldc  = std::sqrt(vcr * vcr + vci * vci);
        const ScalarT sfrz  = Math::inside(vreg, Vfrz_, Vfrzhigh_);
        const ScalarT vctrl = comp_on_ * vmeas + (ONE<RealT> - comp_on_) * (vreg + qcomp);
        const ScalarT erq   = v_on_ * (Math::clamp(vref, Vrefmin_, Vrefmax_) + vaux - vctrl) + q_on_ * (qset + qaux - qmeas) + pf_on_ * (Math::clamp(qpratio, rmin_, rmax_) * std::abs(pmeas) - qmeas);
        const ScalarT eql   = qv_on_ * Math::clamp(Math::deadband2(erq, dbd1_, dbd2_), emin_, emax_);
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
        f[QO1]   = -qo1_dot + Math::antiwindup(qo1, (qref1 + Wq1_ * (qext - Qext_) - qo1) / Tw1_, Qlo1_, Qhi1_);
        f[QO2]   = -qo2_dot + Math::antiwindup(qo2, (qref2 + Wq2_ * (qext - Qext_) - qo2) / Tw2_, Qlo2_, Qhi2_);
        f[QO3]   = -qo3_dot + Math::antiwindup(qo3, (qref3 + Wq3_ * (qext - Qext_) - qo3) / Tw3_, Qlo3_, Qhi3_);
        f[QO4]   = -qo4_dot + Math::antiwindup(qo4, (qref4 + Wq4_ * (qext - Qext_) - qo4) / Tw4_, Qlo4_, Qhi4_);
        f[QO5]   = -qo5_dot + Math::antiwindup(qo5, (qref5 + Wq5_ * (qext - Qext_) - qo5) / Tw5_, Qlo5_, Qhi5_);
        f[QO6]   = -qo6_dot + Math::antiwindup(qo6, (qref6 + Wq6_ * (qext - Qext_) - qo6) / Tw6_, Qlo6_, Qhi6_);
        f[PO1]   = -po1_dot + Math::antiwindup(po1, (pref1 + Wp1_ * (pext - Pext_) - po1) / Tz1_, Plo1_, Phi1_);
        f[PO2]   = -po2_dot + Math::antiwindup(po2, (pref2 + Wp2_ * (pext - Pext_) - po2) / Tz2_, Plo2_, Phi2_);
        f[PO3]   = -po3_dot + Math::antiwindup(po3, (pref3 + Wp3_ * (pext - Pext_) - po3) / Tz3_, Plo3_, Phi3_);
        f[PO4]   = -po4_dot + Math::antiwindup(po4, (pref4 + Wp4_ * (pext - Pext_) - po4) / Tz4_, Plo4_, Phi4_);
        f[PO5]   = -po5_dot + Math::antiwindup(po5, (pref5 + Wp5_ * (pext - Pext_) - po5) / Tz5_, Plo5_, Phi5_);
        f[PO6]   = -po6_dot + Math::antiwindup(po6, (pref6 + Wp6_ * (pext - Pext_) - po6) / Tz6_, Plo6_, Phi6_);
        f[QPI]   = -qpi + Math::clamp(Kp_ * eql + xpiq, Qvmin_, Qvmax_);
        f[PPI]   = -ppi + Math::clamp(Kpg_ * epl + xpip, Lmin_, Lmax_);
        f[QEXT]  = -qext + Cq_ * qrl;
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
      typename Repcd<scalar_type, index_type>::RealT Repcd<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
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
      __attribute__((always_inline)) inline scalar_type Repcd<scalar_type, index_type>::droop(ScalarT error, RealT down, RealT up)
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
      typename Repcd<scalar_type, index_type>::RealT Repcd<scalar_type, index_type>::bisect(RealT a, RealT b, FuncT residual)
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
      typename Repcd<scalar_type, index_type>::RealT Repcd<scalar_type, index_type>::inverseDeadband(RealT value, RealT lower, RealT upper)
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
      void Repcd<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Repcd");

        VcompFlag_  = reader.readBool(Params::VcompFlag).value_or(VcompFlag_);
        RefFlag_    = reader.readInteger(Params::RefFlag).value_or(RefFlag_);
        Freqflag_   = reader.readBool(Params::Freqflag).value_or(Freqflag_);
        Pefd_Flag_  = reader.readBool(Params::Pefd_Flag).value_or(Pefd_Flag_);
        Ffwrd_Flag_ = reader.readBool(Params::Ffwrd_Flag).value_or(Ffwrd_Flag_);
        MSSFlag_    = reader.readInteger(Params::MSSFlag).value_or(MSSFlag_);
        QVFlag_     = reader.readBool(Params::QVFlag).value_or(QVFlag_);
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
        dbd1_       = reader.readReal(Params::dbd1).value_or(dbd1_);
        dbd2_       = reader.readNonNegative(Params::dbd2).value_or(dbd2_);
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
        Vfreq_      = reader.readNonNegative(Params::Vfreq).value_or(Vfreq_);
        dfmax_      = reader.readReal(Params::dfmax).value_or(dfmax_);
        dfmin_      = reader.readReal(Params::dfmin).value_or(dfmin_);
        MVABase_    = reader.readReal(Params::MVABase).value_or(MVABase_);
        frmax_      = reader.readReal(Params::frmax).value_or(frmax_);
        frmin_      = reader.readReal(Params::frmin).value_or(frmin_);
        Vfrzhigh_   = reader.readReal(Params::Vfrzhigh).value_or(Vfrzhigh_);
        MVABase1_   = reader.readNonNegative(Params::MVABase1).value_or(MVABase1_);
        Kz1_        = reader.readNonNegative(Params::Kz1).value_or(Kz1_);
        Tz1_        = reader.readNonNegative(Params::Tz1).value_or(Tz1_);
        Pmax1_      = reader.readReal(Params::Pmax1).value_or(Pmax1_);
        Pmin1_      = reader.readReal(Params::Pmin1).value_or(Pmin1_);
        Kw1_        = reader.readReal(Params::Kw1).value_or(Kw1_);
        Tw1_        = reader.readNonNegative(Params::Tw1).value_or(Tw1_);
        Qmax1_      = reader.readReal(Params::Qmax1).value_or(Qmax1_);
        Qmin1_      = reader.readReal(Params::Qmin1).value_or(Qmin1_);
        MVABase2_   = reader.readNonNegative(Params::MVABase2).value_or(MVABase2_);
        Kz2_        = reader.readNonNegative(Params::Kz2).value_or(Kz2_);
        Tz2_        = reader.readNonNegative(Params::Tz2).value_or(Tz2_);
        Pmax2_      = reader.readReal(Params::Pmax2).value_or(Pmax2_);
        Pmin2_      = reader.readReal(Params::Pmin2).value_or(Pmin2_);
        Kw2_        = reader.readReal(Params::Kw2).value_or(Kw2_);
        Tw2_        = reader.readNonNegative(Params::Tw2).value_or(Tw2_);
        Qmax2_      = reader.readReal(Params::Qmax2).value_or(Qmax2_);
        Qmin2_      = reader.readReal(Params::Qmin2).value_or(Qmin2_);
        MVABase3_   = reader.readNonNegative(Params::MVABase3).value_or(MVABase3_);
        Kz3_        = reader.readNonNegative(Params::Kz3).value_or(Kz3_);
        Tz3_        = reader.readNonNegative(Params::Tz3).value_or(Tz3_);
        Pmax3_      = reader.readReal(Params::Pmax3).value_or(Pmax3_);
        Pmin3_      = reader.readReal(Params::Pmin3).value_or(Pmin3_);
        Kw3_        = reader.readReal(Params::Kw3).value_or(Kw3_);
        Tw3_        = reader.readNonNegative(Params::Tw3).value_or(Tw3_);
        Qmax3_      = reader.readReal(Params::Qmax3).value_or(Qmax3_);
        Qmin3_      = reader.readReal(Params::Qmin3).value_or(Qmin3_);
        MVABase4_   = reader.readNonNegative(Params::MVABase4).value_or(MVABase4_);
        Kz4_        = reader.readNonNegative(Params::Kz4).value_or(Kz4_);
        Tz4_        = reader.readNonNegative(Params::Tz4).value_or(Tz4_);
        Pmax4_      = reader.readReal(Params::Pmax4).value_or(Pmax4_);
        Pmin4_      = reader.readReal(Params::Pmin4).value_or(Pmin4_);
        Kw4_        = reader.readReal(Params::Kw4).value_or(Kw4_);
        Tw4_        = reader.readNonNegative(Params::Tw4).value_or(Tw4_);
        Qmax4_      = reader.readReal(Params::Qmax4).value_or(Qmax4_);
        Qmin4_      = reader.readReal(Params::Qmin4).value_or(Qmin4_);
        MVABase5_   = reader.readNonNegative(Params::MVABase5).value_or(MVABase5_);
        Kz5_        = reader.readNonNegative(Params::Kz5).value_or(Kz5_);
        Tz5_        = reader.readNonNegative(Params::Tz5).value_or(Tz5_);
        Pmax5_      = reader.readReal(Params::Pmax5).value_or(Pmax5_);
        Pmin5_      = reader.readReal(Params::Pmin5).value_or(Pmin5_);
        Kw5_        = reader.readReal(Params::Kw5).value_or(Kw5_);
        Tw5_        = reader.readNonNegative(Params::Tw5).value_or(Tw5_);
        Qmax5_      = reader.readReal(Params::Qmax5).value_or(Qmax5_);
        Qmin5_      = reader.readReal(Params::Qmin5).value_or(Qmin5_);
        MVABase6_   = reader.readNonNegative(Params::MVABase6).value_or(MVABase6_);
        Kz6_        = reader.readNonNegative(Params::Kz6).value_or(Kz6_);
        Tz6_        = reader.readNonNegative(Params::Tz6).value_or(Tz6_);
        Pmax6_      = reader.readReal(Params::Pmax6).value_or(Pmax6_);
        Pmin6_      = reader.readReal(Params::Pmin6).value_or(Pmin6_);
        Kw6_        = reader.readReal(Params::Kw6).value_or(Kw6_);
        Tw6_        = reader.readNonNegative(Params::Tw6).value_or(Tw6_);
        Qmax6_      = reader.readReal(Params::Qmax6).value_or(Qmax6_);
        Qmin6_      = reader.readReal(Params::Qmin6).value_or(Qmin6_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Repcd<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::qext, [this]
                      { return y_.getData()[static_cast<size_t>(RepcdInternalVariables::QEXT)]; });
        monitor_->set(Variable::pext, [this]
                      { return y_.getData()[static_cast<size_t>(RepcdInternalVariables::PEXT)]; });
        monitor_->set(Variable::vmeas, [this]
                      { return y_.getData()[static_cast<size_t>(RepcdInternalVariables::VMEAS)]; });
        monitor_->set(Variable::vreg, [this]
                      { return y_.getData()[static_cast<size_t>(RepcdInternalVariables::VREG)]; });
        monitor_->set(Variable::qmeas, [this]
                      { return y_.getData()[static_cast<size_t>(RepcdInternalVariables::QMEAS)]; });
        monitor_->set(Variable::pmeas, [this]
                      { return y_.getData()[static_cast<size_t>(RepcdInternalVariables::PMEAS)]; });
        monitor_->set(Variable::fmeas, [this]
                      { return y_.getData()[static_cast<size_t>(RepcdInternalVariables::FMEAS)]; });
        monitor_->set(Variable::qo1, [this]
                      { return y_.getData()[static_cast<size_t>(RepcdInternalVariables::QO1)]; });
        monitor_->set(Variable::qo2, [this]
                      { return y_.getData()[static_cast<size_t>(RepcdInternalVariables::QO2)]; });
        monitor_->set(Variable::qo3, [this]
                      { return y_.getData()[static_cast<size_t>(RepcdInternalVariables::QO3)]; });
        monitor_->set(Variable::qo4, [this]
                      { return y_.getData()[static_cast<size_t>(RepcdInternalVariables::QO4)]; });
        monitor_->set(Variable::qo5, [this]
                      { return y_.getData()[static_cast<size_t>(RepcdInternalVariables::QO5)]; });
        monitor_->set(Variable::qo6, [this]
                      { return y_.getData()[static_cast<size_t>(RepcdInternalVariables::QO6)]; });
        monitor_->set(Variable::po1, [this]
                      { return y_.getData()[static_cast<size_t>(RepcdInternalVariables::PO1)]; });
        monitor_->set(Variable::po2, [this]
                      { return y_.getData()[static_cast<size_t>(RepcdInternalVariables::PO2)]; });
        monitor_->set(Variable::po3, [this]
                      { return y_.getData()[static_cast<size_t>(RepcdInternalVariables::PO3)]; });
        monitor_->set(Variable::po4, [this]
                      { return y_.getData()[static_cast<size_t>(RepcdInternalVariables::PO4)]; });
        monitor_->set(Variable::po5, [this]
                      { return y_.getData()[static_cast<size_t>(RepcdInternalVariables::PO5)]; });
        monitor_->set(Variable::po6, [this]
                      { return y_.getData()[static_cast<size_t>(RepcdInternalVariables::PO6)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Repcd<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Repcd: Tfltr, Tfv, Tp, Tlag, Tc, Tfrq, Tz1, Tw1, Tz2, Tw2, Tz3, Tw3, Tz4, Tw4, Tz5, Tw5, Tz6, and Tw6 below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Repcd<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tfltr_ < TIME_CONSTANT_MINIMUM || Tfv_ < TIME_CONSTANT_MINIMUM || Tp_ < TIME_CONSTANT_MINIMUM || Tlag_ < TIME_CONSTANT_MINIMUM || Tc_ < TIME_CONSTANT_MINIMUM || Tfrq_ < TIME_CONSTANT_MINIMUM || Tz1_ < TIME_CONSTANT_MINIMUM || Tw1_ < TIME_CONSTANT_MINIMUM || Tz2_ < TIME_CONSTANT_MINIMUM || Tw2_ < TIME_CONSTANT_MINIMUM || Tz3_ < TIME_CONSTANT_MINIMUM || Tw3_ < TIME_CONSTANT_MINIMUM || Tz4_ < TIME_CONSTANT_MINIMUM || Tw4_ < TIME_CONSTANT_MINIMUM || Tz5_ < TIME_CONSTANT_MINIMUM || Tw5_ < TIME_CONSTANT_MINIMUM || Tz6_ < TIME_CONSTANT_MINIMUM || Tw6_ < TIME_CONSTANT_MINIMUM)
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
        Tz1_   = std::max(Tz1_, TIME_CONSTANT_MINIMUM);
        Tw1_   = std::max(Tw1_, TIME_CONSTANT_MINIMUM);
        Tz2_   = std::max(Tz2_, TIME_CONSTANT_MINIMUM);
        Tw2_   = std::max(Tw2_, TIME_CONSTANT_MINIMUM);
        Tz3_   = std::max(Tz3_, TIME_CONSTANT_MINIMUM);
        Tw3_   = std::max(Tw3_, TIME_CONSTANT_MINIMUM);
        Tz4_   = std::max(Tz4_, TIME_CONSTANT_MINIMUM);
        Tw4_   = std::max(Tw4_, TIME_CONSTANT_MINIMUM);
        Tz5_   = std::max(Tz5_, TIME_CONSTANT_MINIMUM);
        Tw5_   = std::max(Tw5_, TIME_CONSTANT_MINIMUM);
        Tz6_   = std::max(Tz6_, TIME_CONSTANT_MINIMUM);
        Tw6_   = std::max(Tw6_, TIME_CONSTANT_MINIMUM);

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
        if (Kw1_ + Kw2_ + Kw3_ + Kw4_ + Kw5_ + Kw6_ < ZERO<RealT>)
        {
          volt_on_ = ONE<RealT>;
        }
        {
          const RealT total = Kw1_ * MVABase1_ + Kw2_ * MVABase2_ + Kw3_ * MVABase3_ + Kw4_ * MVABase4_ + Kw5_ * MVABase5_ + Kw6_ * MVABase6_;
          if (volt_on_ == ZERO<RealT> && total > ZERO<RealT>)
          {
            Wq1_ = Kw1_ * MVABase1_ / total;
            Wq2_ = Kw2_ * MVABase2_ / total;
            Wq3_ = Kw3_ * MVABase3_ / total;
            Wq4_ = Kw4_ * MVABase4_ / total;
            Wq5_ = Kw5_ * MVABase5_ / total;
            Wq6_ = Kw6_ * MVABase6_ / total;
          }
        }
        if (volt_on_ > ZERO<RealT>)
        {
          Wq1_ = static_cast<RealT>(MVABase1_ > ZERO<RealT>);
          Wq2_ = static_cast<RealT>(MVABase2_ > ZERO<RealT>);
          Wq3_ = static_cast<RealT>(MVABase3_ > ZERO<RealT>);
          Wq4_ = static_cast<RealT>(MVABase4_ > ZERO<RealT>);
          Wq5_ = static_cast<RealT>(MVABase5_ > ZERO<RealT>);
          Wq6_ = static_cast<RealT>(MVABase6_ > ZERO<RealT>);
        }
        {
          const RealT total = Kz1_ * MVABase1_ + Kz2_ * MVABase2_ + Kz3_ * MVABase3_ + Kz4_ * MVABase4_ + Kz5_ * MVABase5_ + Kz6_ * MVABase6_;
          if (total > ZERO<RealT>)
          {
            Wp1_ = Kz1_ * MVABase1_ / total;
            Wp2_ = Kz2_ * MVABase2_ / total;
            Wp3_ = Kz3_ * MVABase3_ / total;
            Wp4_ = Kz4_ * MVABase4_ / total;
            Wp5_ = Kz5_ * MVABase5_ / total;
            Wp6_ = Kz6_ * MVABase6_ / total;
          }
        }
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Repcd<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Repcd<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
