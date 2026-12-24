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
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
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

        if (!this->verifyAndLog())
        {
          Log::error() << "Repcb: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const ScalarT vtr = Vr();
        const ScalarT vti = Vi();
        const ScalarT ec  = std::sqrt(vtr * vtr + vti * vti);
        const ScalarT wo1{wo1_};
        const ScalarT wo2{wo2_};
        const ScalarT wo3{wo3_};
        const ScalarT wo4{wo4_};
        const ScalarT wo5{wo5_};
        const ScalarT wo6{wo6_};
        const ScalarT wo7{wo7_};
        const ScalarT wo8{wo8_};
        const ScalarT wo9{wo9_};
        const ScalarT wo10{wo10_};
        const ScalarT po1{po1_};
        const ScalarT po2{po2_};
        const ScalarT po3{po3_};
        const ScalarT po4{po4_};
        const ScalarT po5{po5_};
        const ScalarT po6{po6_};
        const ScalarT po7{po7_};
        const ScalarT po8{po8_};
        const ScalarT po9{po9_};
        const ScalarT po10{po10_};
        const ScalarT ir{this->toComponentBase(ir_)};
        const ScalarT ii{this->toComponentBase(ii_)};
        const ScalarT pmw{this->toComponentBase(p_)};
        const ScalarT qmv{this->toComponentBase(q_)};
        const ScalarT freq{freq_};
        const ScalarT paux{this->toComponentBase(paux_)};
        const ScalarT pref{this->toComponentBase(pref_)};
        const ScalarT freqref{freqref_};

        const ScalarT vci  = vti - Rc_ * ii - Xc_ * ir;
        const ScalarT vcr  = vtr - Rc_ * ir + Xc_ * ii;
        const ScalarT vldc = std::sqrt(vcr * vcr + vci * vci);
        W0_                = TWO<RealT> * std::numbers::pi_v<RealT> * static_cast<RealT>(freq_system_base_);
        const ScalarT wext = (wo1 + wo2 + wo3 + wo4 + wo5 + wo6 + wo7 + wo8 + wo9 + wo10) / (Kw1_ + Kw2_ + Kw3_ + Kw4_ + Kw5_ + Kw6_ + Kw7_ + Kw8_ + Kw9_ + Kw10_);

        ScalarT pext{ZERO<RealT>};
        if (Freqflag_)
        {
          pext = (po1 + po2 + po3 + po4 + po5 + po6 + po7 + po8 + po9 + po10) / (Kz1_ + Kz2_ + Kz3_ + Kz4_ + Kz5_ + Kz6_ + Kz7_ + Kz8_ + Kz9_ + Kz10_);
        }

        const ScalarT qpi = this->toComponentBase(wext);

        ScalarT command = Math::clamp(pmw, Pmin_, Pmax_);
        if (Freqflag_)
        {
          command = this->toComponentBase(pext);
        }

        const ScalarT ef  = Math::deadband2(W0_ * (freqref - freq), W0_ * fdbd1_, W0_ * fdbd2_);
        const ScalarT epl = freq_on_ * Math::clamp(pref + paux - pmw + droop(ef, Ddn_, Dup_) / W0_, femin_, femax_);
        const ScalarT ppi = Math::clamp(Kpg_ * epl + command, Pmin_, Pmax_);

        y[VMEAS] = comp_on_ * vldc + (ONE<RealT> - comp_on_) * (ec + Kc_ * qmv);
        y[QMEAS] = qmv;
        y[XPIQ]  = qpi;
        y[XQLAG] = qpi;
        y[PMEAS] = pmw;
        y[XPIP]  = command;
        y[PLAG]  = ppi;
        y[WO1]   = wo1_;
        y[WO2]   = wo2_;
        y[WO3]   = wo3_;
        y[WO4]   = wo4_;
        y[WO5]   = wo5_;
        y[WO6]   = wo6_;
        y[WO7]   = wo7_;
        y[WO8]   = wo8_;
        y[WO9]   = wo9_;
        y[WO10]  = wo10_;
        y[PO1]   = po1_;
        y[PO2]   = po2_;
        y[PO3]   = po3_;
        y[PO4]   = po4_;
        y[PO5]   = po5_;
        y[PO6]   = po6_;
        y[PO7]   = po7_;
        y[PO8]   = po8_;
        y[PO9]   = po9_;
        y[PO10]  = po10_;
        y[QPI]   = qpi;
        y[PPI]   = ppi;
        y[WEXT]  = wext;
        y[PEXT]  = pext;

        ports_.in.template get<RepcbSignalInputs::ir>().writeValue(ScalarT{ir_});
        ports_.in.template get<RepcbSignalInputs::ii>().writeValue(ScalarT{ii_});
        ports_.in.template get<RepcbSignalInputs::p>().writeValue(ScalarT{p_});
        ports_.in.template get<RepcbSignalInputs::q>().writeValue(ScalarT{q_});
        ports_.in.template get<RepcbSignalInputs::freq>().writeValue(ScalarT{freq_});
        ports_.in.template get<RepcbSignalInputs::vaux>().writeValue(ScalarT{vaux_});
        ports_.in.template get<RepcbSignalInputs::qaux>().writeValue(ScalarT{qaux_});
        ports_.in.template get<RepcbSignalInputs::paux>().writeValue(ScalarT{paux_});
        ports_.in.template get<RepcbSignalInputs::vref>().writeValue(ScalarT{vref_});
        ports_.in.template get<RepcbSignalInputs::qref>().writeValue(ScalarT{qref_});
        ports_.in.template get<RepcbSignalInputs::pfaref>().writeValue(ScalarT{pfaref_});
        ports_.in.template get<RepcbSignalInputs::pref>().writeValue(ScalarT{pref_});
        ports_.in.template get<RepcbSignalInputs::freqref>().writeValue(ScalarT{freqref_});
        ports_.in.template get<RepcbSignalInputs::wref1>().writeValue(ScalarT{wref1_});
        ports_.in.template get<RepcbSignalInputs::wref2>().writeValue(ScalarT{wref2_});
        ports_.in.template get<RepcbSignalInputs::wref3>().writeValue(ScalarT{wref3_});
        ports_.in.template get<RepcbSignalInputs::wref4>().writeValue(ScalarT{wref4_});
        ports_.in.template get<RepcbSignalInputs::wref5>().writeValue(ScalarT{wref5_});
        ports_.in.template get<RepcbSignalInputs::wref6>().writeValue(ScalarT{wref6_});
        ports_.in.template get<RepcbSignalInputs::wref7>().writeValue(ScalarT{wref7_});
        ports_.in.template get<RepcbSignalInputs::wref8>().writeValue(ScalarT{wref8_});
        ports_.in.template get<RepcbSignalInputs::wref9>().writeValue(ScalarT{wref9_});
        ports_.in.template get<RepcbSignalInputs::wref10>().writeValue(ScalarT{wref10_});
        ports_.in.template get<RepcbSignalInputs::pref1>().writeValue(ScalarT{pref1_});
        ports_.in.template get<RepcbSignalInputs::pref2>().writeValue(ScalarT{pref2_});
        ports_.in.template get<RepcbSignalInputs::pref3>().writeValue(ScalarT{pref3_});
        ports_.in.template get<RepcbSignalInputs::pref4>().writeValue(ScalarT{pref4_});
        ports_.in.template get<RepcbSignalInputs::pref5>().writeValue(ScalarT{pref5_});
        ports_.in.template get<RepcbSignalInputs::pref6>().writeValue(ScalarT{pref6_});
        ports_.in.template get<RepcbSignalInputs::pref7>().writeValue(ScalarT{pref7_});
        ports_.in.template get<RepcbSignalInputs::pref8>().writeValue(ScalarT{pref8_});
        ports_.in.template get<RepcbSignalInputs::pref9>().writeValue(ScalarT{pref9_});
        ports_.in.template get<RepcbSignalInputs::pref10>().writeValue(ScalarT{pref10_});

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
       * @brief Set the system variable indices of the signal inputs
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

        ws_indices_[IR]      = ports_.in.template get<RepcbSignalInputs::ir>().signalVariableIndex();
        ws_indices_[II]      = ports_.in.template get<RepcbSignalInputs::ii>().signalVariableIndex();
        ws_indices_[PMW]     = ports_.in.template get<RepcbSignalInputs::p>().signalVariableIndex();
        ws_indices_[QMV]     = ports_.in.template get<RepcbSignalInputs::q>().signalVariableIndex();
        ws_indices_[FREQ]    = ports_.in.template get<RepcbSignalInputs::freq>().signalVariableIndex();
        ws_indices_[VAUX]    = ports_.in.template get<RepcbSignalInputs::vaux>().signalVariableIndex();
        ws_indices_[QAUX]    = ports_.in.template get<RepcbSignalInputs::qaux>().signalVariableIndex();
        ws_indices_[PAUX]    = ports_.in.template get<RepcbSignalInputs::paux>().signalVariableIndex();
        ws_indices_[VREF]    = ports_.in.template get<RepcbSignalInputs::vref>().signalVariableIndex();
        ws_indices_[QREF]    = ports_.in.template get<RepcbSignalInputs::qref>().signalVariableIndex();
        ws_indices_[PFAREF]  = ports_.in.template get<RepcbSignalInputs::pfaref>().signalVariableIndex();
        ws_indices_[PREF]    = ports_.in.template get<RepcbSignalInputs::pref>().signalVariableIndex();
        ws_indices_[FREQREF] = ports_.in.template get<RepcbSignalInputs::freqref>().signalVariableIndex();
        ws_indices_[WREF1]   = ports_.in.template get<RepcbSignalInputs::wref1>().signalVariableIndex();
        ws_indices_[WREF2]   = ports_.in.template get<RepcbSignalInputs::wref2>().signalVariableIndex();
        ws_indices_[WREF3]   = ports_.in.template get<RepcbSignalInputs::wref3>().signalVariableIndex();
        ws_indices_[WREF4]   = ports_.in.template get<RepcbSignalInputs::wref4>().signalVariableIndex();
        ws_indices_[WREF5]   = ports_.in.template get<RepcbSignalInputs::wref5>().signalVariableIndex();
        ws_indices_[WREF6]   = ports_.in.template get<RepcbSignalInputs::wref6>().signalVariableIndex();
        ws_indices_[WREF7]   = ports_.in.template get<RepcbSignalInputs::wref7>().signalVariableIndex();
        ws_indices_[WREF8]   = ports_.in.template get<RepcbSignalInputs::wref8>().signalVariableIndex();
        ws_indices_[WREF9]   = ports_.in.template get<RepcbSignalInputs::wref9>().signalVariableIndex();
        ws_indices_[WREF10]  = ports_.in.template get<RepcbSignalInputs::wref10>().signalVariableIndex();
        ws_indices_[PREF1]   = ports_.in.template get<RepcbSignalInputs::pref1>().signalVariableIndex();
        ws_indices_[PREF2]   = ports_.in.template get<RepcbSignalInputs::pref2>().signalVariableIndex();
        ws_indices_[PREF3]   = ports_.in.template get<RepcbSignalInputs::pref3>().signalVariableIndex();
        ws_indices_[PREF4]   = ports_.in.template get<RepcbSignalInputs::pref4>().signalVariableIndex();
        ws_indices_[PREF5]   = ports_.in.template get<RepcbSignalInputs::pref5>().signalVariableIndex();
        ws_indices_[PREF6]   = ports_.in.template get<RepcbSignalInputs::pref6>().signalVariableIndex();
        ws_indices_[PREF7]   = ports_.in.template get<RepcbSignalInputs::pref7>().signalVariableIndex();
        ws_indices_[PREF8]   = ports_.in.template get<RepcbSignalInputs::pref8>().signalVariableIndex();
        ws_indices_[PREF9]   = ports_.in.template get<RepcbSignalInputs::pref9>().signalVariableIndex();
        ws_indices_[PREF10]  = ports_.in.template get<RepcbSignalInputs::pref10>().signalVariableIndex();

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

        ws[IR]      = ports_.in.template get<RepcbSignalInputs::ir>().readSignal();
        ws[II]      = ports_.in.template get<RepcbSignalInputs::ii>().readSignal();
        ws[PMW]     = ports_.in.template get<RepcbSignalInputs::p>().readSignal();
        ws[QMV]     = ports_.in.template get<RepcbSignalInputs::q>().readSignal();
        ws[FREQ]    = ports_.in.template get<RepcbSignalInputs::freq>().readSignal();
        ws[VAUX]    = ports_.in.template get<RepcbSignalInputs::vaux>().readSignal();
        ws[QAUX]    = ports_.in.template get<RepcbSignalInputs::qaux>().readSignal();
        ws[PAUX]    = ports_.in.template get<RepcbSignalInputs::paux>().readSignal();
        ws[VREF]    = ports_.in.template get<RepcbSignalInputs::vref>().readSignal();
        ws[QREF]    = ports_.in.template get<RepcbSignalInputs::qref>().readSignal();
        ws[PFAREF]  = ports_.in.template get<RepcbSignalInputs::pfaref>().readSignal();
        ws[PREF]    = ports_.in.template get<RepcbSignalInputs::pref>().readSignal();
        ws[FREQREF] = ports_.in.template get<RepcbSignalInputs::freqref>().readSignal();
        ws[WREF1]   = ports_.in.template get<RepcbSignalInputs::wref1>().readSignal();
        ws[WREF2]   = ports_.in.template get<RepcbSignalInputs::wref2>().readSignal();
        ws[WREF3]   = ports_.in.template get<RepcbSignalInputs::wref3>().readSignal();
        ws[WREF4]   = ports_.in.template get<RepcbSignalInputs::wref4>().readSignal();
        ws[WREF5]   = ports_.in.template get<RepcbSignalInputs::wref5>().readSignal();
        ws[WREF6]   = ports_.in.template get<RepcbSignalInputs::wref6>().readSignal();
        ws[WREF7]   = ports_.in.template get<RepcbSignalInputs::wref7>().readSignal();
        ws[WREF8]   = ports_.in.template get<RepcbSignalInputs::wref8>().readSignal();
        ws[WREF9]   = ports_.in.template get<RepcbSignalInputs::wref9>().readSignal();
        ws[WREF10]  = ports_.in.template get<RepcbSignalInputs::wref10>().readSignal();
        ws[PREF1]   = ports_.in.template get<RepcbSignalInputs::pref1>().readSignal();
        ws[PREF2]   = ports_.in.template get<RepcbSignalInputs::pref2>().readSignal();
        ws[PREF3]   = ports_.in.template get<RepcbSignalInputs::pref3>().readSignal();
        ws[PREF4]   = ports_.in.template get<RepcbSignalInputs::pref4>().readSignal();
        ws[PREF5]   = ports_.in.template get<RepcbSignalInputs::pref5>().readSignal();
        ws[PREF6]   = ports_.in.template get<RepcbSignalInputs::pref6>().readSignal();
        ws[PREF7]   = ports_.in.template get<RepcbSignalInputs::pref7>().readSignal();
        ws[PREF8]   = ports_.in.template get<RepcbSignalInputs::pref8>().readSignal();
        ws[PREF9]   = ports_.in.template get<RepcbSignalInputs::pref9>().readSignal();
        ws[PREF10]  = ports_.in.template get<RepcbSignalInputs::pref10>().readSignal();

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
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Repcb<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Repcb");
        const Model::ParameterReader    reader(data, "Repcb");

        wo1_     = initial_values.readReal(InitialValue::wo1).value_or(wo1_);
        wo2_     = initial_values.readReal(InitialValue::wo2).value_or(wo2_);
        wo3_     = initial_values.readReal(InitialValue::wo3).value_or(wo3_);
        wo4_     = initial_values.readReal(InitialValue::wo4).value_or(wo4_);
        wo5_     = initial_values.readReal(InitialValue::wo5).value_or(wo5_);
        wo6_     = initial_values.readReal(InitialValue::wo6).value_or(wo6_);
        wo7_     = initial_values.readReal(InitialValue::wo7).value_or(wo7_);
        wo8_     = initial_values.readReal(InitialValue::wo8).value_or(wo8_);
        wo9_     = initial_values.readReal(InitialValue::wo9).value_or(wo9_);
        wo10_    = initial_values.readReal(InitialValue::wo10).value_or(wo10_);
        po1_     = initial_values.readReal(InitialValue::po1).value_or(po1_);
        po2_     = initial_values.readReal(InitialValue::po2).value_or(po2_);
        po3_     = initial_values.readReal(InitialValue::po3).value_or(po3_);
        po4_     = initial_values.readReal(InitialValue::po4).value_or(po4_);
        po5_     = initial_values.readReal(InitialValue::po5).value_or(po5_);
        po6_     = initial_values.readReal(InitialValue::po6).value_or(po6_);
        po7_     = initial_values.readReal(InitialValue::po7).value_or(po7_);
        po8_     = initial_values.readReal(InitialValue::po8).value_or(po8_);
        po9_     = initial_values.readReal(InitialValue::po9).value_or(po9_);
        po10_    = initial_values.readReal(InitialValue::po10).value_or(po10_);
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
        pfaref_  = initial_values.readReal(InitialValue::pfaref).value_or(pfaref_);
        pref_    = initial_values.readReal(InitialValue::pref).value_or(pref_);
        freqref_ = initial_values.readReal(InitialValue::freqref).value_or(freqref_);
        wref1_   = initial_values.readReal(InitialValue::wref1).value_or(wref1_);
        wref2_   = initial_values.readReal(InitialValue::wref2).value_or(wref2_);
        wref3_   = initial_values.readReal(InitialValue::wref3).value_or(wref3_);
        wref4_   = initial_values.readReal(InitialValue::wref4).value_or(wref4_);
        wref5_   = initial_values.readReal(InitialValue::wref5).value_or(wref5_);
        wref6_   = initial_values.readReal(InitialValue::wref6).value_or(wref6_);
        wref7_   = initial_values.readReal(InitialValue::wref7).value_or(wref7_);
        wref8_   = initial_values.readReal(InitialValue::wref8).value_or(wref8_);
        wref9_   = initial_values.readReal(InitialValue::wref9).value_or(wref9_);
        wref10_  = initial_values.readReal(InitialValue::wref10).value_or(wref10_);
        pref1_   = initial_values.readReal(InitialValue::pref1).value_or(pref1_);
        pref2_   = initial_values.readReal(InitialValue::pref2).value_or(pref2_);
        pref3_   = initial_values.readReal(InitialValue::pref3).value_or(pref3_);
        pref4_   = initial_values.readReal(InitialValue::pref4).value_or(pref4_);
        pref5_   = initial_values.readReal(InitialValue::pref5).value_or(pref5_);
        pref6_   = initial_values.readReal(InitialValue::pref6).value_or(pref6_);
        pref7_   = initial_values.readReal(InitialValue::pref7).value_or(pref7_);
        pref8_   = initial_values.readReal(InitialValue::pref8).value_or(pref8_);
        pref9_   = initial_values.readReal(InitialValue::pref9).value_or(pref9_);
        pref10_  = initial_values.readReal(InitialValue::pref10).value_or(pref10_);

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
