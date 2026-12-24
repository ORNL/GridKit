/**
 * @file Ac7cImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the AC7C exciter model.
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
#include <GridKit/Model/PhasorDynamics/Exciter/AC7C/Ac7c.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/AC7C/Ac7cData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Construct a AC7C exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Ac7c<scalar_type, index_type>::Ac7c(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Ac7cInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Ac7c<scalar_type, index_type>::~Ac7c()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Ac7c<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Ac7c<scalar_type, index_type>::allocate()
      {
        const auto EFD = static_cast<size_t>(Ac7cInternalVariables::EFD);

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

        const auto signal_size = Utilities::enum_size<Ac7cExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Ac7cSignalOutputs::efd>())
        {
          port.link(&y[EFD], &(this->getVariableIndex(static_cast<IdxT>(EFD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the AC7C configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Ac7c<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Ac7c");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Kpr_ != ZERO<RealT> || Kir_ != ZERO<RealT>, "Kpr and Kir must not both be zero");
        checks.check(Kpa_ != ZERO<RealT> || Kia_ != ZERO<RealT>, "Kpa and Kia must not both be zero");
        checks.check(Kp_ > ZERO<RealT>, "Kp must be positive");
        checks.check(Vbmax_ > ZERO<RealT>, "Vbmax must be positive");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(VaMin_ < VaMax_, "VaMin must be less than VaMax");
        checks.check(OEL_ >= static_cast<IdxT>(0) && OEL_ <= static_cast<IdxT>(4), "OEL must be 0, 1, 2, 3, or 4");
        checks.check(UEL_ >= static_cast<IdxT>(0) && UEL_ <= static_cast<IdxT>(3), "UEL must be 0, 1, 2, or 3");
        checks.check(SCL_ >= static_cast<IdxT>(0) && SCL_ <= static_cast<IdxT>(3), "SCL must be 0, 1, 2, or 3");
        checks.check(VOS_ >= static_cast<IdxT>(0) && VOS_ <= static_cast<IdxT>(2), "VOS must be 0, 1, or 2");
        checks.check(SW1_ >= static_cast<IdxT>(1) && SW1_ <= static_cast<IdxT>(2), "SW1 must be 1 or 2");
        checks.check(SW2_ >= static_cast<IdxT>(1) && SW2_ <= static_cast<IdxT>(2), "SW2 must be 1 or 2");
        checks.check(SW2_ == static_cast<IdxT>(1) || Kr_ > ZERO<RealT>, "Kr must be positive when SW2 is 2");
        checks.check((KC_ == ZERO<RealT> && Kd_ == ZERO<RealT>) || ports_.in.template get<Ac7cSignalInputs::ifd>().connected(), "ifd signal is required when KC or Kd is nonzero");
        checks.check((gir_ == ZERO<RealT> && gii_ == ZERO<RealT>) || (ports_.in.template get<Ac7cSignalInputs::ir>().connected() && ports_.in.template get<Ac7cSignalInputs::ii>().connected()), "ir and ii signals are required when the source depends on the terminal current");
        checks.check(!Spdmlt_ || ports_.in.template get<Ac7cSignalInputs::speed>().connected(), "speed signal is required when Spdmlt is enabled");

        const bool sb_disabled = SE1_ == ZERO<RealT> && SE2_ == ZERO<RealT>;
        const bool sb_ordered  = (E2_ > E1_ && SE2_ > SE1_) || (E2_ < E1_ && SE2_ < SE1_);
        checks.check(SE1_ >= ZERO<RealT> && SE2_ >= ZERO<RealT>, "SE1 and SE2 must be non-negative");
        checks.check(sb_disabled || (E1_ > ZERO<RealT> && E2_ > ZERO<RealT> && sb_ordered), "E1/E2 must be positive and ordered consistently with SE1/SE2");
        checks.check(ports_.out.template get<Ac7cSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        auto check_attached_signal = [&]<Ac7cSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Ac7cSignalInputs::speed>("speed");
        check_attached_signal.template operator()<Ac7cSignalInputs::ifd>("ifd");
        check_attached_signal.template operator()<Ac7cSignalInputs::ir>("ir");
        check_attached_signal.template operator()<Ac7cSignalInputs::ii>("ii");
        check_attached_signal.template operator()<Ac7cSignalInputs::vref>("vref");
        check_attached_signal.template operator()<Ac7cSignalInputs::vs>("vs");
        check_attached_signal.template operator()<Ac7cSignalInputs::vuel>("vuel");
        check_attached_signal.template operator()<Ac7cSignalInputs::voel>("voel");
        check_attached_signal.template operator()<Ac7cSignalInputs::vscl>("vscl");
        check_attached_signal.template operator()<Ac7cSignalInputs::vscluel>("vscluel");
        check_attached_signal.template operator()<Ac7cSignalInputs::vscloel>("vscloel");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Ac7c<scalar_type, index_type>::initialize()
      {
        const auto VE    = static_cast<size_t>(Ac7cInternalVariables::VE);
        const auto VC    = static_cast<size_t>(Ac7cInternalVariables::VC);
        const auto XR    = static_cast<size_t>(Ac7cInternalVariables::XR);
        const auto XD    = static_cast<size_t>(Ac7cInternalVariables::XD);
        const auto XF    = static_cast<size_t>(Ac7cInternalVariables::XF);
        const auto XA    = static_cast<size_t>(Ac7cInternalVariables::XA);
        const auto VHC   = static_cast<size_t>(Ac7cInternalVariables::VHC);
        const auto UPID  = static_cast<size_t>(Ac7cInternalVariables::UPID);
        const auto VPID  = static_cast<size_t>(Ac7cInternalVariables::VPID);
        const auto VHV2  = static_cast<size_t>(Ac7cInternalVariables::VHV2);
        const auto VA    = static_cast<size_t>(Ac7cInternalVariables::VA);
        const auto VB    = static_cast<size_t>(Ac7cInternalVariables::VB);
        const auto EFE   = static_cast<size_t>(Ac7cInternalVariables::EFE);
        const auto VFE   = static_cast<size_t>(Ac7cInternalVariables::VFE);
        const auto VRECT = static_cast<size_t>(Ac7cInternalVariables::VRECT);
        const auto EFD   = static_cast<size_t>(Ac7cInternalVariables::EFD);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Ac7c: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT efd = static_cast<RealT>(y[EFD]);
        const RealT vtr = static_cast<RealT>(Vr());
        const RealT vti = static_cast<RealT>(Vi());
        const RealT ec  = std::sqrt(vtr * vtr + vti * vti);

        if (auto port = ports_.in.template get<Ac7cSignalInputs::speed>())
        {
          omega_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Ac7cSignalInputs::ifd>())
        {
          ifd_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Ac7cSignalInputs::ir>())
        {
          ir_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Ac7cSignalInputs::ii>())
        {
          ii_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Ac7cSignalInputs::vs>())
        {
          vs_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Ac7cSignalInputs::vuel>())
        {
          vuel_set_ = static_cast<RealT>(port.readSignal());
          vuel_on_  = ONE<RealT>;
        }

        if (auto port = ports_.in.template get<Ac7cSignalInputs::voel>())
        {
          voel_set_ = static_cast<RealT>(port.readSignal());
          voel_on_  = ONE<RealT>;
        }

        if (auto port = ports_.in.template get<Ac7cSignalInputs::vscl>())
        {
          vscl_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Ac7cSignalInputs::vscluel>())
        {
          vscluel_set_ = static_cast<RealT>(port.readSignal());
          vscluel_on_  = ONE<RealT>;
        }

        if (auto port = ports_.in.template get<Ac7cSignalInputs::vscloel>())
        {
          vscloel_set_ = static_cast<RealT>(port.readSignal());
          vscloel_on_  = ONE<RealT>;
        }

        const RealT omega   = static_cast<RealT>(omega_set_);
        const RealT ifd     = static_cast<RealT>(ifd_set_);
        const RealT ir      = this->toComponentBase(static_cast<RealT>(ir_set_));
        const RealT ii      = this->toComponentBase(static_cast<RealT>(ii_set_));
        const RealT vs      = static_cast<RealT>(vs_set_);
        const RealT vuel    = static_cast<RealT>(vuel_set_);
        const RealT voel    = static_cast<RealT>(voel_set_);
        const RealT vscl    = static_cast<RealT>(vscl_set_);
        const RealT vscluel = static_cast<RealT>(vscluel_set_);
        const RealT vscloel = static_cast<RealT>(vscloel_set_);

        ret = std::isfinite(efd) && std::isfinite(ec) && std::isfinite(omega) && std::isfinite(ifd) && std::isfinite(ir) && std::isfinite(ii) && std::isfinite(vs) && std::isfinite(vuel) && std::isfinite(voel) && std::isfinite(vscl) && std::isfinite(vscluel) && std::isfinite(vscloel);
        if (!ret)
        {
          Log::error() << "Ac7c: initial values must be finite\n";
          return 1;
        }

        ret = ec > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Ac7c: initial bus voltage must be nonzero\n";
          return 1;
        }

        const RealT vrect = efd / (ONE<RealT> + spd_on_ * omega);

        ret = vrect > ZERO<RealT> && ifd >= ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Ac7c: initial field voltage must be positive and field current nonnegative\n";
          return 1;
        }

        const RealT ve  = rectifierSource(vrect, KC_ * ifd);
        const RealT vfe = Ke_ * ve + SB_ * Math::qramp(ve - SA_) + Kd_ * ifd;

        ret = ve >= Vemin_ && vfe <= Vfemax_;
        if (!ret)
        {
          Log::error() << "Ac7c: initial alternator voltage is outside the limits\n";
          return 1;
        }

        const RealT efe  = vfe;
        const RealT ver1 = gvr_ * vtr - gvi_ * vti - gir_ * ii - gii_ * ir + gdc_;
        const RealT vei1 = gvr_ * vti + gvi_ * vtr + gir_ * ir - gii_ * ii;
        const RealT ve1  = std::sqrt(ver1 * ver1 + vei1 * vei1);
        const RealT vb   = Math::min(ve1 * static_cast<RealT>(rectifier(static_cast<ScalarT>(KC1_ * vfe / ve1))), Vbmax_);

        ret = vb > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Ac7c: initial rectified source voltage must be positive\n";
          return 1;
        }

        const RealT vsup = sup_on_ * vb + (ONE<RealT> - sup_on_) * Kr_ * efd;

        ret = efe > -Kl_ * vfe;
        if (!ret)
        {
          Log::error() << "Ac7c: initial exciter field voltage is outside the limits\n";
          return 1;
        }

        const RealT vlva    = inverseMax(efe, -Kl_ * vfe, ONE<RealT>) / vsup;
        const RealT sclo_on = oel4_ * voel_on_;

        ret = sclo_on == ZERO<RealT> || vlva < voel;
        if (!ret)
        {
          Log::error() << "Ac7c: over-excitation limiter gate is active at initialization\n";
          return 1;
        }

        const RealT va = inverseMin(vlva, voel, sclo_on);

        ret = va > VaMin_ && va < VaMax_;
        if (!ret)
        {
          Log::error() << "Ac7c: initial amplifier output is outside the limits\n";
          return 1;
        }

        const RealT ua              = inverseClamp(va, VaMin_, VaMax_);
        RealT       amplifier_error = ZERO<RealT>;
        if (Kia_ == ZERO<RealT>)
        {
          amplifier_error = ua / Kpa_;
        }
        const RealT ea       = amplifier_error;
        const RealT xa       = ua - Kpa_ * ea;
        const RealT vlv2     = ea + KF1_ * efd + KF2_ * vfe;
        const RealT sclo_on2 = scl3_ * vscloel_on_;
        const RealT oel_on2  = oel3_ * voel_on_;
        const RealT sclu_on2 = scl3_ * vscluel_on_;
        const RealT uel_on2  = uel3_ * vuel_on_;

        ret = sclo_on2 == ZERO<RealT> || vlv2 < vscloel;
        if (!ret)
        {
          Log::error() << "Ac7c: over-excitation limiter gate is active at initialization\n";
          return 1;
        }

        const RealT vl2 = inverseMin(vlv2, vscloel, sclo_on2);

        ret = oel_on2 == ZERO<RealT> || vl2 < voel;
        if (!ret)
        {
          Log::error() << "Ac7c: over-excitation limiter gate is active at initialization\n";
          return 1;
        }

        const RealT vhv2 = inverseMin(vl2, voel, oel_on2);

        ret = sclu_on2 == ZERO<RealT> || vhv2 > vscluel;
        if (!ret)
        {
          Log::error() << "Ac7c: under-excitation limiter gate is active at initialization\n";
          return 1;
        }

        const RealT vh2 = inverseMax(vhv2, vscluel, sclu_on2);

        ret = uel_on2 == ZERO<RealT> || vh2 > vuel;
        if (!ret)
        {
          Log::error() << "Ac7c: under-excitation limiter gate is active at initialization\n";
          return 1;
        }

        const RealT vpid = inverseMax(vh2, vuel, uel_on2);

        ret = vpid > Vrmin_ && vpid < Vrmax_;
        if (!ret)
        {
          Log::error() << "Ac7c: initial PID regulator output is outside the limits\n";
          return 1;
        }

        const RealT upid  = inverseClamp(vpid, Vrmin_, Vrmax_);
        RealT       error = ZERO<RealT>;
        if (Kir_ == ZERO<RealT>)
        {
          error = upid / Kpr_;
        }
        const RealT ev       = error;
        const RealT xr       = upid - Kpr_ * ev;
        const RealT xd       = ev;
        const RealT sclo_on1 = scl2_ * vscloel_on_;
        const RealT oel_on1  = oel2_ * voel_on_;
        const RealT sclu_on1 = scl2_ * vscluel_on_;
        const RealT uel_on1  = uel2_ * vuel_on_;

        ret = sclo_on1 == ZERO<RealT> || ev < vscloel;
        if (!ret)
        {
          Log::error() << "Ac7c: over-excitation limiter gate is active at initialization\n";
          return 1;
        }

        const RealT vl1 = inverseMin(ev, vscloel, sclo_on1);

        ret = oel_on1 == ZERO<RealT> || vl1 < voel;
        if (!ret)
        {
          Log::error() << "Ac7c: over-excitation limiter gate is active at initialization\n";
          return 1;
        }

        const RealT vps  = inverseMin(vl1, voel, oel_on1);
        const RealT vhv1 = vps - vos2_ * vs;

        ret = sclu_on1 == ZERO<RealT> || vhv1 > vscluel;
        if (!ret)
        {
          Log::error() << "Ac7c: under-excitation limiter gate is active at initialization\n";
          return 1;
        }

        const RealT vh1 = inverseMax(vhv1, vscluel, sclu_on1);

        ret = uel_on1 == ZERO<RealT> || vh1 > vuel;
        if (!ret)
        {
          Log::error() << "Ac7c: under-excitation limiter gate is active at initialization\n";
          return 1;
        }

        const RealT esum = inverseMax(vh1, vuel, uel_on1);
        const RealT vhc  = vhv1 + ec;
        const RealT xf   = vfe;
        const RealT vc   = ec;

        y[VE]    = ve;
        y[VC]    = vc;
        y[XR]    = xr;
        y[XD]    = xd;
        y[XF]    = xf;
        y[XA]    = xa;
        y[VHC]   = vhc;
        y[UPID]  = upid;
        y[VPID]  = vpid;
        y[VHV2]  = vhv2;
        y[VA]    = va;
        y[VB]    = vb;
        y[EFE]   = efe;
        y[VFE]   = vfe;
        y[VRECT] = vrect;

        vref_set_ = esum + vc - vos1_ * vs - uel1_ * vuel - oel1_ * voel - scl1_ * vscl;
        if (auto port = ports_.in.template get<Ac7cSignalInputs::vref>())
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
      int Ac7c<scalar_type, index_type>::tagDifferentiable()
      {
        const auto VE = static_cast<size_t>(Ac7cInternalVariables::VE);
        const auto VC = static_cast<size_t>(Ac7cInternalVariables::VC);
        const auto XR = static_cast<size_t>(Ac7cInternalVariables::XR);
        const auto XD = static_cast<size_t>(Ac7cInternalVariables::XD);
        const auto XF = static_cast<size_t>(Ac7cInternalVariables::XF);
        const auto XA = static_cast<size_t>(Ac7cInternalVariables::XA);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VE] = true;
        tag_[VC] = true;
        tag_[XR] = true;
        tag_[XD] = true;
        tag_[XF] = true;
        tag_[XA] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Ac7c<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Ac7c<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA   = static_cast<size_t>(Ac7cExternalVariables::OMEGA);
        const auto IFD     = static_cast<size_t>(Ac7cExternalVariables::IFD);
        const auto IR      = static_cast<size_t>(Ac7cExternalVariables::IR);
        const auto II      = static_cast<size_t>(Ac7cExternalVariables::II);
        const auto VREF    = static_cast<size_t>(Ac7cExternalVariables::VREF);
        const auto VS      = static_cast<size_t>(Ac7cExternalVariables::VS);
        const auto VUEL    = static_cast<size_t>(Ac7cExternalVariables::VUEL);
        const auto VOEL    = static_cast<size_t>(Ac7cExternalVariables::VOEL);
        const auto VSCL    = static_cast<size_t>(Ac7cExternalVariables::VSCL);
        const auto VSCLUEL = static_cast<size_t>(Ac7cExternalVariables::VSCLUEL);
        const auto VSCLOEL = static_cast<size_t>(Ac7cExternalVariables::VSCLOEL);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Ac7cSignalInputs::speed>())
        {
          ws_indices_[OMEGA] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ac7cSignalInputs::ifd>())
        {
          ws_indices_[IFD] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ac7cSignalInputs::ir>())
        {
          ws_indices_[IR] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ac7cSignalInputs::ii>())
        {
          ws_indices_[II] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ac7cSignalInputs::vref>())
        {
          ws_indices_[VREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ac7cSignalInputs::vs>())
        {
          ws_indices_[VS] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ac7cSignalInputs::vuel>())
        {
          ws_indices_[VUEL] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ac7cSignalInputs::voel>())
        {
          ws_indices_[VOEL] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ac7cSignalInputs::vscl>())
        {
          ws_indices_[VSCL] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ac7cSignalInputs::vscluel>())
        {
          ws_indices_[VSCLUEL] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ac7cSignalInputs::vscloel>())
        {
          ws_indices_[VSCLOEL] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Ac7c<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA   = static_cast<size_t>(Ac7cExternalVariables::OMEGA);
        const auto IFD     = static_cast<size_t>(Ac7cExternalVariables::IFD);
        const auto IR      = static_cast<size_t>(Ac7cExternalVariables::IR);
        const auto II      = static_cast<size_t>(Ac7cExternalVariables::II);
        const auto VREF    = static_cast<size_t>(Ac7cExternalVariables::VREF);
        const auto VS      = static_cast<size_t>(Ac7cExternalVariables::VS);
        const auto VUEL    = static_cast<size_t>(Ac7cExternalVariables::VUEL);
        const auto VOEL    = static_cast<size_t>(Ac7cExternalVariables::VOEL);
        const auto VSCL    = static_cast<size_t>(Ac7cExternalVariables::VSCL);
        const auto VSCLUEL = static_cast<size_t>(Ac7cExternalVariables::VSCLUEL);
        const auto VSCLOEL = static_cast<size_t>(Ac7cExternalVariables::VSCLOEL);

        auto* ws = ws_.getData();

        ws[OMEGA]   = omega_set_;
        ws[IFD]     = ifd_set_;
        ws[IR]      = ir_set_;
        ws[II]      = ii_set_;
        ws[VREF]    = vref_set_;
        ws[VS]      = vs_set_;
        ws[VUEL]    = vuel_set_;
        ws[VOEL]    = voel_set_;
        ws[VSCL]    = vscl_set_;
        ws[VSCLUEL] = vscluel_set_;
        ws[VSCLOEL] = vscloel_set_;

        if (auto port = ports_.in.template get<Ac7cSignalInputs::speed>())
        {
          ws[OMEGA] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ac7cSignalInputs::ifd>())
        {
          ws[IFD] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ac7cSignalInputs::ir>())
        {
          ws[IR] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ac7cSignalInputs::ii>())
        {
          ws[II] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ac7cSignalInputs::vref>())
        {
          ws[VREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ac7cSignalInputs::vs>())
        {
          ws[VS] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ac7cSignalInputs::vuel>())
        {
          ws[VUEL] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ac7cSignalInputs::voel>())
        {
          ws[VOEL] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ac7cSignalInputs::vscl>())
        {
          ws[VSCL] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ac7cSignalInputs::vscluel>())
        {
          ws[VSCLUEL] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ac7cSignalInputs::vscloel>())
        {
          ws[VSCLOEL] = port.readSignal();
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
      const Model::VariableMonitorBase* Ac7c<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Ac7c<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto VE    = static_cast<size_t>(Ac7cInternalVariables::VE);
        const auto VC    = static_cast<size_t>(Ac7cInternalVariables::VC);
        const auto XR    = static_cast<size_t>(Ac7cInternalVariables::XR);
        const auto XD    = static_cast<size_t>(Ac7cInternalVariables::XD);
        const auto XF    = static_cast<size_t>(Ac7cInternalVariables::XF);
        const auto XA    = static_cast<size_t>(Ac7cInternalVariables::XA);
        const auto VHC   = static_cast<size_t>(Ac7cInternalVariables::VHC);
        const auto UPID  = static_cast<size_t>(Ac7cInternalVariables::UPID);
        const auto VPID  = static_cast<size_t>(Ac7cInternalVariables::VPID);
        const auto VHV2  = static_cast<size_t>(Ac7cInternalVariables::VHV2);
        const auto VA    = static_cast<size_t>(Ac7cInternalVariables::VA);
        const auto VB    = static_cast<size_t>(Ac7cInternalVariables::VB);
        const auto EFE   = static_cast<size_t>(Ac7cInternalVariables::EFE);
        const auto VFE   = static_cast<size_t>(Ac7cInternalVariables::VFE);
        const auto VRECT = static_cast<size_t>(Ac7cInternalVariables::VRECT);
        const auto EFD   = static_cast<size_t>(Ac7cInternalVariables::EFD);

        const auto OMEGA   = static_cast<size_t>(Ac7cExternalVariables::OMEGA);
        const auto IFD     = static_cast<size_t>(Ac7cExternalVariables::IFD);
        const auto IR      = static_cast<size_t>(Ac7cExternalVariables::IR);
        const auto II      = static_cast<size_t>(Ac7cExternalVariables::II);
        const auto VREF    = static_cast<size_t>(Ac7cExternalVariables::VREF);
        const auto VS      = static_cast<size_t>(Ac7cExternalVariables::VS);
        const auto VUEL    = static_cast<size_t>(Ac7cExternalVariables::VUEL);
        const auto VOEL    = static_cast<size_t>(Ac7cExternalVariables::VOEL);
        const auto VSCL    = static_cast<size_t>(Ac7cExternalVariables::VSCL);
        const auto VSCLUEL = static_cast<size_t>(Ac7cExternalVariables::VSCLUEL);
        const auto VSCLOEL = static_cast<size_t>(Ac7cExternalVariables::VSCLOEL);

        const ScalarT ve    = y[VE];
        const ScalarT vc    = y[VC];
        const ScalarT xr    = y[XR];
        const ScalarT xd    = y[XD];
        const ScalarT xf    = y[XF];
        const ScalarT xa    = y[XA];
        const ScalarT vhc   = y[VHC];
        const ScalarT upid  = y[UPID];
        const ScalarT vpid  = y[VPID];
        const ScalarT vhv2  = y[VHV2];
        const ScalarT va    = y[VA];
        const ScalarT vb    = y[VB];
        const ScalarT efe   = y[EFE];
        const ScalarT vfe   = y[VFE];
        const ScalarT vrect = y[VRECT];
        const ScalarT efd   = y[EFD];

        const ScalarT ve_dot = yp[VE];
        const ScalarT vc_dot = yp[VC];
        const ScalarT xr_dot = yp[XR];
        const ScalarT xd_dot = yp[XD];
        const ScalarT xf_dot = yp[XF];
        const ScalarT xa_dot = yp[XA];

        const ScalarT omega   = ws[OMEGA];
        const ScalarT ifd     = ws[IFD];
        const ScalarT ir      = this->toComponentBase(ws[IR]);
        const ScalarT ii      = this->toComponentBase(ws[II]);
        const ScalarT vref    = ws[VREF];
        const ScalarT vs      = ws[VS];
        const ScalarT vuel    = ws[VUEL];
        const ScalarT voel    = ws[VOEL];
        const ScalarT vscl    = ws[VSCL];
        const ScalarT vscluel = ws[VSCLUEL];
        const ScalarT vscloel = ws[VSCLOEL];

        const ScalarT ec  = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);
        const ScalarT vtr = wb[0];
        const ScalarT vti = wb[1];

        const ScalarT vf   = KF3_ / Tf_ * (vfe - xf);
        const ScalarT esum = vref + vos1_ * vs + uel1_ * vuel + oel1_ * voel + scl1_ * vscl - vc - vf;
        const ScalarT vh1  = esum + uel2_ * vuel_on_ * (Math::max(esum, vuel) - esum);
        const ScalarT vhv1 = vhc - vc;
        const ScalarT vps  = vhv1 + vos2_ * vs;
        const ScalarT vl1  = vps + oel2_ * voel_on_ * (Math::min(vps, voel) - vps);
        const ScalarT ev   = vl1 + scl2_ * vscloel_on_ * (Math::min(vl1, vscloel) - vl1);
        const ScalarT vh2  = vpid + uel3_ * vuel_on_ * (Math::max(vpid, vuel) - vpid);
        const ScalarT vl2  = vhv2 + oel3_ * voel_on_ * (Math::min(vhv2, voel) - vhv2);
        const ScalarT vlv2 = vl2 + scl3_ * vscloel_on_ * (Math::min(vl2, vscloel) - vl2);
        const ScalarT ea   = vlv2 - KF1_ * efd - KF2_ * vfe;
        const ScalarT ua   = Kpa_ * ea + xa;
        const ScalarT vlva = va + oel4_ * voel_on_ * (Math::min(va, voel) - va);
        const ScalarT ver1 = gvr_ * vtr - gvi_ * vti - gir_ * ii - gii_ * ir + gdc_;
        const ScalarT vei1 = gvr_ * vti + gvi_ * vtr + gir_ * ir - gii_ * ii;
        const ScalarT ve1  = std::sqrt(ver1 * ver1 + vei1 * vei1);
        const ScalarT vsup = sup_on_ * vb + (ONE<RealT> - sup_on_) * Kr_ * efd;

        f[VE]    = -ve_dot + awfe(ve, vfe, (efe - vfe) / Te_, Vemin_, Vfemax_);
        f[VC]    = -vc_dot + (ec - vc) / Tr_;
        f[XR]    = -xr_dot + Math::antiwindup(upid, Kir_ * ev, Vrmin_, Vrmax_);
        f[XD]    = -xd_dot + (ev - xd) / Tdr_;
        f[XF]    = -xf_dot + (vfe - xf) / Tf_;
        f[XA]    = -xa_dot + Math::antiwindup(ua, Kia_ * ea, VaMin_, VaMax_);
        f[VHC]   = -vhc + vc + vh1 + scl2_ * vscluel_on_ * (Math::max(vh1, vscluel) - vh1);
        f[UPID]  = -upid + Kpr_ * ev + xr + Kdr_ / Tdr_ * (ev - xd);
        f[VPID]  = -vpid + Math::clamp(upid, Vrmin_, Vrmax_);
        f[VHV2]  = -vhv2 + vh2 + scl3_ * vscluel_on_ * (Math::max(vh2, vscluel) - vh2);
        f[VA]    = -va + Math::clamp(ua, VaMin_, VaMax_);
        f[VB]    = -vb + Math::min(ve1 * rectifier(KC1_ * vfe / ve1), Vbmax_);
        f[EFE]   = -efe + Math::max(vsup * vlva, -Kl_ * vfe);
        f[VFE]   = -vfe + Ke_ * ve + SB_ * Math::qramp(ve - SA_) + Kd_ * ifd;
        f[VRECT] = -vrect + ve * rectifier(KC_ * ifd / ve);
        f[EFD]   = -efd + (ONE<RealT> + spd_on_ * omega) * vrect;

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Smooth anti-windup derivative of the limited alternator voltage
       *
       * The field-current limit blocks growth when the feedback @p vfe exceeds @p vfemax.
       *
       * @param[in] ve Alternator voltage.
       * @param[in] vfe Exciter field-current feedback.
       * @param[in] f Unconstrained derivative of @p ve.
       * @param[in] vemin Lower limit of @p ve.
       * @param[in] vfemax Upper limit of @p vfe.
       * @return Anti-windup-limited derivative.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Ac7c<scalar_type, index_type>::awfe(ScalarT ve, ScalarT vfe, ScalarT f, RealT vemin, RealT vfemax)
      {
        const ScalarT above = Math::above(ve, vemin);
        const ScalarT below = Math::below(vfe, vfemax);
        return (above * below + (ONE<RealT> - below) * Math::sigmoid(-f) + (ONE<RealT> - above) * Math::sigmoid(f)) * f;
      }

      /**
       * @brief Rectifier loading factor
       *
       * Smooth form of the three-mode commutation characteristic. Its pieces meet at the mode boundaries.
       *
       * @param[in] in Normalized field current.
       * @return Rectifier loading factor.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Ac7c<scalar_type, index_type>::rectifier(ScalarT in)
      {
        const RealT   sqrt3 = std::numbers::sqrt3_v<RealT>;
        const RealT   in1   = static_cast<RealT>(0.25) * sqrt3;
        const RealT   in2   = static_cast<RealT>(0.75);
        const ScalarT mode1 = Math::clamp(in, ZERO<RealT>, in1);
        const ScalarT mode2 = Math::clamp(in, in1, in2);
        const ScalarT mode3 = Math::clamp(in, in2, ONE<RealT>);
        return ONE<RealT> - mode1 / sqrt3 + std::sqrt(in2 - mode2 * mode2) - in2 - sqrt3 * (mode3 - in2);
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
      typename Ac7c<scalar_type, index_type>::RealT Ac7c<scalar_type, index_type>::bisect(RealT a, RealT b, FuncT residual)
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
       * @brief Solve the source voltage behind a loaded rectifier
       *
       * Used only by initialize(). Finds the voltage @f$V@f$ with @f$V F_\mathrm{ex}(D/V)@f$ equal to the target.
       *
       * @param[in] target Positive rectifier output voltage.
       * @param[in] drop Nonnegative commutation drop @f$D = K_C I_\mathrm{fd}@f$.
       * @return Source voltage.
       */
      template <typename scalar_type, typename index_type>
      typename Ac7c<scalar_type, index_type>::RealT Ac7c<scalar_type, index_type>::rectifierSource(RealT target, RealT drop) const
      {
        const RealT upper = std::max(static_cast<RealT>(3.0) * target, static_cast<RealT>(1.5) * drop);
        return bisect(std::max(target, drop), upper, [target, drop](RealT v)
                      { return v * static_cast<RealT>(rectifier(static_cast<ScalarT>(drop / v))) - target; });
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
      typename Ac7c<scalar_type, index_type>::RealT Ac7c<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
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
      typename Ac7c<scalar_type, index_type>::RealT Ac7c<scalar_type, index_type>::inverseRamp(RealT value) const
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
      typename Ac7c<scalar_type, index_type>::RealT Ac7c<scalar_type, index_type>::inverseMax(RealT value, RealT other, RealT on) const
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
      typename Ac7c<scalar_type, index_type>::RealT Ac7c<scalar_type, index_type>::inverseMin(RealT value, RealT other, RealT on) const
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
      void Ac7c<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Ac7c");

        mva_    = reader.readReal(Params::mva).value_or(mva_);
        OEL_    = reader.readInteger(Params::OEL).value_or(OEL_);
        UEL_    = reader.readInteger(Params::UEL).value_or(UEL_);
        SCL_    = reader.readInteger(Params::SCL).value_or(SCL_);
        VOS_    = reader.readInteger(Params::VOS).value_or(VOS_);
        SW1_    = reader.readInteger(Params::SW1).value_or(SW1_);
        SW2_    = reader.readInteger(Params::SW2).value_or(SW2_);
        Tr_     = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Kpr_    = reader.readReal(Params::Kpr).value_or(Kpr_);
        Kir_    = reader.readReal(Params::Kir).value_or(Kir_);
        Kdr_    = reader.readReal(Params::Kdr).value_or(Kdr_);
        Tdr_    = reader.readNonNegative(Params::Tdr).value_or(Tdr_);
        Vrmax_  = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_  = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Kpa_    = reader.readReal(Params::Kpa).value_or(Kpa_);
        Kia_    = reader.readReal(Params::Kia).value_or(Kia_);
        VaMax_  = reader.readReal(Params::VaMax).value_or(VaMax_);
        VaMin_  = reader.readReal(Params::VaMin).value_or(VaMin_);
        Kp_     = reader.readNonNegative(Params::Kp).value_or(Kp_);
        Kl_     = reader.readNonNegative(Params::Kl).value_or(Kl_);
        KF1_    = reader.readReal(Params::KF1).value_or(KF1_);
        KF2_    = reader.readReal(Params::KF2).value_or(KF2_);
        KF3_    = reader.readReal(Params::KF3).value_or(KF3_);
        Tf_     = reader.readNonNegative(Params::Tf).value_or(Tf_);
        KC_     = reader.readNonNegative(Params::KC).value_or(KC_);
        Kd_     = reader.readReal(Params::Kd).value_or(Kd_);
        Ke_     = reader.readReal(Params::Ke).value_or(Ke_);
        Te_     = reader.readNonNegative(Params::Te).value_or(Te_);
        Vfemax_ = reader.readReal(Params::Vfemax).value_or(Vfemax_);
        Vemin_  = reader.readReal(Params::Vemin).value_or(Vemin_);
        E1_     = reader.readReal(Params::E1).value_or(E1_);
        SE1_    = reader.readReal(Params::SE1).value_or(SE1_);
        E2_     = reader.readReal(Params::E2).value_or(E2_);
        SE2_    = reader.readReal(Params::SE2).value_or(SE2_);
        Ki_     = reader.readNonNegative(Params::Ki).value_or(Ki_);
        XL_     = reader.readReal(Params::XL).value_or(XL_);
        ThetaP_ = reader.readReal(Params::ThetaP).value_or(ThetaP_);
        KC1_    = reader.readNonNegative(Params::KC1).value_or(KC1_);
        Vbmax_  = reader.readReal(Params::Vbmax).value_or(Vbmax_);
        Kr_     = reader.readReal(Params::Kr).value_or(Kr_);
        Spdmlt_ = reader.readBool(Params::Spdmlt).value_or(Spdmlt_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Ac7c<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[static_cast<size_t>(Ac7cInternalVariables::EFD)]; });
        monitor_->set(Variable::ve, [this]
                      { return y_.getData()[static_cast<size_t>(Ac7cInternalVariables::VE)]; });
        monitor_->set(Variable::efe, [this]
                      { return y_.getData()[static_cast<size_t>(Ac7cInternalVariables::EFE)]; });
        monitor_->set(Variable::vfe, [this]
                      { return y_.getData()[static_cast<size_t>(Ac7cInternalVariables::VFE)]; });
        monitor_->set(Variable::vpid, [this]
                      { return y_.getData()[static_cast<size_t>(Ac7cInternalVariables::VPID)]; });
        monitor_->set(Variable::va, [this]
                      { return y_.getData()[static_cast<size_t>(Ac7cInternalVariables::VA)]; });
        monitor_->set(Variable::vb, [this]
                      { return y_.getData()[static_cast<size_t>(Ac7cInternalVariables::VB)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Ac7c<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Ac7c: Tr, Tdr, Tf, and Te below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Ac7c<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tr_ < TIME_CONSTANT_MINIMUM || Tdr_ < TIME_CONSTANT_MINIMUM || Tf_ < TIME_CONSTANT_MINIMUM || Te_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tr_  = std::max(Tr_, TIME_CONSTANT_MINIMUM);
        Tdr_ = std::max(Tdr_, TIME_CONSTANT_MINIMUM);
        Tf_  = std::max(Tf_, TIME_CONSTANT_MINIMUM);
        Te_  = std::max(Te_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        // E S(E) = SB qramp(E - SA) through both points; zero when disabled or rejected by verify()
        if (SE1_ == ZERO<RealT> && E2_ != E1_)
        {
          SA_ = E1_;
          SB_ = SE2_ * E2_ / ((E2_ - E1_) * (E2_ - E1_));
        }
        else if (SE2_ == ZERO<RealT> && E2_ != E1_)
        {
          SA_ = E2_;
          SB_ = SE1_ * E1_ / ((E2_ - E1_) * (E2_ - E1_));
        }
        else if (SE1_ * E1_ > ZERO<RealT> && SE2_ * E2_ > ZERO<RealT> && SE1_ * E1_ != SE2_ * E2_)
        {
          const RealT ratio = std::sqrt(SE2_ * E2_ / (SE1_ * E1_));
          SA_               = (ratio * E1_ - E2_) / (ratio - ONE<RealT>);
          SB_               = SE1_ * E1_ / ((E1_ - SA_) * (E1_ - SA_));
        }

        if (UEL_ == static_cast<IdxT>(1))
        {
          uel1_ = ONE<RealT>;
        }
        if (UEL_ == static_cast<IdxT>(2))
        {
          uel2_ = ONE<RealT>;
        }
        if (UEL_ == static_cast<IdxT>(3))
        {
          uel3_ = ONE<RealT>;
        }
        if (OEL_ == static_cast<IdxT>(1))
        {
          oel1_ = ONE<RealT>;
        }
        if (OEL_ == static_cast<IdxT>(2))
        {
          oel2_ = ONE<RealT>;
        }
        if (OEL_ == static_cast<IdxT>(3))
        {
          oel3_ = ONE<RealT>;
        }
        if (OEL_ == static_cast<IdxT>(4))
        {
          oel4_ = ONE<RealT>;
        }
        if (SCL_ == static_cast<IdxT>(1))
        {
          scl1_ = ONE<RealT>;
        }
        if (SCL_ == static_cast<IdxT>(2))
        {
          scl2_ = ONE<RealT>;
        }
        if (SCL_ == static_cast<IdxT>(3))
        {
          scl3_ = ONE<RealT>;
        }
        if (VOS_ == static_cast<IdxT>(1))
        {
          vos1_ = ONE<RealT>;
        }
        if (VOS_ == static_cast<IdxT>(2))
        {
          vos2_ = ONE<RealT>;
        }
        if (SW1_ == static_cast<IdxT>(1))
        {
          src_on_ = ONE<RealT>;
        }
        const RealT theta = ThetaP_ * std::numbers::pi_v<RealT> / static_cast<RealT>(180.0);
        gvr_              = src_on_ * Kp_ * std::cos(theta);
        gvi_              = src_on_ * Kp_ * std::sin(theta);
        gir_              = src_on_ * Ki_ + gvr_ * XL_;
        gii_              = gvi_ * XL_;
        gdc_              = Kp_ - src_on_ * Kp_;
        if (SW2_ == static_cast<IdxT>(1))
        {
          sup_on_ = ONE<RealT>;
        }
        if (Spdmlt_)
        {
          spd_on_ = ONE<RealT>;
        }
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Ac7c<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Ac7c<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
