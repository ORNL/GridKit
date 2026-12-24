/**
 * @file Ac11cImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the AC11C exciter model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>
#include <limits>
#include <numbers>
#include <numeric>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/AC11C/Ac11c.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/AC11C/Ac11cData.hpp>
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
       * @brief Construct a AC11C exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Ac11c<scalar_type, index_type>::Ac11c(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Ac11cInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Ac11c<scalar_type, index_type>::~Ac11c()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Ac11c<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Ac11c<scalar_type, index_type>::allocate()
      {
        const auto EFD = static_cast<size_t>(Ac11cInternalVariables::EFD);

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

        const auto signal_size = Utilities::enum_size<Ac11cExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Ac11cSignalOutputs::efd>())
        {
          port.link(&y[EFD], &(this->getVariableIndex(static_cast<IdxT>(EFD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the AC11C configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Ac11c<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Ac11c");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Kpa_ > ZERO<RealT>, "Kpa must be positive");
        checks.check(KPU_ > ZERO<RealT>, "KPU must be positive");
        checks.check(KPO_ > ZERO<RealT>, "KPO must be positive");
        checks.check(Kb_ > ZERO<RealT>, "Kb must be positive");
        checks.check(KP_ > ZERO<RealT>, "KP must be positive");
        checks.check(VbMax1_ > ZERO<RealT>, "VbMax1 must be positive");
        checks.check(VRmin_ < VRmax_, "VRmin must be less than VRmax");
        checks.check(VRSmin_ < VRSmax_, "VRSmin must be less than VRSmax");
        checks.check(VaMin_ < VaMax_, "VaMin must be less than VaMax");
        checks.check(OEL_ >= static_cast<IdxT>(0) && OEL_ <= static_cast<IdxT>(3), "OEL must be 0, 1, 2, or 3");
        checks.check(UEL_ >= static_cast<IdxT>(0) && UEL_ <= static_cast<IdxT>(3), "UEL must be 0, 1, 2, or 3");
        checks.check(SCL_ >= static_cast<IdxT>(0) && SCL_ <= static_cast<IdxT>(3), "SCL must be 0, 1, 2, or 3");
        checks.check(VOS_ >= static_cast<IdxT>(0) && VOS_ <= static_cast<IdxT>(3), "VOS must be 0, 1, 2, or 3");
        checks.check(SW1_ >= static_cast<IdxT>(1) && SW1_ <= static_cast<IdxT>(2), "SW1 must be 1 or 2");
        checks.check((KC_ == ZERO<RealT> && Kd_ == ZERO<RealT>) || ports_.in.template get<Ac11cSignalInputs::ifd>().connected(), "ifd signal is required when KC or Kd is nonzero");
        checks.check((gir_ == ZERO<RealT> && gii_ == ZERO<RealT> && KI2_ == ZERO<RealT>) || (ports_.in.template get<Ac11cSignalInputs::ir>().connected() && ports_.in.template get<Ac11cSignalInputs::ii>().connected()), "ir and ii signals are required when a source depends on the terminal current");

        const bool sb_disabled = SE1_ == ZERO<RealT> && SE2_ == ZERO<RealT>;
        const bool sb_ordered  = (E2_ > E1_ && SE2_ > SE1_) || (E2_ < E1_ && SE2_ < SE1_);
        checks.check(SE1_ >= ZERO<RealT> && SE2_ >= ZERO<RealT>, "SE1 and SE2 must be non-negative");
        checks.check(sb_disabled || (E1_ > ZERO<RealT> && E2_ > ZERO<RealT> && sb_ordered), "E1/E2 must be positive and ordered consistently with SE1/SE2");
        checks.check(ports_.out.template get<Ac11cSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        auto check_attached_signal = [&]<Ac11cSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Ac11cSignalInputs::ifd>("ifd");
        check_attached_signal.template operator()<Ac11cSignalInputs::ir>("ir");
        check_attached_signal.template operator()<Ac11cSignalInputs::ii>("ii");
        check_attached_signal.template operator()<Ac11cSignalInputs::vref>("vref");
        check_attached_signal.template operator()<Ac11cSignalInputs::vs>("vs");
        check_attached_signal.template operator()<Ac11cSignalInputs::vuel>("vuel");
        check_attached_signal.template operator()<Ac11cSignalInputs::voel>("voel");
        check_attached_signal.template operator()<Ac11cSignalInputs::vscl>("vscl");
        check_attached_signal.template operator()<Ac11cSignalInputs::vscluel>("vscluel");
        check_attached_signal.template operator()<Ac11cSignalInputs::vscloel>("vscloel");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Ac11c<scalar_type, index_type>::initialize()
      {
        const auto VE    = static_cast<size_t>(Ac11cInternalVariables::VE);
        const auto VC    = static_cast<size_t>(Ac11cInternalVariables::VC);
        const auto XB    = static_cast<size_t>(Ac11cInternalVariables::XB);
        const auto XN    = static_cast<size_t>(Ac11cInternalVariables::XN);
        const auto XBP   = static_cast<size_t>(Ac11cInternalVariables::XBP);
        const auto XP    = static_cast<size_t>(Ac11cInternalVariables::XP);
        const auto XU    = static_cast<size_t>(Ac11cInternalVariables::XU);
        const auto XO    = static_cast<size_t>(Ac11cInternalVariables::XO);
        const auto LIM   = static_cast<size_t>(Ac11cInternalVariables::LIM);
        const auto BST   = static_cast<size_t>(Ac11cInternalVariables::BST);
        const auto VHC   = static_cast<size_t>(Ac11cInternalVariables::VHC);
        const auto UN    = static_cast<size_t>(Ac11cInternalVariables::UN);
        const auto UU    = static_cast<size_t>(Ac11cInternalVariables::UU);
        const auto UO    = static_cast<size_t>(Ac11cInternalVariables::UO);
        const auto VR    = static_cast<size_t>(Ac11cInternalVariables::VR);
        const auto VHV2  = static_cast<size_t>(Ac11cInternalVariables::VHV2);
        const auto VA    = static_cast<size_t>(Ac11cInternalVariables::VA);
        const auto VB1   = static_cast<size_t>(Ac11cInternalVariables::VB1);
        const auto VB2   = static_cast<size_t>(Ac11cInternalVariables::VB2);
        const auto EFE   = static_cast<size_t>(Ac11cInternalVariables::EFE);
        const auto VFE   = static_cast<size_t>(Ac11cInternalVariables::VFE);
        const auto VRECT = static_cast<size_t>(Ac11cInternalVariables::VRECT);
        const auto EFD   = static_cast<size_t>(Ac11cInternalVariables::EFD);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Ac11c: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT efd = static_cast<RealT>(y[EFD]);
        const RealT vtr = static_cast<RealT>(Vr());
        const RealT vti = static_cast<RealT>(Vi());
        const RealT ec  = std::sqrt(vtr * vtr + vti * vti);

        if (auto port = ports_.in.template get<Ac11cSignalInputs::ifd>())
        {
          ifd_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Ac11cSignalInputs::ir>())
        {
          ir_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Ac11cSignalInputs::ii>())
        {
          ii_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Ac11cSignalInputs::vs>())
        {
          vs_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Ac11cSignalInputs::vuel>())
        {
          vuel_set_ = static_cast<RealT>(port.readSignal());
          vuel_on_  = ONE<RealT>;
        }

        if (auto port = ports_.in.template get<Ac11cSignalInputs::voel>())
        {
          voel_set_ = static_cast<RealT>(port.readSignal());
          voel_on_  = ONE<RealT>;
        }

        if (auto port = ports_.in.template get<Ac11cSignalInputs::vscl>())
        {
          vscl_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Ac11cSignalInputs::vscluel>())
        {
          vscluel_set_ = static_cast<RealT>(port.readSignal());
          vscluel_on_  = ONE<RealT>;
        }

        if (auto port = ports_.in.template get<Ac11cSignalInputs::vscloel>())
        {
          vscloel_set_ = static_cast<RealT>(port.readSignal());
          vscloel_on_  = ONE<RealT>;
        }

        const RealT ifd     = static_cast<RealT>(ifd_set_);
        const RealT ir      = this->toComponentBase(static_cast<RealT>(ir_set_));
        const RealT ii      = this->toComponentBase(static_cast<RealT>(ii_set_));
        const RealT vs      = static_cast<RealT>(vs_set_);
        const RealT vuel    = static_cast<RealT>(vuel_set_);
        const RealT voel    = static_cast<RealT>(voel_set_);
        const RealT vscl    = static_cast<RealT>(vscl_set_);
        const RealT vscluel = static_cast<RealT>(vscluel_set_);
        const RealT vscloel = static_cast<RealT>(vscloel_set_);

        ret = std::isfinite(efd) && std::isfinite(ec) && std::isfinite(ifd) && std::isfinite(ir) && std::isfinite(ii) && std::isfinite(vs) && std::isfinite(vuel) && std::isfinite(voel) && std::isfinite(vscl) && std::isfinite(vscluel) && std::isfinite(vscloel);
        if (!ret)
        {
          Log::error() << "Ac11c: initial values must be finite\n";
          return 1;
        }

        ret = ec > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Ac11c: initial bus voltage must be nonzero\n";
          return 1;
        }

        const RealT vrect = efd;

        ret = vrect > ZERO<RealT> && ifd >= ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Ac11c: initial field voltage must be positive and field current nonnegative\n";
          return 1;
        }

        const RealT ve  = rectifierSource(vrect, KC_ * ifd);
        const RealT vfe = Ke_ * ve + SB_ * Math::qramp(ve - SA_) + Kd_ * ifd;

        ret = ve >= Vemin_ && vfe <= Vfemax_;
        if (!ret)
        {
          Log::error() << "Ac11c: initial alternator voltage is outside the limits\n";
          return 1;
        }

        const RealT efe  = vfe;
        const RealT ver1 = gvr_ * vtr - gvi_ * vti - gir_ * ii - gii_ * ir + gdc_;
        const RealT vei1 = gvr_ * vti + gvi_ * vtr + gir_ * ir - gii_ * ii;
        const RealT ve1  = std::sqrt(ver1 * ver1 + vei1 * vei1);
        const RealT vb1  = Math::min(ve1 * static_cast<RealT>(rectifier(static_cast<ScalarT>(KC1_ * vfe / ve1))), VbMax1_);

        ret = vb1 > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Ac11c: initial rectified source voltage must be positive\n";
          return 1;
        }

        const RealT vi  = KBOOST_ + std::sqrt(KI2_ * KI2_ * (ir * ir + ii * ii) + vi_min_ * vi_min_);
        const RealT vb2 = Math::min(vi * static_cast<RealT>(rectifier(static_cast<ScalarT>(KC2_ * vfe / vi))), VbMax2_);
        const RealT bst = boost_on_ * Math::sigmoid(VBOOST_ - ec);
        const RealT va  = (efe - bst * vb2) / vb1;

        ret = va > VaMin_ && va < VaMax_;
        if (!ret)
        {
          Log::error() << "Ac11c: initial controller output is outside the limits\n";
          return 1;
        }

        ret = (vos2_ + vos3_) * std::abs(vs) < std::sqrt(std::numeric_limits<RealT>::epsilon());
        if (!ret)
        {
          Log::error() << "Ac11c: stabilizer signal must be zero at initialization when VOS is 2 or 3\n";
          return 1;
        }

        const RealT xbp      = ZERO<RealT>;
        const RealT xp       = ZERO<RealT>;
        const RealT vlv2     = inverseClamp(va, VaMin_, VaMax_) - Math::clamp(xp, VRSmin_, VRSmax_);
        const RealT sclo_on2 = scl3_ * vscloel_on_;
        const RealT oel_on2  = oel3_ * voel_on_;
        const RealT sclu_on2 = scl3_ * vscluel_on_;
        const RealT uel_on2  = uel3_ * vuel_on_;

        ret = sclo_on2 == ZERO<RealT> || vlv2 < vscloel;
        if (!ret)
        {
          Log::error() << "Ac11c: over-excitation limiter gate is active at initialization\n";
          return 1;
        }

        const RealT vl2 = inverseMin(vlv2, vscloel, sclo_on2);

        ret = oel_on2 == ZERO<RealT> || vl2 < voel;
        if (!ret)
        {
          Log::error() << "Ac11c: over-excitation limiter gate is active at initialization\n";
          return 1;
        }

        const RealT vhv2 = inverseMin(vl2, voel, oel_on2);

        ret = sclu_on2 == ZERO<RealT> || vhv2 > vscluel;
        if (!ret)
        {
          Log::error() << "Ac11c: under-excitation limiter gate is active at initialization\n";
          return 1;
        }

        const RealT vh2 = inverseMax(vhv2, vscluel, sclu_on2);

        ret = uel_on2 == ZERO<RealT> || vh2 > vuel;
        if (!ret)
        {
          Log::error() << "Ac11c: under-excitation limiter gate is active at initialization\n";
          return 1;
        }

        const RealT vr = inverseMax(vh2, vuel, uel_on2);

        ret = vr > VRmin_ && vr < VRmax_;
        if (!ret)
        {
          Log::error() << "Ac11c: initial regulator output is outside the limits\n";
          return 1;
        }

        const RealT xn       = inverseClamp(vr, VRmin_, VRmax_);
        const RealT xu       = xn;
        const RealT xo       = xn;
        const RealT un       = xn;
        const RealT uu       = xu;
        const RealT uo       = xo;
        const RealT xb       = ZERO<RealT>;
        const RealT vlv1     = -vos1_ * vs;
        const RealT sclo_on1 = scl2_ * vscloel_on_;
        const RealT oel_on1  = oel2_ * voel_on_;
        const RealT sclu_on1 = scl2_ * vscluel_on_;
        const RealT uel_on1  = uel2_ * vuel_on_;

        ret = sclo_on1 == ZERO<RealT> || vlv1 < vscloel;
        if (!ret)
        {
          Log::error() << "Ac11c: over-excitation limiter gate is active at initialization\n";
          return 1;
        }

        const RealT vl1 = inverseMin(vlv1, vscloel, sclo_on1);

        ret = oel_on1 == ZERO<RealT> || vl1 < voel;
        if (!ret)
        {
          Log::error() << "Ac11c: over-excitation limiter gate is active at initialization\n";
          return 1;
        }

        const RealT vhv1 = inverseMin(vl1, voel, oel_on1);

        ret = sclu_on1 == ZERO<RealT> || vhv1 > vscluel;
        if (!ret)
        {
          Log::error() << "Ac11c: under-excitation limiter gate is active at initialization\n";
          return 1;
        }

        const RealT vh1 = inverseMax(vhv1, vscluel, sclu_on1);

        ret = uel_on1 == ZERO<RealT> || vh1 > vuel;
        if (!ret)
        {
          Log::error() << "Ac11c: under-excitation limiter gate is active at initialization\n";
          return 1;
        }

        const RealT esum  = inverseMax(vh1, vuel, uel_on1);
        const RealT vhc   = vhv1 + ec;
        const RealT uact  = uel2_ * vuel_on_ * Math::sigmoid(vuel - esum);
        const RealT oact  = oel2_ * voel_on_ * Math::sigmoid(vhv1 - voel);
        const RealT uact3 = uel3_ * vuel_on_ * Math::sigmoid(vuel - vr);
        const RealT oact3 = oel3_ * voel_on_ * Math::sigmoid(vhv2 - voel);
        const RealT lim   = ONE<RealT> - (ONE<RealT> - uact - uact3) * (ONE<RealT> - oact - oact3);
        const RealT vc    = ec;

        y[VE]    = ve;
        y[VC]    = vc;
        y[XB]    = xb;
        y[XN]    = xn;
        y[XBP]   = xbp;
        y[XP]    = xp;
        y[XU]    = xu;
        y[XO]    = xo;
        y[LIM]   = lim;
        y[BST]   = bst;
        y[VHC]   = vhc;
        y[UN]    = un;
        y[UU]    = uu;
        y[UO]    = uo;
        y[VR]    = vr;
        y[VHV2]  = vhv2;
        y[VA]    = va;
        y[VB1]   = vb1;
        y[VB2]   = vb2;
        y[EFE]   = efe;
        y[VFE]   = vfe;
        y[VRECT] = vrect;

        vref_set_ = esum + vc - uel1_ * vuel - oel1_ * voel - scl1_ * vscl;
        if (auto port = ports_.in.template get<Ac11cSignalInputs::vref>())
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
      int Ac11c<scalar_type, index_type>::tagDifferentiable()
      {
        const auto VE  = static_cast<size_t>(Ac11cInternalVariables::VE);
        const auto VC  = static_cast<size_t>(Ac11cInternalVariables::VC);
        const auto XB  = static_cast<size_t>(Ac11cInternalVariables::XB);
        const auto XN  = static_cast<size_t>(Ac11cInternalVariables::XN);
        const auto XBP = static_cast<size_t>(Ac11cInternalVariables::XBP);
        const auto XP  = static_cast<size_t>(Ac11cInternalVariables::XP);
        const auto XU  = static_cast<size_t>(Ac11cInternalVariables::XU);
        const auto XO  = static_cast<size_t>(Ac11cInternalVariables::XO);
        const auto LIM = static_cast<size_t>(Ac11cInternalVariables::LIM);
        const auto BST = static_cast<size_t>(Ac11cInternalVariables::BST);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VE]  = true;
        tag_[VC]  = true;
        tag_[XB]  = true;
        tag_[XN]  = true;
        tag_[XBP] = true;
        tag_[XP]  = true;
        tag_[XU]  = true;
        tag_[XO]  = true;
        tag_[LIM] = true;
        tag_[BST] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Ac11c<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Ac11c<scalar_type, index_type>::setSignalIndices()
      {
        const auto IFD     = static_cast<size_t>(Ac11cExternalVariables::IFD);
        const auto IR      = static_cast<size_t>(Ac11cExternalVariables::IR);
        const auto II      = static_cast<size_t>(Ac11cExternalVariables::II);
        const auto VREF    = static_cast<size_t>(Ac11cExternalVariables::VREF);
        const auto VS      = static_cast<size_t>(Ac11cExternalVariables::VS);
        const auto VUEL    = static_cast<size_t>(Ac11cExternalVariables::VUEL);
        const auto VOEL    = static_cast<size_t>(Ac11cExternalVariables::VOEL);
        const auto VSCL    = static_cast<size_t>(Ac11cExternalVariables::VSCL);
        const auto VSCLUEL = static_cast<size_t>(Ac11cExternalVariables::VSCLUEL);
        const auto VSCLOEL = static_cast<size_t>(Ac11cExternalVariables::VSCLOEL);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Ac11cSignalInputs::ifd>())
        {
          ws_indices_[IFD] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ac11cSignalInputs::ir>())
        {
          ws_indices_[IR] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ac11cSignalInputs::ii>())
        {
          ws_indices_[II] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ac11cSignalInputs::vref>())
        {
          ws_indices_[VREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ac11cSignalInputs::vs>())
        {
          ws_indices_[VS] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ac11cSignalInputs::vuel>())
        {
          ws_indices_[VUEL] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ac11cSignalInputs::voel>())
        {
          ws_indices_[VOEL] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ac11cSignalInputs::vscl>())
        {
          ws_indices_[VSCL] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ac11cSignalInputs::vscluel>())
        {
          ws_indices_[VSCLUEL] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ac11cSignalInputs::vscloel>())
        {
          ws_indices_[VSCLOEL] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Ac11c<scalar_type, index_type>::evaluateResidual()
      {
        const auto IFD     = static_cast<size_t>(Ac11cExternalVariables::IFD);
        const auto IR      = static_cast<size_t>(Ac11cExternalVariables::IR);
        const auto II      = static_cast<size_t>(Ac11cExternalVariables::II);
        const auto VREF    = static_cast<size_t>(Ac11cExternalVariables::VREF);
        const auto VS      = static_cast<size_t>(Ac11cExternalVariables::VS);
        const auto VUEL    = static_cast<size_t>(Ac11cExternalVariables::VUEL);
        const auto VOEL    = static_cast<size_t>(Ac11cExternalVariables::VOEL);
        const auto VSCL    = static_cast<size_t>(Ac11cExternalVariables::VSCL);
        const auto VSCLUEL = static_cast<size_t>(Ac11cExternalVariables::VSCLUEL);
        const auto VSCLOEL = static_cast<size_t>(Ac11cExternalVariables::VSCLOEL);

        auto* ws = ws_.getData();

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

        if (auto port = ports_.in.template get<Ac11cSignalInputs::ifd>())
        {
          ws[IFD] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ac11cSignalInputs::ir>())
        {
          ws[IR] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ac11cSignalInputs::ii>())
        {
          ws[II] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ac11cSignalInputs::vref>())
        {
          ws[VREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ac11cSignalInputs::vs>())
        {
          ws[VS] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ac11cSignalInputs::vuel>())
        {
          ws[VUEL] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ac11cSignalInputs::voel>())
        {
          ws[VOEL] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ac11cSignalInputs::vscl>())
        {
          ws[VSCL] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ac11cSignalInputs::vscluel>())
        {
          ws[VSCLUEL] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ac11cSignalInputs::vscloel>())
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
      const Model::VariableMonitorBase* Ac11c<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Ac11c<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto VE    = static_cast<size_t>(Ac11cInternalVariables::VE);
        const auto VC    = static_cast<size_t>(Ac11cInternalVariables::VC);
        const auto XB    = static_cast<size_t>(Ac11cInternalVariables::XB);
        const auto XN    = static_cast<size_t>(Ac11cInternalVariables::XN);
        const auto XBP   = static_cast<size_t>(Ac11cInternalVariables::XBP);
        const auto XP    = static_cast<size_t>(Ac11cInternalVariables::XP);
        const auto XU    = static_cast<size_t>(Ac11cInternalVariables::XU);
        const auto XO    = static_cast<size_t>(Ac11cInternalVariables::XO);
        const auto LIM   = static_cast<size_t>(Ac11cInternalVariables::LIM);
        const auto BST   = static_cast<size_t>(Ac11cInternalVariables::BST);
        const auto VHC   = static_cast<size_t>(Ac11cInternalVariables::VHC);
        const auto UN    = static_cast<size_t>(Ac11cInternalVariables::UN);
        const auto UU    = static_cast<size_t>(Ac11cInternalVariables::UU);
        const auto UO    = static_cast<size_t>(Ac11cInternalVariables::UO);
        const auto VR    = static_cast<size_t>(Ac11cInternalVariables::VR);
        const auto VHV2  = static_cast<size_t>(Ac11cInternalVariables::VHV2);
        const auto VA    = static_cast<size_t>(Ac11cInternalVariables::VA);
        const auto VB1   = static_cast<size_t>(Ac11cInternalVariables::VB1);
        const auto VB2   = static_cast<size_t>(Ac11cInternalVariables::VB2);
        const auto EFE   = static_cast<size_t>(Ac11cInternalVariables::EFE);
        const auto VFE   = static_cast<size_t>(Ac11cInternalVariables::VFE);
        const auto VRECT = static_cast<size_t>(Ac11cInternalVariables::VRECT);
        const auto EFD   = static_cast<size_t>(Ac11cInternalVariables::EFD);

        const auto IFD     = static_cast<size_t>(Ac11cExternalVariables::IFD);
        const auto IR      = static_cast<size_t>(Ac11cExternalVariables::IR);
        const auto II      = static_cast<size_t>(Ac11cExternalVariables::II);
        const auto VREF    = static_cast<size_t>(Ac11cExternalVariables::VREF);
        const auto VS      = static_cast<size_t>(Ac11cExternalVariables::VS);
        const auto VUEL    = static_cast<size_t>(Ac11cExternalVariables::VUEL);
        const auto VOEL    = static_cast<size_t>(Ac11cExternalVariables::VOEL);
        const auto VSCL    = static_cast<size_t>(Ac11cExternalVariables::VSCL);
        const auto VSCLUEL = static_cast<size_t>(Ac11cExternalVariables::VSCLUEL);
        const auto VSCLOEL = static_cast<size_t>(Ac11cExternalVariables::VSCLOEL);

        const ScalarT ve    = y[VE];
        const ScalarT vc    = y[VC];
        const ScalarT xb    = y[XB];
        const ScalarT xn    = y[XN];
        const ScalarT xbp   = y[XBP];
        const ScalarT xp    = y[XP];
        const ScalarT xu    = y[XU];
        const ScalarT xo    = y[XO];
        const ScalarT lim   = y[LIM];
        const ScalarT bst   = y[BST];
        const ScalarT vhc   = y[VHC];
        const ScalarT un    = y[UN];
        const ScalarT uu    = y[UU];
        const ScalarT uo    = y[UO];
        const ScalarT vr    = y[VR];
        const ScalarT vhv2  = y[VHV2];
        const ScalarT va    = y[VA];
        const ScalarT vb1   = y[VB1];
        const ScalarT vb2   = y[VB2];
        const ScalarT efe   = y[EFE];
        const ScalarT vfe   = y[VFE];
        const ScalarT vrect = y[VRECT];
        const ScalarT efd   = y[EFD];

        const ScalarT ve_dot  = yp[VE];
        const ScalarT vc_dot  = yp[VC];
        const ScalarT xb_dot  = yp[XB];
        const ScalarT xn_dot  = yp[XN];
        const ScalarT xbp_dot = yp[XBP];
        const ScalarT xp_dot  = yp[XP];
        const ScalarT xu_dot  = yp[XU];
        const ScalarT xo_dot  = yp[XO];
        const ScalarT lim_dot = yp[LIM];
        const ScalarT bst_dot = yp[BST];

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

        const ScalarT esum  = vref + uel1_ * vuel + oel1_ * voel + scl1_ * vscl - vc;
        const ScalarT vh1   = esum + uel2_ * vuel_on_ * (Math::max(esum, vuel) - esum);
        const ScalarT vhv1  = vhc - vc;
        const ScalarT vl1   = vhv1 + oel2_ * voel_on_ * (Math::min(vhv1, voel) - vhv1);
        const ScalarT vlv1  = vl1 + scl2_ * vscloel_on_ * (Math::min(vl1, vscloel) - vl1);
        const ScalarT uact  = uel2_ * vuel_on_ * Math::sigmoid(vuel - esum);
        const ScalarT oact  = oel2_ * voel_on_ * Math::sigmoid(vhv1 - voel);
        const ScalarT er    = vlv1 + (vos1_ + vos2_ * (ONE<RealT> - lim)) * vs;
        const ScalarT wr    = (ONE<RealT> + Kb_) * er - Kb_ * xb;
        const ScalarT usel  = un + uact * (uu - un);
        const ScalarT vh2   = vr + uel3_ * vuel_on_ * (Math::max(vr, vuel) - vr);
        const ScalarT vl2   = vhv2 + oel3_ * voel_on_ * (Math::min(vhv2, voel) - vhv2);
        const ScalarT vlv2  = vl2 + scl3_ * vscloel_on_ * (Math::min(vl2, vscloel) - vl2);
        const ScalarT uact3 = uel3_ * vuel_on_ * Math::sigmoid(vuel - vr);
        const ScalarT oact3 = oel3_ * voel_on_ * Math::sigmoid(vhv2 - voel);
        const ScalarT ep    = (vos2_ * lim + vos3_) * vs;
        const ScalarT wp    = (ONE<RealT> + Kb_) * ep - Kb_ * xbp;
        const ScalarT up    = Kpa_ * wp + xp;
        const ScalarT ver1  = gvr_ * vtr - gvi_ * vti - gir_ * ii - gii_ * ir + gdc_;
        const ScalarT vei1  = gvr_ * vti + gvi_ * vtr + gir_ * ir - gii_ * ii;
        const ScalarT ve1   = std::sqrt(ver1 * ver1 + vei1 * vei1);
        const ScalarT vi    = KBOOST_ + std::sqrt(KI2_ * KI2_ * (ir * ir + ii * ii) + vi_min_ * vi_min_);

        f[VE]    = -ve_dot + awfe(ve, vfe, (efe - vfe) / Te_, Vemin_, Vfemax_);
        f[VC]    = -vc_dot + (ec - vc) / Tr_;
        f[XB]    = -xb_dot + Kb_ / Tb_ * (er - xb);
        f[XN]    = -xn_dot + Math::antiwindup(un, Kpa_ / Tia_ * wr, VRmin_, VRmax_);
        f[XBP]   = -xbp_dot + Kb_ / Tb_ * (ep - xbp);
        f[XP]    = -xp_dot + Math::antiwindup(up, Kpa_ / Tia_ * wp, VRSmin_, VRSmax_);
        f[XU]    = -xu_dot + Math::antiwindup(uu, KPU_ / TIU_ * wr, VRmin_, VRmax_);
        f[XO]    = -xo_dot + Math::antiwindup(uo, KPO_ / TIO_ * er, VRmin_, VRmax_);
        f[LIM]   = -lim_dot + (ONE<RealT> - (ONE<RealT> - uact - uact3) * (ONE<RealT> - oact - oact3) - lim) / t_lim_;
        f[BST]   = -bst_dot + (boost_on_ * Math::sigmoid(VBOOST_ - ec) - bst) / t_lim_;
        f[VHC]   = -vhc + vc + vh1 + scl2_ * vscluel_on_ * (Math::max(vh1, vscluel) - vh1);
        f[UN]    = -un + Kpa_ * wr + xn;
        f[UU]    = -uu + KPU_ * wr + xu;
        f[UO]    = -uo + KPO_ * er + xo;
        f[VR]    = -vr + Math::clamp(usel + oact * (uo - usel), VRmin_, VRmax_);
        f[VHV2]  = -vhv2 + vh2 + scl3_ * vscluel_on_ * (Math::max(vh2, vscluel) - vh2);
        f[VA]    = -va + Math::clamp(vlv2 + Math::clamp(up, VRSmin_, VRSmax_), VaMin_, VaMax_);
        f[VB1]   = -vb1 + Math::min(ve1 * rectifier(KC1_ * vfe / ve1), VbMax1_);
        f[VB2]   = -vb2 + Math::min(vi * rectifier(KC2_ * vfe / vi), VbMax2_);
        f[EFE]   = -efe + va * vb1 + bst * vb2;
        f[VFE]   = -vfe + Ke_ * ve + SB_ * Math::qramp(ve - SA_) + Kd_ * ifd;
        f[VRECT] = -vrect + ve * rectifier(KC_ * ifd / ve);
        f[EFD]   = -efd + vrect;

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
      __attribute__((always_inline)) inline scalar_type Ac11c<scalar_type, index_type>::awfe(ScalarT ve, ScalarT vfe, ScalarT f, RealT vemin, RealT vfemax)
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
      __attribute__((always_inline)) inline scalar_type Ac11c<scalar_type, index_type>::rectifier(ScalarT in)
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
      typename Ac11c<scalar_type, index_type>::RealT Ac11c<scalar_type, index_type>::bisect(RealT a, RealT b, FuncT residual)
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
      typename Ac11c<scalar_type, index_type>::RealT Ac11c<scalar_type, index_type>::rectifierSource(RealT target, RealT drop) const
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
      typename Ac11c<scalar_type, index_type>::RealT Ac11c<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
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
      typename Ac11c<scalar_type, index_type>::RealT Ac11c<scalar_type, index_type>::inverseRamp(RealT value) const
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
      typename Ac11c<scalar_type, index_type>::RealT Ac11c<scalar_type, index_type>::inverseMax(RealT value, RealT other, RealT on) const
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
      typename Ac11c<scalar_type, index_type>::RealT Ac11c<scalar_type, index_type>::inverseMin(RealT value, RealT other, RealT on) const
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
      void Ac11c<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Ac11c");

        mva_    = reader.readReal(Params::mva).value_or(mva_);
        VOS_    = reader.readInteger(Params::VOS).value_or(VOS_);
        OEL_    = reader.readInteger(Params::OEL).value_or(OEL_);
        UEL_    = reader.readInteger(Params::UEL).value_or(UEL_);
        SCL_    = reader.readInteger(Params::SCL).value_or(SCL_);
        SW1_    = reader.readInteger(Params::SW1).value_or(SW1_);
        Tr_     = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Kpa_    = reader.readReal(Params::Kpa).value_or(Kpa_);
        Tia_    = reader.readNonNegative(Params::Tia).value_or(Tia_);
        KPU_    = reader.readReal(Params::KPU).value_or(KPU_);
        TIU_    = reader.readNonNegative(Params::TIU).value_or(TIU_);
        Kb_     = reader.readReal(Params::Kb).value_or(Kb_);
        Tb_     = reader.readNonNegative(Params::Tb).value_or(Tb_);
        KPO_    = reader.readReal(Params::KPO).value_or(KPO_);
        TIO_    = reader.readNonNegative(Params::TIO).value_or(TIO_);
        VRSmax_ = reader.readReal(Params::VRSmax).value_or(VRSmax_);
        VRSmin_ = reader.readReal(Params::VRSmin).value_or(VRSmin_);
        VRmax_  = reader.readReal(Params::VRmax).value_or(VRmax_);
        VRmin_  = reader.readReal(Params::VRmin).value_or(VRmin_);
        VaMax_  = reader.readReal(Params::VaMax).value_or(VaMax_);
        VaMin_  = reader.readReal(Params::VaMin).value_or(VaMin_);
        Te_     = reader.readNonNegative(Params::Te).value_or(Te_);
        KC_     = reader.readNonNegative(Params::KC).value_or(KC_);
        Kd_     = reader.readReal(Params::Kd).value_or(Kd_);
        Ke_     = reader.readReal(Params::Ke).value_or(Ke_);
        Vfemax_ = reader.readReal(Params::Vfemax).value_or(Vfemax_);
        Vemin_  = reader.readReal(Params::Vemin).value_or(Vemin_);
        E1_     = reader.readReal(Params::E1).value_or(E1_);
        SE1_    = reader.readReal(Params::SE1).value_or(SE1_);
        E2_     = reader.readReal(Params::E2).value_or(E2_);
        SE2_    = reader.readReal(Params::SE2).value_or(SE2_);
        KP_     = reader.readNonNegative(Params::KP).value_or(KP_);
        KI_     = reader.readNonNegative(Params::KI).value_or(KI_);
        XL_     = reader.readReal(Params::XL).value_or(XL_);
        ThetaP_ = reader.readReal(Params::ThetaP).value_or(ThetaP_);
        KC1_    = reader.readNonNegative(Params::KC1).value_or(KC1_);
        VbMax1_ = reader.readReal(Params::VbMax1).value_or(VbMax1_);
        KI2_    = reader.readNonNegative(Params::KI2).value_or(KI2_);
        KC2_    = reader.readNonNegative(Params::KC2).value_or(KC2_);
        VbMax2_ = reader.readReal(Params::VbMax2).value_or(VbMax2_);
        KBOOST_ = reader.readNonNegative(Params::KBOOST).value_or(KBOOST_);
        VBOOST_ = reader.readNonNegative(Params::VBOOST).value_or(VBOOST_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Ac11c<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[static_cast<size_t>(Ac11cInternalVariables::EFD)]; });
        monitor_->set(Variable::ve, [this]
                      { return y_.getData()[static_cast<size_t>(Ac11cInternalVariables::VE)]; });
        monitor_->set(Variable::efe, [this]
                      { return y_.getData()[static_cast<size_t>(Ac11cInternalVariables::EFE)]; });
        monitor_->set(Variable::vfe, [this]
                      { return y_.getData()[static_cast<size_t>(Ac11cInternalVariables::VFE)]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[static_cast<size_t>(Ac11cInternalVariables::VR)]; });
        monitor_->set(Variable::va, [this]
                      { return y_.getData()[static_cast<size_t>(Ac11cInternalVariables::VA)]; });
        monitor_->set(Variable::vb1, [this]
                      { return y_.getData()[static_cast<size_t>(Ac11cInternalVariables::VB1)]; });
        monitor_->set(Variable::vb2, [this]
                      { return y_.getData()[static_cast<size_t>(Ac11cInternalVariables::VB2)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Ac11c<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Ac11c: Tr, Tia, TIU, Tb, TIO, and Te below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Ac11c<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tr_ < TIME_CONSTANT_MINIMUM || Tia_ < TIME_CONSTANT_MINIMUM || TIU_ < TIME_CONSTANT_MINIMUM || Tb_ < TIME_CONSTANT_MINIMUM || TIO_ < TIME_CONSTANT_MINIMUM || Te_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tr_  = std::max(Tr_, TIME_CONSTANT_MINIMUM);
        Tia_ = std::max(Tia_, TIME_CONSTANT_MINIMUM);
        TIU_ = std::max(TIU_, TIME_CONSTANT_MINIMUM);
        Tb_  = std::max(Tb_, TIME_CONSTANT_MINIMUM);
        TIO_ = std::max(TIO_, TIME_CONSTANT_MINIMUM);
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
        if (VOS_ == static_cast<IdxT>(3))
        {
          vos3_ = ONE<RealT>;
        }
        if (SW1_ == static_cast<IdxT>(1))
        {
          src_on_ = ONE<RealT>;
        }
        const RealT theta = ThetaP_ * std::numbers::pi_v<RealT> / static_cast<RealT>(180.0);
        gvr_              = src_on_ * KP_ * std::cos(theta);
        gvi_              = src_on_ * KP_ * std::sin(theta);
        gir_              = src_on_ * KI_ + gvr_ * XL_;
        gii_              = gvi_ * XL_;
        gdc_              = KP_ - src_on_ * KP_;
        if (VBOOST_ > ZERO<RealT>)
        {
          boost_on_ = ONE<RealT>;
        }
        vi_min_ = static_cast<RealT>(0.001);
        t_lim_  = static_cast<RealT>(0.001);
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Ac11c<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Ac11c<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
