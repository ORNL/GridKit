/**
 * @file Ac10cImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the AC10C exciter model.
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
#include <GridKit/Model/PhasorDynamics/Exciter/AC10C/Ac10c.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/AC10C/Ac10cData.hpp>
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
       * @brief Construct a AC10C exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Ac10c<scalar_type, index_type>::Ac10c(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Ac10cInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Ac10c<scalar_type, index_type>::~Ac10c()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Ac10c<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Ac10c<scalar_type, index_type>::allocate()
      {
        const auto EFD = static_cast<size_t>(Ac10cInternalVariables::EFD);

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

        const auto signal_size = Utilities::enum_size<Ac10cExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Ac10cSignalOutputs::efd>())
        {
          port.link(&y[EFD], &(this->getVariableIndex(static_cast<IdxT>(EFD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the AC10C configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Ac10c<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Ac10c");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Kr_ > ZERO<RealT>, "Kr must be positive");
        checks.check(Kp_ > ZERO<RealT>, "Kp must be positive");
        checks.check(VbMax1_ > ZERO<RealT>, "VbMax1 must be positive");
        checks.check(VRmin_ < VRmax_, "VRmin must be less than VRmax");
        checks.check(VRSmin_ < VRSmax_, "VRSmin must be less than VRSmax");
        checks.check(OEL_ >= static_cast<IdxT>(0) && OEL_ <= static_cast<IdxT>(3), "OEL must be 0, 1, 2, or 3");
        checks.check(UEL_ >= static_cast<IdxT>(0) && UEL_ <= static_cast<IdxT>(3), "UEL must be 0, 1, 2, or 3");
        checks.check(SCL_ >= static_cast<IdxT>(0) && SCL_ <= static_cast<IdxT>(3), "SCL must be 0, 1, 2, or 3");
        checks.check(VOS_ >= static_cast<IdxT>(0) && VOS_ <= static_cast<IdxT>(3), "VOS must be 0, 1, 2, or 3");
        checks.check(SW1_ >= static_cast<IdxT>(1) && SW1_ <= static_cast<IdxT>(2), "SW1 must be 1 or 2");
        checks.check(SWEXC_ >= static_cast<IdxT>(1) && SWEXC_ <= static_cast<IdxT>(2), "SWEXC must be 1 or 2");
        checks.check((KC_ == ZERO<RealT> && Kd_ == ZERO<RealT>) || ports_.in.template get<Ac10cSignalInputs::ifd>().connected(), "ifd signal is required when KC or Kd is nonzero");
        checks.check((gir_ == ZERO<RealT> && gii_ == ZERO<RealT> && KI2_ == ZERO<RealT>) || (ports_.in.template get<Ac10cSignalInputs::ir>().connected() && ports_.in.template get<Ac10cSignalInputs::ii>().connected()), "ir and ii signals are required when a source depends on the terminal current");
        checks.check(!Spdmlt_ || ports_.in.template get<Ac10cSignalInputs::speed>().connected(), "speed signal is required when Spdmlt is enabled");

        const bool sb_disabled = SE1_ == ZERO<RealT> && SE2_ == ZERO<RealT>;
        const bool sb_ordered  = (E2_ > E1_ && SE2_ > SE1_) || (E2_ < E1_ && SE2_ < SE1_);
        checks.check(SE1_ >= ZERO<RealT> && SE2_ >= ZERO<RealT>, "SE1 and SE2 must be non-negative");
        checks.check(sb_disabled || (E1_ > ZERO<RealT> && E2_ > ZERO<RealT> && sb_ordered), "E1/E2 must be positive and ordered consistently with SE1/SE2");
        checks.check(ports_.out.template get<Ac10cSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        auto check_attached_signal = [&]<Ac10cSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Ac10cSignalInputs::speed>("speed");
        check_attached_signal.template operator()<Ac10cSignalInputs::ifd>("ifd");
        check_attached_signal.template operator()<Ac10cSignalInputs::ir>("ir");
        check_attached_signal.template operator()<Ac10cSignalInputs::ii>("ii");
        check_attached_signal.template operator()<Ac10cSignalInputs::vref>("vref");
        check_attached_signal.template operator()<Ac10cSignalInputs::vs>("vs");
        check_attached_signal.template operator()<Ac10cSignalInputs::vuel>("vuel");
        check_attached_signal.template operator()<Ac10cSignalInputs::voel>("voel");
        check_attached_signal.template operator()<Ac10cSignalInputs::vscl>("vscl");
        check_attached_signal.template operator()<Ac10cSignalInputs::vscluel>("vscluel");
        check_attached_signal.template operator()<Ac10cSignalInputs::vscloel>("vscloel");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Ac10c<scalar_type, index_type>::initialize()
      {
        const auto VE    = static_cast<size_t>(Ac10cInternalVariables::VE);
        const auto VC    = static_cast<size_t>(Ac10cInternalVariables::VC);
        const auto XN1   = static_cast<size_t>(Ac10cInternalVariables::XN1);
        const auto XN2   = static_cast<size_t>(Ac10cInternalVariables::XN2);
        const auto XP1   = static_cast<size_t>(Ac10cInternalVariables::XP1);
        const auto XP2   = static_cast<size_t>(Ac10cInternalVariables::XP2);
        const auto XU1   = static_cast<size_t>(Ac10cInternalVariables::XU1);
        const auto XU2   = static_cast<size_t>(Ac10cInternalVariables::XU2);
        const auto XO1   = static_cast<size_t>(Ac10cInternalVariables::XO1);
        const auto XO2   = static_cast<size_t>(Ac10cInternalVariables::XO2);
        const auto XEXC  = static_cast<size_t>(Ac10cInternalVariables::XEXC);
        const auto XFE   = static_cast<size_t>(Ac10cInternalVariables::XFE);
        const auto XCR   = static_cast<size_t>(Ac10cInternalVariables::XCR);
        const auto LIM   = static_cast<size_t>(Ac10cInternalVariables::LIM);
        const auto VHV1  = static_cast<size_t>(Ac10cInternalVariables::VHV1);
        const auto ER    = static_cast<size_t>(Ac10cInternalVariables::ER);
        const auto VN2   = static_cast<size_t>(Ac10cInternalVariables::VN2);
        const auto VU2   = static_cast<size_t>(Ac10cInternalVariables::VU2);
        const auto VO2   = static_cast<size_t>(Ac10cInternalVariables::VO2);
        const auto VR    = static_cast<size_t>(Ac10cInternalVariables::VR);
        const auto VHV2  = static_cast<size_t>(Ac10cInternalVariables::VHV2);
        const auto VR1   = static_cast<size_t>(Ac10cInternalVariables::VR1);
        const auto VCR   = static_cast<size_t>(Ac10cInternalVariables::VCR);
        const auto VR2   = static_cast<size_t>(Ac10cInternalVariables::VR2);
        const auto VB1   = static_cast<size_t>(Ac10cInternalVariables::VB1);
        const auto VB2   = static_cast<size_t>(Ac10cInternalVariables::VB2);
        const auto EFE   = static_cast<size_t>(Ac10cInternalVariables::EFE);
        const auto VFE   = static_cast<size_t>(Ac10cInternalVariables::VFE);
        const auto VRECT = static_cast<size_t>(Ac10cInternalVariables::VRECT);
        const auto EFD   = static_cast<size_t>(Ac10cInternalVariables::EFD);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Ac10c: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT efd = static_cast<RealT>(y[EFD]);
        const RealT vtr = static_cast<RealT>(Vr());
        const RealT vti = static_cast<RealT>(Vi());
        const RealT ec  = std::sqrt(vtr * vtr + vti * vti);

        if (auto port = ports_.in.template get<Ac10cSignalInputs::speed>())
        {
          omega_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Ac10cSignalInputs::ifd>())
        {
          ifd_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Ac10cSignalInputs::ir>())
        {
          ir_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Ac10cSignalInputs::ii>())
        {
          ii_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Ac10cSignalInputs::vs>())
        {
          vs_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Ac10cSignalInputs::vuel>())
        {
          vuel_set_ = static_cast<RealT>(port.readSignal());
          vuel_on_  = ONE<RealT>;
        }

        if (auto port = ports_.in.template get<Ac10cSignalInputs::voel>())
        {
          voel_set_ = static_cast<RealT>(port.readSignal());
          voel_on_  = ONE<RealT>;
        }

        if (auto port = ports_.in.template get<Ac10cSignalInputs::vscl>())
        {
          vscl_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Ac10cSignalInputs::vscluel>())
        {
          vscluel_set_ = static_cast<RealT>(port.readSignal());
          vscluel_on_  = ONE<RealT>;
        }

        if (auto port = ports_.in.template get<Ac10cSignalInputs::vscloel>())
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
          Log::error() << "Ac10c: initial values must be finite\n";
          return 1;
        }

        ret = ec > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Ac10c: initial bus voltage must be nonzero\n";
          return 1;
        }

        const RealT vrect = efd / (ONE<RealT> + spd_on_ * omega);

        ret = vrect > ZERO<RealT> && ifd >= ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Ac10c: initial field voltage must be positive and field current nonnegative\n";
          return 1;
        }

        const RealT ve  = rectifierSource(vrect, KC_ * ifd);
        const RealT vfe = Ke_ * ve + SB_ * Math::qramp(ve - SA_) + Kd_ * ifd;

        ret = ve >= Vemin_ && vfe <= Vfemax_;
        if (!ret)
        {
          Log::error() << "Ac10c: initial alternator voltage is outside the limits\n";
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
          Log::error() << "Ac10c: initial rectified source voltage must be positive\n";
          return 1;
        }

        const RealT vi  = std::sqrt(KI2_ * KI2_ * (ir * ir + ii * ii) + vi_min_ * vi_min_);
        const RealT vb2 = Math::min(vi * static_cast<RealT>(rectifier(static_cast<ScalarT>(KC2_ * vfe / vi))), VbMax2_);
        const RealT vr2 = (efe - vb2) / vb1;

        ret = vr2 > VRmin_ && vr2 < VRmax_;
        if (!ret)
        {
          Log::error() << "Ac10c: initial current control output is outside the limits\n";
          return 1;
        }

        const RealT xexc        = KEXC_ * (exc_on_ * efd + (ONE<RealT> - exc_on_) * vfe);
        const RealT xfe         = vfe;
        const RealT gate_output = inverseClamp(vr2, VRmin_, VRmax_);
        const RealT vlim        = VRmax_ + fl_on_ * (KLIM_ * (Vfelim_ - KVFE_ * xfe) - VRmax_);

        ret = ss_on_ == ZERO<RealT> || gate_output < vlim;
        if (!ret)
        {
          Log::error() << "Ac10c: exciter field-current limiter gate is active at initialization\n";
          return 1;
        }

        const RealT vcr = inverseMin(gate_output, vlim, ss_on_);

        ret = cr_on_ == ZERO<RealT> || (vcr > VRmin_ && vcr < VRmax_);
        if (!ret)
        {
          Log::error() << "Ac10c: initial current control output is outside the limits\n";
          return 1;
        }

        RealT reference = vcr;
        if (cr_on_ > ZERO<RealT>)
        {
          reference = xexc + inverseClamp(vcr, VRmin_, VRmax_) / KCR_;
        }

        ret = cr_on_ == ZERO<RealT> || (reference > VRmin_ && reference < VRmax_);
        if (!ret)
        {
          Log::error() << "Ac10c: initial current control reference is outside the limits\n";
          return 1;
        }

        if (cr_on_ > ZERO<RealT>)
        {
          reference = inverseClamp(reference, VRmin_, VRmax_);
        }
        const RealT vr1 = reference;
        const RealT xcr = KCR_ * (Math::clamp(vr1, VRmin_, VRmax_) - xexc);

        ret = vos2_ * std::abs(vs) < std::sqrt(std::numeric_limits<RealT>::epsilon());
        if (!ret)
        {
          Log::error() << "Ac10c: stabilizer signal must be zero at initialization when VOS is 2\n";
          return 1;
        }

        const RealT xp2      = Kr_ * vos3_ * vs;
        const RealT xp1      = Math::clamp(xp2, -lim_p_, lim_p_);
        const RealT vlv2     = vr1 - Math::clamp(xp1, VRSmin_, VRSmax_);
        const RealT sclo_on2 = scl3_ * vscloel_on_;
        const RealT oel_on2  = oel3_ * voel_on_;
        const RealT sclu_on2 = scl3_ * vscluel_on_;
        const RealT uel_on2  = uel3_ * vuel_on_;

        ret = sclo_on2 == ZERO<RealT> || vlv2 < vscloel;
        if (!ret)
        {
          Log::error() << "Ac10c: over-excitation limiter gate is active at initialization\n";
          return 1;
        }

        const RealT vl2 = inverseMin(vlv2, vscloel, sclo_on2);

        ret = oel_on2 == ZERO<RealT> || vl2 < voel;
        if (!ret)
        {
          Log::error() << "Ac10c: over-excitation limiter gate is active at initialization\n";
          return 1;
        }

        const RealT vhv2 = inverseMin(vl2, voel, oel_on2);

        ret = sclu_on2 == ZERO<RealT> || vhv2 > vscluel;
        if (!ret)
        {
          Log::error() << "Ac10c: under-excitation limiter gate is active at initialization\n";
          return 1;
        }

        const RealT vh2 = inverseMax(vhv2, vscluel, sclu_on2);

        ret = uel_on2 == ZERO<RealT> || vh2 > vuel;
        if (!ret)
        {
          Log::error() << "Ac10c: under-excitation limiter gate is active at initialization\n";
          return 1;
        }

        const RealT vr = inverseMax(vh2, vuel, uel_on2);

        ret = vr > VRmin_ && vr < VRmax_;
        if (!ret)
        {
          Log::error() << "Ac10c: initial regulator output is outside the limits\n";
          return 1;
        }

        const RealT xn1 = inverseClamp(vr, VRmin_, VRmax_);

        ret = std::abs(xn1) < lim_n_;
        if (!ret)
        {
          Log::error() << "Ac10c: initial lead-lag output is outside the limits\n";
          return 1;
        }

        const RealT er       = inverseClamp(xn1, -lim_n_, lim_n_);
        const RealT xn2      = er;
        const RealT xu2      = er;
        const RealT xo2      = er;
        const RealT vn2      = xn1;
        const RealT xu1      = Math::clamp(xu2, -lim_u_, lim_u_);
        const RealT vu2      = xu1;
        const RealT xo1      = Math::clamp(xo2, -lim_o_, lim_o_);
        const RealT vo2      = xo1;
        const RealT vlv1     = er - Kr_ * vos1_ * vs;
        const RealT sclo_on1 = scl2_ * vscloel_on_;
        const RealT oel_on1  = oel2_ * voel_on_;
        const RealT sclu_on1 = scl2_ * vscluel_on_;
        const RealT uel_on1  = uel2_ * vuel_on_;

        ret = sclo_on1 == ZERO<RealT> || vlv1 < Kr_ * vscloel;
        if (!ret)
        {
          Log::error() << "Ac10c: over-excitation limiter gate is active at initialization\n";
          return 1;
        }

        const RealT vl1 = inverseMin(vlv1, Kr_ * vscloel, sclo_on1);

        ret = oel_on1 == ZERO<RealT> || vl1 < Kr_ * voel;
        if (!ret)
        {
          Log::error() << "Ac10c: over-excitation limiter gate is active at initialization\n";
          return 1;
        }

        const RealT vhv1 = inverseMin(vl1, Kr_ * voel, oel_on1);

        ret = sclu_on1 == ZERO<RealT> || vhv1 > Kr_ * vscluel;
        if (!ret)
        {
          Log::error() << "Ac10c: under-excitation limiter gate is active at initialization\n";
          return 1;
        }

        const RealT vh1 = inverseMax(vhv1, Kr_ * vscluel, sclu_on1);

        ret = uel_on1 == ZERO<RealT> || vh1 > Kr_ * vuel;
        if (!ret)
        {
          Log::error() << "Ac10c: under-excitation limiter gate is active at initialization\n";
          return 1;
        }

        const RealT ek    = inverseMax(vh1, Kr_ * vuel, uel_on1);
        const RealT uact  = uel2_ * vuel_on_ * Math::sigmoid(Kr_ * vuel - ek);
        const RealT oact  = oel2_ * voel_on_ * Math::sigmoid(vhv1 - Kr_ * voel);
        const RealT uact3 = uel3_ * vuel_on_ * Math::sigmoid(vuel - vr);
        const RealT oact3 = oel3_ * voel_on_ * Math::sigmoid(vhv2 - voel);
        const RealT lim   = ONE<RealT> - (ONE<RealT> - uact - uact3) * (ONE<RealT> - oact - oact3);
        const RealT vc    = ec;

        y[VE]    = ve;
        y[VC]    = vc;
        y[XN1]   = xn1;
        y[XN2]   = xn2;
        y[XP1]   = xp1;
        y[XP2]   = xp2;
        y[XU1]   = xu1;
        y[XU2]   = xu2;
        y[XO1]   = xo1;
        y[XO2]   = xo2;
        y[XEXC]  = xexc;
        y[XFE]   = xfe;
        y[XCR]   = xcr;
        y[LIM]   = lim;
        y[VHV1]  = vhv1;
        y[ER]    = er;
        y[VN2]   = vn2;
        y[VU2]   = vu2;
        y[VO2]   = vo2;
        y[VR]    = vr;
        y[VHV2]  = vhv2;
        y[VR1]   = vr1;
        y[VCR]   = vcr;
        y[VR2]   = vr2;
        y[VB1]   = vb1;
        y[VB2]   = vb2;
        y[EFE]   = efe;
        y[VFE]   = vfe;
        y[VRECT] = vrect;

        vref_set_ = ek / Kr_ + vc - uel1_ * vuel - oel1_ * voel - scl1_ * vscl;
        if (auto port = ports_.in.template get<Ac10cSignalInputs::vref>())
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
      int Ac10c<scalar_type, index_type>::tagDifferentiable()
      {
        const auto VE   = static_cast<size_t>(Ac10cInternalVariables::VE);
        const auto VC   = static_cast<size_t>(Ac10cInternalVariables::VC);
        const auto XN1  = static_cast<size_t>(Ac10cInternalVariables::XN1);
        const auto XN2  = static_cast<size_t>(Ac10cInternalVariables::XN2);
        const auto XP1  = static_cast<size_t>(Ac10cInternalVariables::XP1);
        const auto XP2  = static_cast<size_t>(Ac10cInternalVariables::XP2);
        const auto XU1  = static_cast<size_t>(Ac10cInternalVariables::XU1);
        const auto XU2  = static_cast<size_t>(Ac10cInternalVariables::XU2);
        const auto XO1  = static_cast<size_t>(Ac10cInternalVariables::XO1);
        const auto XO2  = static_cast<size_t>(Ac10cInternalVariables::XO2);
        const auto XEXC = static_cast<size_t>(Ac10cInternalVariables::XEXC);
        const auto XFE  = static_cast<size_t>(Ac10cInternalVariables::XFE);
        const auto XCR  = static_cast<size_t>(Ac10cInternalVariables::XCR);
        const auto LIM  = static_cast<size_t>(Ac10cInternalVariables::LIM);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VE]   = true;
        tag_[VC]   = true;
        tag_[XN1]  = true;
        tag_[XN2]  = true;
        tag_[XP1]  = true;
        tag_[XP2]  = true;
        tag_[XU1]  = true;
        tag_[XU2]  = true;
        tag_[XO1]  = true;
        tag_[XO2]  = true;
        tag_[XEXC] = true;
        tag_[XFE]  = true;
        tag_[XCR]  = true;
        tag_[LIM]  = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Ac10c<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Ac10c<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA   = static_cast<size_t>(Ac10cExternalVariables::OMEGA);
        const auto IFD     = static_cast<size_t>(Ac10cExternalVariables::IFD);
        const auto IR      = static_cast<size_t>(Ac10cExternalVariables::IR);
        const auto II      = static_cast<size_t>(Ac10cExternalVariables::II);
        const auto VREF    = static_cast<size_t>(Ac10cExternalVariables::VREF);
        const auto VS      = static_cast<size_t>(Ac10cExternalVariables::VS);
        const auto VUEL    = static_cast<size_t>(Ac10cExternalVariables::VUEL);
        const auto VOEL    = static_cast<size_t>(Ac10cExternalVariables::VOEL);
        const auto VSCL    = static_cast<size_t>(Ac10cExternalVariables::VSCL);
        const auto VSCLUEL = static_cast<size_t>(Ac10cExternalVariables::VSCLUEL);
        const auto VSCLOEL = static_cast<size_t>(Ac10cExternalVariables::VSCLOEL);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Ac10cSignalInputs::speed>())
        {
          ws_indices_[OMEGA] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ac10cSignalInputs::ifd>())
        {
          ws_indices_[IFD] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ac10cSignalInputs::ir>())
        {
          ws_indices_[IR] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ac10cSignalInputs::ii>())
        {
          ws_indices_[II] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ac10cSignalInputs::vref>())
        {
          ws_indices_[VREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ac10cSignalInputs::vs>())
        {
          ws_indices_[VS] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ac10cSignalInputs::vuel>())
        {
          ws_indices_[VUEL] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ac10cSignalInputs::voel>())
        {
          ws_indices_[VOEL] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ac10cSignalInputs::vscl>())
        {
          ws_indices_[VSCL] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ac10cSignalInputs::vscluel>())
        {
          ws_indices_[VSCLUEL] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ac10cSignalInputs::vscloel>())
        {
          ws_indices_[VSCLOEL] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Ac10c<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA   = static_cast<size_t>(Ac10cExternalVariables::OMEGA);
        const auto IFD     = static_cast<size_t>(Ac10cExternalVariables::IFD);
        const auto IR      = static_cast<size_t>(Ac10cExternalVariables::IR);
        const auto II      = static_cast<size_t>(Ac10cExternalVariables::II);
        const auto VREF    = static_cast<size_t>(Ac10cExternalVariables::VREF);
        const auto VS      = static_cast<size_t>(Ac10cExternalVariables::VS);
        const auto VUEL    = static_cast<size_t>(Ac10cExternalVariables::VUEL);
        const auto VOEL    = static_cast<size_t>(Ac10cExternalVariables::VOEL);
        const auto VSCL    = static_cast<size_t>(Ac10cExternalVariables::VSCL);
        const auto VSCLUEL = static_cast<size_t>(Ac10cExternalVariables::VSCLUEL);
        const auto VSCLOEL = static_cast<size_t>(Ac10cExternalVariables::VSCLOEL);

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

        if (auto port = ports_.in.template get<Ac10cSignalInputs::speed>())
        {
          ws[OMEGA] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ac10cSignalInputs::ifd>())
        {
          ws[IFD] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ac10cSignalInputs::ir>())
        {
          ws[IR] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ac10cSignalInputs::ii>())
        {
          ws[II] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ac10cSignalInputs::vref>())
        {
          ws[VREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ac10cSignalInputs::vs>())
        {
          ws[VS] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ac10cSignalInputs::vuel>())
        {
          ws[VUEL] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ac10cSignalInputs::voel>())
        {
          ws[VOEL] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ac10cSignalInputs::vscl>())
        {
          ws[VSCL] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ac10cSignalInputs::vscluel>())
        {
          ws[VSCLUEL] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ac10cSignalInputs::vscloel>())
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
      const Model::VariableMonitorBase* Ac10c<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Ac10c<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto VE    = static_cast<size_t>(Ac10cInternalVariables::VE);
        const auto VC    = static_cast<size_t>(Ac10cInternalVariables::VC);
        const auto XN1   = static_cast<size_t>(Ac10cInternalVariables::XN1);
        const auto XN2   = static_cast<size_t>(Ac10cInternalVariables::XN2);
        const auto XP1   = static_cast<size_t>(Ac10cInternalVariables::XP1);
        const auto XP2   = static_cast<size_t>(Ac10cInternalVariables::XP2);
        const auto XU1   = static_cast<size_t>(Ac10cInternalVariables::XU1);
        const auto XU2   = static_cast<size_t>(Ac10cInternalVariables::XU2);
        const auto XO1   = static_cast<size_t>(Ac10cInternalVariables::XO1);
        const auto XO2   = static_cast<size_t>(Ac10cInternalVariables::XO2);
        const auto XEXC  = static_cast<size_t>(Ac10cInternalVariables::XEXC);
        const auto XFE   = static_cast<size_t>(Ac10cInternalVariables::XFE);
        const auto XCR   = static_cast<size_t>(Ac10cInternalVariables::XCR);
        const auto LIM   = static_cast<size_t>(Ac10cInternalVariables::LIM);
        const auto VHV1  = static_cast<size_t>(Ac10cInternalVariables::VHV1);
        const auto ER    = static_cast<size_t>(Ac10cInternalVariables::ER);
        const auto VN2   = static_cast<size_t>(Ac10cInternalVariables::VN2);
        const auto VU2   = static_cast<size_t>(Ac10cInternalVariables::VU2);
        const auto VO2   = static_cast<size_t>(Ac10cInternalVariables::VO2);
        const auto VR    = static_cast<size_t>(Ac10cInternalVariables::VR);
        const auto VHV2  = static_cast<size_t>(Ac10cInternalVariables::VHV2);
        const auto VR1   = static_cast<size_t>(Ac10cInternalVariables::VR1);
        const auto VCR   = static_cast<size_t>(Ac10cInternalVariables::VCR);
        const auto VR2   = static_cast<size_t>(Ac10cInternalVariables::VR2);
        const auto VB1   = static_cast<size_t>(Ac10cInternalVariables::VB1);
        const auto VB2   = static_cast<size_t>(Ac10cInternalVariables::VB2);
        const auto EFE   = static_cast<size_t>(Ac10cInternalVariables::EFE);
        const auto VFE   = static_cast<size_t>(Ac10cInternalVariables::VFE);
        const auto VRECT = static_cast<size_t>(Ac10cInternalVariables::VRECT);
        const auto EFD   = static_cast<size_t>(Ac10cInternalVariables::EFD);

        const auto OMEGA   = static_cast<size_t>(Ac10cExternalVariables::OMEGA);
        const auto IFD     = static_cast<size_t>(Ac10cExternalVariables::IFD);
        const auto IR      = static_cast<size_t>(Ac10cExternalVariables::IR);
        const auto II      = static_cast<size_t>(Ac10cExternalVariables::II);
        const auto VREF    = static_cast<size_t>(Ac10cExternalVariables::VREF);
        const auto VS      = static_cast<size_t>(Ac10cExternalVariables::VS);
        const auto VUEL    = static_cast<size_t>(Ac10cExternalVariables::VUEL);
        const auto VOEL    = static_cast<size_t>(Ac10cExternalVariables::VOEL);
        const auto VSCL    = static_cast<size_t>(Ac10cExternalVariables::VSCL);
        const auto VSCLUEL = static_cast<size_t>(Ac10cExternalVariables::VSCLUEL);
        const auto VSCLOEL = static_cast<size_t>(Ac10cExternalVariables::VSCLOEL);

        const ScalarT ve    = y[VE];
        const ScalarT vc    = y[VC];
        const ScalarT xn1   = y[XN1];
        const ScalarT xn2   = y[XN2];
        const ScalarT xp1   = y[XP1];
        const ScalarT xp2   = y[XP2];
        const ScalarT xu1   = y[XU1];
        const ScalarT xu2   = y[XU2];
        const ScalarT xo1   = y[XO1];
        const ScalarT xo2   = y[XO2];
        const ScalarT xexc  = y[XEXC];
        const ScalarT xfe   = y[XFE];
        const ScalarT xcr   = y[XCR];
        const ScalarT lim   = y[LIM];
        const ScalarT vhv1  = y[VHV1];
        const ScalarT er    = y[ER];
        const ScalarT vn2   = y[VN2];
        const ScalarT vu2   = y[VU2];
        const ScalarT vo2   = y[VO2];
        const ScalarT vr    = y[VR];
        const ScalarT vhv2  = y[VHV2];
        const ScalarT vr1   = y[VR1];
        const ScalarT vcr   = y[VCR];
        const ScalarT vr2   = y[VR2];
        const ScalarT vb1   = y[VB1];
        const ScalarT vb2   = y[VB2];
        const ScalarT efe   = y[EFE];
        const ScalarT vfe   = y[VFE];
        const ScalarT vrect = y[VRECT];
        const ScalarT efd   = y[EFD];

        const ScalarT ve_dot   = yp[VE];
        const ScalarT vc_dot   = yp[VC];
        const ScalarT xn1_dot  = yp[XN1];
        const ScalarT xn2_dot  = yp[XN2];
        const ScalarT xp1_dot  = yp[XP1];
        const ScalarT xp2_dot  = yp[XP2];
        const ScalarT xu1_dot  = yp[XU1];
        const ScalarT xu2_dot  = yp[XU2];
        const ScalarT xo1_dot  = yp[XO1];
        const ScalarT xo2_dot  = yp[XO2];
        const ScalarT xexc_dot = yp[XEXC];
        const ScalarT xfe_dot  = yp[XFE];
        const ScalarT xcr_dot  = yp[XCR];
        const ScalarT lim_dot  = yp[LIM];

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

        const ScalarT ek    = Kr_ * (vref + uel1_ * vuel + oel1_ * voel + scl1_ * vscl - vc);
        const ScalarT vh1   = ek + uel2_ * vuel_on_ * (Math::max(ek, Kr_ * vuel) - ek);
        const ScalarT vl1   = vhv1 + oel2_ * voel_on_ * (Math::min(vhv1, Kr_ * voel) - vhv1);
        const ScalarT vlv1  = vl1 + scl2_ * vscloel_on_ * (Math::min(vl1, Kr_ * vscloel) - vl1);
        const ScalarT uact  = uel2_ * vuel_on_ * Math::sigmoid(Kr_ * vuel - ek);
        const ScalarT oact  = oel2_ * voel_on_ * Math::sigmoid(vhv1 - Kr_ * voel);
        const ScalarT vn1   = Math::leadlag(vn2, xn1, TC1_, TB1_);
        const ScalarT vu1   = Math::leadlag(vu2, xu1, TUC1_, TUB1_);
        const ScalarT vo1   = Math::leadlag(vo2, xo1, TOC1_, TOB1_);
        const ScalarT vsel  = vn1 + uact * (vu1 - vn1);
        const ScalarT vh2   = vr + uel3_ * vuel_on_ * (Math::max(vr, vuel) - vr);
        const ScalarT vl2   = vhv2 + oel3_ * voel_on_ * (Math::min(vhv2, voel) - vhv2);
        const ScalarT vlv2  = vl2 + scl3_ * vscloel_on_ * (Math::min(vl2, vscloel) - vl2);
        const ScalarT uact3 = uel3_ * vuel_on_ * Math::sigmoid(vuel - vr);
        const ScalarT oact3 = oel3_ * voel_on_ * Math::sigmoid(vhv2 - voel);
        const ScalarT ep    = Kr_ * (vos2_ * lim + vos3_) * vs;
        const ScalarT vp2   = Math::clamp(Math::leadlag(ep, xp2, TC2_, TB2_), -lim_p_, lim_p_);
        const ScalarT vp1   = Math::leadlag(vp2, xp1, TC1_, TB1_);
        const ScalarT vlim  = VRmax_ + fl_on_ * (KLIM_ * (Vfelim_ - KVFE_ * xfe) - VRmax_);
        const ScalarT ec1   = KCR_ * (Math::clamp(vr1, VRmin_, VRmax_) - xexc);
        const ScalarT ver1  = gvr_ * vtr - gvi_ * vti - gir_ * ii - gii_ * ir + gdc_;
        const ScalarT vei1  = gvr_ * vti + gvi_ * vtr + gir_ * ir - gii_ * ii;
        const ScalarT ve1   = std::sqrt(ver1 * ver1 + vei1 * vei1);
        const ScalarT vi    = std::sqrt(KI2_ * KI2_ * (ir * ir + ii * ii) + vi_min_ * vi_min_);

        f[VE]    = -ve_dot + awfe(ve, vfe, (efe - vfe) / TE_, Vemin_, Vfemax_);
        f[VC]    = -vc_dot + (ec - vc) / Tr_;
        f[XN1]   = -xn1_dot + Math::antiwindup(xn1, (vn2 - xn1) / TB1_, VRmin_, VRmax_);
        f[XN2]   = -xn2_dot + Math::antiwindup(xn2, (er - xn2) / TB2_, -lim_n_, lim_n_);
        f[XP1]   = -xp1_dot + Math::antiwindup(xp1, (vp2 - xp1) / TB1_, VRSmin_, VRSmax_);
        f[XP2]   = -xp2_dot + Math::antiwindup(xp2, (ep - xp2) / TB2_, -lim_p_, lim_p_);
        f[XU1]   = -xu1_dot + Math::antiwindup(xu1, (vu2 - xu1) / TUB1_, VRmin_, VRmax_);
        f[XU2]   = -xu2_dot + Math::antiwindup(xu2, (er - xu2) / TUB2_, -lim_u_, lim_u_);
        f[XO1]   = -xo1_dot + Math::antiwindup(xo1, (vo2 - xo1) / TOB1_, VRmin_, VRmax_);
        f[XO2]   = -xo2_dot + Math::antiwindup(xo2, (er - xo2) / TOB2_, -lim_o_, lim_o_);
        f[XEXC]  = -xexc_dot + (KEXC_ * (exc_on_ * efd + (ONE<RealT> - exc_on_) * vfe) - xexc) / TEXC_;
        f[XFE]   = -xfe_dot + (vfe - xfe) / TEXC_;
        f[XCR]   = -xcr_dot + Math::antiwindup(xcr, (ec1 - xcr) / Tf2_, VRmin_, VRmax_);
        f[LIM]   = -lim_dot + (ONE<RealT> - (ONE<RealT> - uact - uact3) * (ONE<RealT> - oact - oact3) - lim) / t_lim_;
        f[VHV1]  = -vhv1 + vh1 + scl2_ * vscluel_on_ * (Math::max(vh1, Kr_ * vscluel) - vh1);
        f[ER]    = -er + vlv1 + Kr_ * (vos1_ + vos2_ * (ONE<RealT> - lim)) * vs;
        f[VN2]   = -vn2 + Math::clamp(Math::leadlag(er, xn2, TC2_, TB2_), -lim_n_, lim_n_);
        f[VU2]   = -vu2 + Math::clamp(Math::leadlag(er, xu2, TUC2_, TUB2_), -lim_u_, lim_u_);
        f[VO2]   = -vo2 + Math::clamp(Math::leadlag(er, xo2, TOC2_, TOB2_), -lim_o_, lim_o_);
        f[VR]    = -vr + Math::clamp(vsel + oact * (vo1 - vsel), VRmin_, VRmax_);
        f[VHV2]  = -vhv2 + vh2 + scl3_ * vscluel_on_ * (Math::max(vh2, vscluel) - vh2);
        f[VR1]   = -vr1 + vlv2 + Math::clamp(vp1, VRSmin_, VRSmax_);
        f[VCR]   = -vcr + vr1 + cr_on_ * (Math::clamp(Math::leadlag(ec1, xcr, Tf1_, Tf2_), VRmin_, VRmax_) - vr1);
        f[VR2]   = -vr2 + Math::clamp(vr1 + ss_on_ * (Math::min(vcr, vlim) - vr1), VRmin_, VRmax_);
        f[VB1]   = -vb1 + Math::min(ve1 * rectifier(KC1_ * vfe / ve1), VbMax1_);
        f[VB2]   = -vb2 + Math::min(vi * rectifier(KC2_ * vfe / vi), VbMax2_);
        f[EFE]   = -efe + vr2 * vb1 + vb2;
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
      __attribute__((always_inline)) inline scalar_type Ac10c<scalar_type, index_type>::awfe(ScalarT ve, ScalarT vfe, ScalarT f, RealT vemin, RealT vfemax)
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
      __attribute__((always_inline)) inline scalar_type Ac10c<scalar_type, index_type>::rectifier(ScalarT in)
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
      typename Ac10c<scalar_type, index_type>::RealT Ac10c<scalar_type, index_type>::bisect(RealT a, RealT b, FuncT residual)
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
      typename Ac10c<scalar_type, index_type>::RealT Ac10c<scalar_type, index_type>::rectifierSource(RealT target, RealT drop) const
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
      typename Ac10c<scalar_type, index_type>::RealT Ac10c<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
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
      typename Ac10c<scalar_type, index_type>::RealT Ac10c<scalar_type, index_type>::inverseRamp(RealT value) const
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
      typename Ac10c<scalar_type, index_type>::RealT Ac10c<scalar_type, index_type>::inverseMax(RealT value, RealT other, RealT on) const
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
      typename Ac10c<scalar_type, index_type>::RealT Ac10c<scalar_type, index_type>::inverseMin(RealT value, RealT other, RealT on) const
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
      void Ac10c<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Ac10c");

        mva_    = reader.readReal(Params::mva).value_or(mva_);
        OEL_    = reader.readInteger(Params::OEL).value_or(OEL_);
        UEL_    = reader.readInteger(Params::UEL).value_or(UEL_);
        VOS_    = reader.readInteger(Params::VOS).value_or(VOS_);
        SCL_    = reader.readInteger(Params::SCL).value_or(SCL_);
        Tr_     = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Kr_     = reader.readReal(Params::Kr).value_or(Kr_);
        TB1_    = reader.readNonNegative(Params::TB1).value_or(TB1_);
        TC1_    = reader.readNonNegative(Params::TC1).value_or(TC1_);
        TB2_    = reader.readNonNegative(Params::TB2).value_or(TB2_);
        TC2_    = reader.readNonNegative(Params::TC2).value_or(TC2_);
        TUB1_   = reader.readNonNegative(Params::TUB1).value_or(TUB1_);
        TUC1_   = reader.readNonNegative(Params::TUC1).value_or(TUC1_);
        TUB2_   = reader.readNonNegative(Params::TUB2).value_or(TUB2_);
        TUC2_   = reader.readNonNegative(Params::TUC2).value_or(TUC2_);
        TOB1_   = reader.readNonNegative(Params::TOB1).value_or(TOB1_);
        TOC1_   = reader.readNonNegative(Params::TOC1).value_or(TOC1_);
        TOB2_   = reader.readNonNegative(Params::TOB2).value_or(TOB2_);
        TOC2_   = reader.readNonNegative(Params::TOC2).value_or(TOC2_);
        VRmax_  = reader.readReal(Params::VRmax).value_or(VRmax_);
        VRmin_  = reader.readReal(Params::VRmin).value_or(VRmin_);
        VRSmax_ = reader.readReal(Params::VRSmax).value_or(VRSmax_);
        VRSmin_ = reader.readReal(Params::VRSmin).value_or(VRSmin_);
        TE_     = reader.readNonNegative(Params::TE).value_or(TE_);
        KC_     = reader.readNonNegative(Params::KC).value_or(KC_);
        Kd_     = reader.readReal(Params::Kd).value_or(Kd_);
        Ke_     = reader.readReal(Params::Ke).value_or(Ke_);
        Vfemax_ = reader.readReal(Params::Vfemax).value_or(Vfemax_);
        E1_     = reader.readReal(Params::E1).value_or(E1_);
        SE1_    = reader.readReal(Params::SE1).value_or(SE1_);
        E2_     = reader.readReal(Params::E2).value_or(E2_);
        SE2_    = reader.readReal(Params::SE2).value_or(SE2_);
        SW1_    = reader.readInteger(Params::SW1).value_or(SW1_);
        Kp_     = reader.readNonNegative(Params::Kp).value_or(Kp_);
        ThetaP_ = reader.readReal(Params::ThetaP).value_or(ThetaP_);
        KI_     = reader.readNonNegative(Params::KI).value_or(KI_);
        XL_     = reader.readReal(Params::XL).value_or(XL_);
        KC1_    = reader.readNonNegative(Params::KC1).value_or(KC1_);
        VbMax1_ = reader.readReal(Params::VbMax1).value_or(VbMax1_);
        KI2_    = reader.readNonNegative(Params::KI2).value_or(KI2_);
        KC2_    = reader.readNonNegative(Params::KC2).value_or(KC2_);
        VbMax2_ = reader.readReal(Params::VbMax2).value_or(VbMax2_);
        SWEXC_  = reader.readInteger(Params::SWEXC).value_or(SWEXC_);
        TEXC_   = reader.readNonNegative(Params::TEXC).value_or(TEXC_);
        KEXC_   = reader.readReal(Params::KEXC).value_or(KEXC_);
        KCR_    = reader.readNonNegative(Params::KCR).value_or(KCR_);
        Tf1_    = reader.readNonNegative(Params::Tf1).value_or(Tf1_);
        Tf2_    = reader.readNonNegative(Params::Tf2).value_or(Tf2_);
        KVFE_   = reader.readReal(Params::KVFE).value_or(KVFE_);
        KLIM_   = reader.readNonNegative(Params::KLIM).value_or(KLIM_);
        Vfelim_ = reader.readReal(Params::Vfelim).value_or(Vfelim_);
        Vemin_  = reader.readReal(Params::Vemin).value_or(Vemin_);
        Spdmlt_ = reader.readBool(Params::Spdmlt).value_or(Spdmlt_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Ac10c<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[static_cast<size_t>(Ac10cInternalVariables::EFD)]; });
        monitor_->set(Variable::ve, [this]
                      { return y_.getData()[static_cast<size_t>(Ac10cInternalVariables::VE)]; });
        monitor_->set(Variable::efe, [this]
                      { return y_.getData()[static_cast<size_t>(Ac10cInternalVariables::EFE)]; });
        monitor_->set(Variable::vfe, [this]
                      { return y_.getData()[static_cast<size_t>(Ac10cInternalVariables::VFE)]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[static_cast<size_t>(Ac10cInternalVariables::VR)]; });
        monitor_->set(Variable::vr1, [this]
                      { return y_.getData()[static_cast<size_t>(Ac10cInternalVariables::VR1)]; });
        monitor_->set(Variable::vr2, [this]
                      { return y_.getData()[static_cast<size_t>(Ac10cInternalVariables::VR2)]; });
        monitor_->set(Variable::vb1, [this]
                      { return y_.getData()[static_cast<size_t>(Ac10cInternalVariables::VB1)]; });
        monitor_->set(Variable::vb2, [this]
                      { return y_.getData()[static_cast<size_t>(Ac10cInternalVariables::VB2)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Ac10c<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Ac10c: Tr, TB1, TC1, TB2, TUB1, TUC1, TUB2, TOB1, TOC1, TOB2, TE, TEXC, and Tf2 below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Ac10c<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tr_ < TIME_CONSTANT_MINIMUM || TB1_ < TIME_CONSTANT_MINIMUM || TC1_ < TIME_CONSTANT_MINIMUM || TB2_ < TIME_CONSTANT_MINIMUM || TUB1_ < TIME_CONSTANT_MINIMUM || TUC1_ < TIME_CONSTANT_MINIMUM || TUB2_ < TIME_CONSTANT_MINIMUM || TOB1_ < TIME_CONSTANT_MINIMUM || TOC1_ < TIME_CONSTANT_MINIMUM || TOB2_ < TIME_CONSTANT_MINIMUM || TE_ < TIME_CONSTANT_MINIMUM || TEXC_ < TIME_CONSTANT_MINIMUM || Tf2_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tr_   = std::max(Tr_, TIME_CONSTANT_MINIMUM);
        TB1_  = std::max(TB1_, TIME_CONSTANT_MINIMUM);
        TC1_  = std::max(TC1_, TIME_CONSTANT_MINIMUM);
        TB2_  = std::max(TB2_, TIME_CONSTANT_MINIMUM);
        TUB1_ = std::max(TUB1_, TIME_CONSTANT_MINIMUM);
        TUC1_ = std::max(TUC1_, TIME_CONSTANT_MINIMUM);
        TUB2_ = std::max(TUB2_, TIME_CONSTANT_MINIMUM);
        TOB1_ = std::max(TOB1_, TIME_CONSTANT_MINIMUM);
        TOC1_ = std::max(TOC1_, TIME_CONSTANT_MINIMUM);
        TOB2_ = std::max(TOB2_, TIME_CONSTANT_MINIMUM);
        TE_   = std::max(TE_, TIME_CONSTANT_MINIMUM);
        TEXC_ = std::max(TEXC_, TIME_CONSTANT_MINIMUM);
        Tf2_  = std::max(Tf2_, TIME_CONSTANT_MINIMUM);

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
        gvr_              = src_on_ * Kp_ * std::cos(theta);
        gvi_              = src_on_ * Kp_ * std::sin(theta);
        gir_              = src_on_ * KI_ + gvr_ * XL_;
        gii_              = gvi_ * XL_;
        gdc_              = Kp_ - src_on_ * Kp_;
        lim_n_            = (VRmax_ - VRmin_) * TB1_ / TC1_;
        lim_u_            = (VRmax_ - VRmin_) * TUB1_ / TUC1_;
        lim_o_            = (VRmax_ - VRmin_) * TOB1_ / TOC1_;
        lim_p_            = (VRSmax_ - VRSmin_) * TB1_ / TC1_;
        if (SWEXC_ == static_cast<IdxT>(1))
        {
          exc_on_ = ONE<RealT>;
        }
        if (KCR_ > ZERO<RealT>)
        {
          cr_on_ = ONE<RealT>;
        }
        if (KLIM_ > ZERO<RealT>)
        {
          fl_on_ = ONE<RealT>;
        }
        if (KCR_ + KLIM_ > ZERO<RealT>)
        {
          ss_on_ = ONE<RealT>;
        }
        vi_min_ = static_cast<RealT>(0.001);
        t_lim_  = static_cast<RealT>(0.001);
        if (Spdmlt_)
        {
          spd_on_ = ONE<RealT>;
        }
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Ac10c<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Ac10c<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
