/**
 * @file Ac9cImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the AC9C exciter model.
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
#include <GridKit/Model/PhasorDynamics/Exciter/AC9C/Ac9c.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/AC9C/Ac9cData.hpp>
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
       * @brief Construct a AC9C exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Ac9c<scalar_type, index_type>::Ac9c(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Ac9cInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Ac9c<scalar_type, index_type>::~Ac9c()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Ac9c<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Ac9c<scalar_type, index_type>::allocate()
      {
        const auto EFD = static_cast<size_t>(Ac9cInternalVariables::EFD);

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

        const auto signal_size = Utilities::enum_size<Ac9cExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Ac9cSignalOutputs::efd>())
        {
          port.link(&y[EFD], &(this->getVariableIndex(static_cast<IdxT>(EFD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the AC9C configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Ac9c<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Ac9c");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Kpr_ != ZERO<RealT> || Kir_ != ZERO<RealT>, "Kpr and Kir must not both be zero");
        checks.check(KPA_ != ZERO<RealT> || KIA_ != ZERO<RealT>, "KPA and KIA must not both be zero");
        checks.check(Ka_ > ZERO<RealT>, "Ka must be positive");
        checks.check(KP_ > ZERO<RealT>, "KP must be positive");
        checks.check(VbMax1_ > ZERO<RealT>, "VbMax1 must be positive");
        checks.check(Vpidmin_ < Vpidmax_, "Vpidmin must be less than Vpidmax");
        checks.check(VaMin_ < VaMax_, "VaMin must be less than VaMax");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(VFWmin_ < VFWmax_, "VFWmin must be less than VFWmax");
        checks.check(Vlim2_ < Vlim1_, "Vlim2 must be less than Vlim1");
        checks.check(OEL_ >= static_cast<IdxT>(0) && OEL_ <= static_cast<IdxT>(2), "OEL must be 0, 1, or 2");
        checks.check(UEL_ >= static_cast<IdxT>(0) && UEL_ <= static_cast<IdxT>(2), "UEL must be 0, 1, or 2");
        checks.check(SCL_ >= static_cast<IdxT>(0) && SCL_ <= static_cast<IdxT>(2), "SCL must be 0, 1, or 2");
        checks.check(SW1_ >= static_cast<IdxT>(1) && SW1_ <= static_cast<IdxT>(2), "SW1 must be 1 or 2");
        checks.check((KC_ == ZERO<RealT> && Kd_ == ZERO<RealT>) || ports_.in.template get<Ac9cSignalInputs::ifd>().connected(), "ifd signal is required when KC or Kd is nonzero");
        checks.check((gir_ == ZERO<RealT> && gii_ == ZERO<RealT> && KI2_ == ZERO<RealT>) || (ports_.in.template get<Ac9cSignalInputs::ir>().connected() && ports_.in.template get<Ac9cSignalInputs::ii>().connected()), "ir and ii signals are required when a source depends on the terminal current");
        checks.check(!Spdmlt_ || ports_.in.template get<Ac9cSignalInputs::speed>().connected(), "speed signal is required when Spdmlt is enabled");

        const bool sb_disabled = SE1_ == ZERO<RealT> && SE2_ == ZERO<RealT>;
        const bool sb_ordered  = (E2_ > E1_ && SE2_ > SE1_) || (E2_ < E1_ && SE2_ < SE1_);
        checks.check(SE1_ >= ZERO<RealT> && SE2_ >= ZERO<RealT>, "SE1 and SE2 must be non-negative");
        checks.check(sb_disabled || (E1_ > ZERO<RealT> && E2_ > ZERO<RealT> && sb_ordered), "E1/E2 must be positive and ordered consistently with SE1/SE2");
        checks.check(ports_.out.template get<Ac9cSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        auto check_attached_signal = [&]<Ac9cSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Ac9cSignalInputs::speed>("speed");
        check_attached_signal.template operator()<Ac9cSignalInputs::ifd>("ifd");
        check_attached_signal.template operator()<Ac9cSignalInputs::ir>("ir");
        check_attached_signal.template operator()<Ac9cSignalInputs::ii>("ii");
        check_attached_signal.template operator()<Ac9cSignalInputs::vref>("vref");
        check_attached_signal.template operator()<Ac9cSignalInputs::vs>("vs");
        check_attached_signal.template operator()<Ac9cSignalInputs::vuel>("vuel");
        check_attached_signal.template operator()<Ac9cSignalInputs::voel>("voel");
        check_attached_signal.template operator()<Ac9cSignalInputs::vscl>("vscl");
        check_attached_signal.template operator()<Ac9cSignalInputs::vscluel>("vscluel");
        check_attached_signal.template operator()<Ac9cSignalInputs::vscloel>("vscloel");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Ac9c<scalar_type, index_type>::initialize()
      {
        const auto VE    = static_cast<size_t>(Ac9cInternalVariables::VE);
        const auto VC    = static_cast<size_t>(Ac9cInternalVariables::VC);
        const auto XD    = static_cast<size_t>(Ac9cInternalVariables::XD);
        const auto XR    = static_cast<size_t>(Ac9cInternalVariables::XR);
        const auto VR    = static_cast<size_t>(Ac9cInternalVariables::VR);
        const auto XA    = static_cast<size_t>(Ac9cInternalVariables::XA);
        const auto VF    = static_cast<size_t>(Ac9cInternalVariables::VF);
        const auto VPID  = static_cast<size_t>(Ac9cInternalVariables::VPID);
        const auto VAVR  = static_cast<size_t>(Ac9cInternalVariables::VAVR);
        const auto VB1   = static_cast<size_t>(Ac9cInternalVariables::VB1);
        const auto VB2   = static_cast<size_t>(Ac9cInternalVariables::VB2);
        const auto EFE   = static_cast<size_t>(Ac9cInternalVariables::EFE);
        const auto VFE   = static_cast<size_t>(Ac9cInternalVariables::VFE);
        const auto VRECT = static_cast<size_t>(Ac9cInternalVariables::VRECT);
        const auto EFD   = static_cast<size_t>(Ac9cInternalVariables::EFD);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Ac9c: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT efd = static_cast<RealT>(y[EFD]);
        const RealT vtr = static_cast<RealT>(Vr());
        const RealT vti = static_cast<RealT>(Vi());
        const RealT ec  = std::sqrt(vtr * vtr + vti * vti);

        if (auto port = ports_.in.template get<Ac9cSignalInputs::speed>())
        {
          omega_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Ac9cSignalInputs::ifd>())
        {
          ifd_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Ac9cSignalInputs::ir>())
        {
          ir_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Ac9cSignalInputs::ii>())
        {
          ii_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Ac9cSignalInputs::vs>())
        {
          vs_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Ac9cSignalInputs::vuel>())
        {
          vuel_set_ = static_cast<RealT>(port.readSignal());
          vuel_on_  = ONE<RealT>;
        }

        if (auto port = ports_.in.template get<Ac9cSignalInputs::voel>())
        {
          voel_set_ = static_cast<RealT>(port.readSignal());
          voel_on_  = ONE<RealT>;
        }

        if (auto port = ports_.in.template get<Ac9cSignalInputs::vscl>())
        {
          vscl_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Ac9cSignalInputs::vscluel>())
        {
          vscluel_set_ = static_cast<RealT>(port.readSignal());
          vscluel_on_  = ONE<RealT>;
        }

        if (auto port = ports_.in.template get<Ac9cSignalInputs::vscloel>())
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
          Log::error() << "Ac9c: initial values must be finite\n";
          return 1;
        }

        ret = ec > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Ac9c: initial bus voltage must be nonzero\n";
          return 1;
        }

        const RealT vrect = efd / (ONE<RealT> + spd_on_ * omega);

        ret = vrect > ZERO<RealT> && ifd >= ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Ac9c: initial field voltage must be positive and field current nonnegative\n";
          return 1;
        }

        const RealT ve  = rectifierSource(vrect, KC_ * ifd);
        const RealT vfe = Ke_ * ve + SB_ * Math::qramp(ve - SA_) + Kd_ * ifd;

        ret = ve >= Vemin_ && vfe <= Vfemax_;
        if (!ret)
        {
          Log::error() << "Ac9c: initial alternator voltage is outside the limits\n";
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
          Log::error() << "Ac9c: initial rectified source voltage must be positive\n";
          return 1;
        }

        const RealT vi          = std::sqrt(KI2_ * KI2_ * (ir * ir + ii * ii) + vi_min_ * vi_min_);
        const RealT vb2         = Math::min(vi * static_cast<RealT>(rectifier(static_cast<ScalarT>(KC2_ * vfe / vi))), VbMax2_);
        const RealT vstage      = efe - vb2;
        const RealT vfw         = Math::clamp(KFW_ * vfe, VFWmin_, VFWmax_);
        RealT       stage_input = vstage / (Ka_ * vb1);
        if (SCT_ == static_cast<IdxT>(0))
        {
          stage_input = chopperInput(vstage, Ka_ * vb1, vfw, VaMax_);
        }
        const RealT vavr = stage_input;
        const RealT vr   = Ka_ * vavr;

        ret = std::abs(sct_on_ * vr * vb1 + (ONE<RealT> - sct_on_) * (Math::above(vavr, Vlim1_) * vr * vb1 - Math::below(vavr, Vlim2_) * vfw) - vstage) < std::sqrt(std::numeric_limits<RealT>::epsilon());
        if (!ret)
        {
          Log::error() << "Ac9c: initial exciter field voltage is outside the range of the power stage\n";
          return 1;
        }

        ret = vr >= Vrmin_ && vr <= Vrmax_ && vavr > VaMin_ && vavr < VaMax_;
        if (!ret)
        {
          Log::error() << "Ac9c: initial amplifier output is outside the limits\n";
          return 1;
        }

        const RealT ua  = inverseClamp(vavr, VaMin_, VaMax_);
        RealT       vlv = ZERO<RealT>;
        if (KIA_ == ZERO<RealT>)
        {
          vlv = ua / KPA_;
        }
        const RealT xa      = ua - KPA_ * vlv;
        const RealT sclo_on = scl2_ * vscloel_on_;
        const RealT oel_on  = oel2_ * voel_on_;
        const RealT sclu_on = scl2_ * vscluel_on_;
        const RealT uel_on  = uel2_ * vuel_on_;

        ret = sclo_on == ZERO<RealT> || vlv < vscloel;
        if (!ret)
        {
          Log::error() << "Ac9c: over-excitation limiter gate is active at initialization\n";
          return 1;
        }

        const RealT vl = inverseMin(vlv, vscloel, sclo_on);

        ret = oel_on == ZERO<RealT> || vl < voel;
        if (!ret)
        {
          Log::error() << "Ac9c: over-excitation limiter gate is active at initialization\n";
          return 1;
        }

        const RealT vhv = inverseMin(vl, voel, oel_on);

        ret = sclu_on == ZERO<RealT> || vhv > vscluel;
        if (!ret)
        {
          Log::error() << "Ac9c: under-excitation limiter gate is active at initialization\n";
          return 1;
        }

        const RealT vh = inverseMax(vhv, vscluel, sclu_on);

        ret = uel_on == ZERO<RealT> || vh > vuel;
        if (!ret)
        {
          Log::error() << "Ac9c: under-excitation limiter gate is active at initialization\n";
          return 1;
        }

        const RealT eif  = inverseMax(vh, vuel, uel_on);
        const RealT vf   = KF_ * vfe;
        const RealT vpid = eif + vf;

        ret = vpid > Vpidmin_ && vpid < Vpidmax_;
        if (!ret)
        {
          Log::error() << "Ac9c: initial PID regulator output is outside the limits\n";
          return 1;
        }

        const RealT upid  = inverseClamp(vpid, Vpidmin_, Vpidmax_);
        RealT       error = ZERO<RealT>;
        if (Kir_ == ZERO<RealT>)
        {
          error = upid / Kpr_;
        }
        const RealT ev = error;
        const RealT xr = upid - Kpr_ * ev;
        const RealT xd = ev;
        const RealT vc = ec;

        y[VE]    = ve;
        y[VC]    = vc;
        y[XD]    = xd;
        y[XR]    = xr;
        y[VR]    = vr;
        y[XA]    = xa;
        y[VF]    = vf;
        y[VPID]  = vpid;
        y[VAVR]  = vavr;
        y[VB1]   = vb1;
        y[VB2]   = vb2;
        y[EFE]   = efe;
        y[VFE]   = vfe;
        y[VRECT] = vrect;

        vref_set_ = ev + vc - vs - uel1_ * vuel - oel1_ * voel - scl1_ * vscl;
        if (auto port = ports_.in.template get<Ac9cSignalInputs::vref>())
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
      int Ac9c<scalar_type, index_type>::tagDifferentiable()
      {
        const auto VE = static_cast<size_t>(Ac9cInternalVariables::VE);
        const auto VC = static_cast<size_t>(Ac9cInternalVariables::VC);
        const auto XD = static_cast<size_t>(Ac9cInternalVariables::XD);
        const auto XR = static_cast<size_t>(Ac9cInternalVariables::XR);
        const auto VR = static_cast<size_t>(Ac9cInternalVariables::VR);
        const auto XA = static_cast<size_t>(Ac9cInternalVariables::XA);
        const auto VF = static_cast<size_t>(Ac9cInternalVariables::VF);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VE] = true;
        tag_[VC] = true;
        tag_[XD] = true;
        tag_[XR] = true;
        tag_[VR] = true;
        tag_[XA] = true;
        tag_[VF] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Ac9c<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Ac9c<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA   = static_cast<size_t>(Ac9cExternalVariables::OMEGA);
        const auto IFD     = static_cast<size_t>(Ac9cExternalVariables::IFD);
        const auto IR      = static_cast<size_t>(Ac9cExternalVariables::IR);
        const auto II      = static_cast<size_t>(Ac9cExternalVariables::II);
        const auto VREF    = static_cast<size_t>(Ac9cExternalVariables::VREF);
        const auto VS      = static_cast<size_t>(Ac9cExternalVariables::VS);
        const auto VUEL    = static_cast<size_t>(Ac9cExternalVariables::VUEL);
        const auto VOEL    = static_cast<size_t>(Ac9cExternalVariables::VOEL);
        const auto VSCL    = static_cast<size_t>(Ac9cExternalVariables::VSCL);
        const auto VSCLUEL = static_cast<size_t>(Ac9cExternalVariables::VSCLUEL);
        const auto VSCLOEL = static_cast<size_t>(Ac9cExternalVariables::VSCLOEL);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Ac9cSignalInputs::speed>())
        {
          ws_indices_[OMEGA] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ac9cSignalInputs::ifd>())
        {
          ws_indices_[IFD] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ac9cSignalInputs::ir>())
        {
          ws_indices_[IR] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ac9cSignalInputs::ii>())
        {
          ws_indices_[II] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ac9cSignalInputs::vref>())
        {
          ws_indices_[VREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ac9cSignalInputs::vs>())
        {
          ws_indices_[VS] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ac9cSignalInputs::vuel>())
        {
          ws_indices_[VUEL] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ac9cSignalInputs::voel>())
        {
          ws_indices_[VOEL] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ac9cSignalInputs::vscl>())
        {
          ws_indices_[VSCL] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ac9cSignalInputs::vscluel>())
        {
          ws_indices_[VSCLUEL] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ac9cSignalInputs::vscloel>())
        {
          ws_indices_[VSCLOEL] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Ac9c<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA   = static_cast<size_t>(Ac9cExternalVariables::OMEGA);
        const auto IFD     = static_cast<size_t>(Ac9cExternalVariables::IFD);
        const auto IR      = static_cast<size_t>(Ac9cExternalVariables::IR);
        const auto II      = static_cast<size_t>(Ac9cExternalVariables::II);
        const auto VREF    = static_cast<size_t>(Ac9cExternalVariables::VREF);
        const auto VS      = static_cast<size_t>(Ac9cExternalVariables::VS);
        const auto VUEL    = static_cast<size_t>(Ac9cExternalVariables::VUEL);
        const auto VOEL    = static_cast<size_t>(Ac9cExternalVariables::VOEL);
        const auto VSCL    = static_cast<size_t>(Ac9cExternalVariables::VSCL);
        const auto VSCLUEL = static_cast<size_t>(Ac9cExternalVariables::VSCLUEL);
        const auto VSCLOEL = static_cast<size_t>(Ac9cExternalVariables::VSCLOEL);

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

        if (auto port = ports_.in.template get<Ac9cSignalInputs::speed>())
        {
          ws[OMEGA] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ac9cSignalInputs::ifd>())
        {
          ws[IFD] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ac9cSignalInputs::ir>())
        {
          ws[IR] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ac9cSignalInputs::ii>())
        {
          ws[II] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ac9cSignalInputs::vref>())
        {
          ws[VREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ac9cSignalInputs::vs>())
        {
          ws[VS] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ac9cSignalInputs::vuel>())
        {
          ws[VUEL] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ac9cSignalInputs::voel>())
        {
          ws[VOEL] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ac9cSignalInputs::vscl>())
        {
          ws[VSCL] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ac9cSignalInputs::vscluel>())
        {
          ws[VSCLUEL] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ac9cSignalInputs::vscloel>())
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
      const Model::VariableMonitorBase* Ac9c<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Ac9c<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto VE    = static_cast<size_t>(Ac9cInternalVariables::VE);
        const auto VC    = static_cast<size_t>(Ac9cInternalVariables::VC);
        const auto XD    = static_cast<size_t>(Ac9cInternalVariables::XD);
        const auto XR    = static_cast<size_t>(Ac9cInternalVariables::XR);
        const auto VR    = static_cast<size_t>(Ac9cInternalVariables::VR);
        const auto XA    = static_cast<size_t>(Ac9cInternalVariables::XA);
        const auto VF    = static_cast<size_t>(Ac9cInternalVariables::VF);
        const auto VPID  = static_cast<size_t>(Ac9cInternalVariables::VPID);
        const auto VAVR  = static_cast<size_t>(Ac9cInternalVariables::VAVR);
        const auto VB1   = static_cast<size_t>(Ac9cInternalVariables::VB1);
        const auto VB2   = static_cast<size_t>(Ac9cInternalVariables::VB2);
        const auto EFE   = static_cast<size_t>(Ac9cInternalVariables::EFE);
        const auto VFE   = static_cast<size_t>(Ac9cInternalVariables::VFE);
        const auto VRECT = static_cast<size_t>(Ac9cInternalVariables::VRECT);
        const auto EFD   = static_cast<size_t>(Ac9cInternalVariables::EFD);

        const auto OMEGA   = static_cast<size_t>(Ac9cExternalVariables::OMEGA);
        const auto IFD     = static_cast<size_t>(Ac9cExternalVariables::IFD);
        const auto IR      = static_cast<size_t>(Ac9cExternalVariables::IR);
        const auto II      = static_cast<size_t>(Ac9cExternalVariables::II);
        const auto VREF    = static_cast<size_t>(Ac9cExternalVariables::VREF);
        const auto VS      = static_cast<size_t>(Ac9cExternalVariables::VS);
        const auto VUEL    = static_cast<size_t>(Ac9cExternalVariables::VUEL);
        const auto VOEL    = static_cast<size_t>(Ac9cExternalVariables::VOEL);
        const auto VSCL    = static_cast<size_t>(Ac9cExternalVariables::VSCL);
        const auto VSCLUEL = static_cast<size_t>(Ac9cExternalVariables::VSCLUEL);
        const auto VSCLOEL = static_cast<size_t>(Ac9cExternalVariables::VSCLOEL);

        const ScalarT ve    = y[VE];
        const ScalarT vc    = y[VC];
        const ScalarT xd    = y[XD];
        const ScalarT xr    = y[XR];
        const ScalarT vr    = y[VR];
        const ScalarT xa    = y[XA];
        const ScalarT vf    = y[VF];
        const ScalarT vpid  = y[VPID];
        const ScalarT vavr  = y[VAVR];
        const ScalarT vb1   = y[VB1];
        const ScalarT vb2   = y[VB2];
        const ScalarT efe   = y[EFE];
        const ScalarT vfe   = y[VFE];
        const ScalarT vrect = y[VRECT];
        const ScalarT efd   = y[EFD];

        const ScalarT ve_dot = yp[VE];
        const ScalarT vc_dot = yp[VC];
        const ScalarT xd_dot = yp[XD];
        const ScalarT xr_dot = yp[XR];
        const ScalarT vr_dot = yp[VR];
        const ScalarT xa_dot = yp[XA];
        const ScalarT vf_dot = yp[VF];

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

        const ScalarT ev     = vref + vs + uel1_ * vuel + oel1_ * voel + scl1_ * vscl - vc;
        const ScalarT upid   = Kpr_ * ev + xr + Kdr_ / Tdr_ * (ev - xd);
        const ScalarT eif    = vpid - vf;
        const ScalarT vh     = eif + uel2_ * vuel_on_ * (Math::max(eif, vuel) - eif);
        const ScalarT vhv    = vh + scl2_ * vscluel_on_ * (Math::max(vh, vscluel) - vh);
        const ScalarT vl     = vhv + oel2_ * voel_on_ * (Math::min(vhv, voel) - vhv);
        const ScalarT vlv    = vl + scl2_ * vscloel_on_ * (Math::min(vl, vscloel) - vl);
        const ScalarT ua     = KPA_ * vlv + xa;
        const ScalarT ver1   = gvr_ * vtr - gvi_ * vti - gir_ * ii - gii_ * ir + gdc_;
        const ScalarT vei1   = gvr_ * vti + gvi_ * vtr + gir_ * ir - gii_ * ii;
        const ScalarT ve1    = std::sqrt(ver1 * ver1 + vei1 * vei1);
        const ScalarT vi     = std::sqrt(KI2_ * KI2_ * (ir * ir + ii * ii) + vi_min_ * vi_min_);
        const ScalarT vct    = vr * vb1;
        const ScalarT vfw    = Math::clamp(KFW_ * vfe, VFWmin_, VFWmax_);
        const ScalarT vstage = sct_on_ * vct + (ONE<RealT> - sct_on_) * (Math::above(vavr, Vlim1_) * vct - Math::below(vavr, Vlim2_) * vfw);

        f[VE]    = -ve_dot + awfe(ve, vfe, (efe - vfe) / Te_, Vemin_, Vfemax_);
        f[VC]    = -vc_dot + (ec - vc) / Tr_;
        f[XD]    = -xd_dot + (ev - xd) / Tdr_;
        f[XR]    = -xr_dot + Math::antiwindup(upid, Kir_ * ev, Vpidmin_, Vpidmax_);
        f[VR]    = -vr_dot + Math::antiwindup(vr, (Ka_ * vavr - vr) / Ta_, Vrmin_, Vrmax_);
        f[XA]    = -xa_dot + Math::antiwindup(ua, KIA_ * vlv, VaMin_, VaMax_);
        f[VF]    = -vf_dot + (KF_ * vfe - vf) / Tf_;
        f[VPID]  = -vpid + Math::clamp(upid, Vpidmin_, Vpidmax_);
        f[VAVR]  = -vavr + Math::clamp(ua, VaMin_, VaMax_);
        f[VB1]   = -vb1 + Math::min(ve1 * rectifier(KC1_ * vfe / ve1), VbMax1_);
        f[VB2]   = -vb2 + Math::min(vi * rectifier(KC2_ * vfe / vi), VbMax2_);
        f[EFE]   = -efe + vstage + vb2;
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
      __attribute__((always_inline)) inline scalar_type Ac9c<scalar_type, index_type>::awfe(ScalarT ve, ScalarT vfe, ScalarT f, RealT vemin, RealT vfemax)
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
      __attribute__((always_inline)) inline scalar_type Ac9c<scalar_type, index_type>::rectifier(ScalarT in)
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
      typename Ac9c<scalar_type, index_type>::RealT Ac9c<scalar_type, index_type>::bisect(RealT a, RealT b, FuncT residual)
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
      typename Ac9c<scalar_type, index_type>::RealT Ac9c<scalar_type, index_type>::rectifierSource(RealT target, RealT drop) const
      {
        const RealT upper = std::max(static_cast<RealT>(3.0) * target, static_cast<RealT>(1.5) * drop);
        return bisect(std::max(target, drop), upper, [target, drop](RealT v)
                      { return v * static_cast<RealT>(rectifier(static_cast<ScalarT>(drop / v))) - target; });
      }

      /**
       * @brief Invert the chopper stage for its regulator signal above @c Vlim1
       *
       * @param[in] value Power stage output.
       * @param[in] gain Output for a unit regulator signal.
       * @param[in] vfw Freewheeling voltage.
       * @param[in] upper Upper limit of the regulator signal.
       * @return Regulator signal, or a value at the end of the interval without a solution.
       */
      template <typename scalar_type, typename index_type>
      typename Ac9c<scalar_type, index_type>::RealT Ac9c<scalar_type, index_type>::chopperInput(RealT value, RealT gain, RealT vfw, RealT upper) const
      {
        RealT lower = std::max(Vlim1_, ZERO<RealT>);
        for (int i = 0; i < std::numeric_limits<RealT>::digits; ++i)
        {
          const RealT middle = static_cast<RealT>(0.5) * (lower + upper);
          if (Math::above(middle, Vlim1_) * gain * middle - Math::below(middle, Vlim2_) * vfw < value)
          {
            lower = middle;
          }
          else
          {
            upper = middle;
          }
        }
        return static_cast<RealT>(0.5) * (lower + upper);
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
      typename Ac9c<scalar_type, index_type>::RealT Ac9c<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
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
      typename Ac9c<scalar_type, index_type>::RealT Ac9c<scalar_type, index_type>::inverseRamp(RealT value) const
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
      typename Ac9c<scalar_type, index_type>::RealT Ac9c<scalar_type, index_type>::inverseMax(RealT value, RealT other, RealT on) const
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
      typename Ac9c<scalar_type, index_type>::RealT Ac9c<scalar_type, index_type>::inverseMin(RealT value, RealT other, RealT on) const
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
      void Ac9c<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Ac9c");

        mva_     = reader.readReal(Params::mva).value_or(mva_);
        OEL_     = reader.readInteger(Params::OEL).value_or(OEL_);
        UEL_     = reader.readInteger(Params::UEL).value_or(UEL_);
        SCL_     = reader.readInteger(Params::SCL).value_or(SCL_);
        SW1_     = reader.readInteger(Params::SW1).value_or(SW1_);
        Tr_      = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Kpr_     = reader.readReal(Params::Kpr).value_or(Kpr_);
        Kir_     = reader.readReal(Params::Kir).value_or(Kir_);
        Kdr_     = reader.readReal(Params::Kdr).value_or(Kdr_);
        Tdr_     = reader.readNonNegative(Params::Tdr).value_or(Tdr_);
        Vpidmax_ = reader.readReal(Params::Vpidmax).value_or(Vpidmax_);
        Vpidmin_ = reader.readReal(Params::Vpidmin).value_or(Vpidmin_);
        KPA_     = reader.readReal(Params::KPA).value_or(KPA_);
        KIA_     = reader.readReal(Params::KIA).value_or(KIA_);
        VaMax_   = reader.readReal(Params::VaMax).value_or(VaMax_);
        VaMin_   = reader.readReal(Params::VaMin).value_or(VaMin_);
        Ka_      = reader.readReal(Params::Ka).value_or(Ka_);
        Ta_      = reader.readNonNegative(Params::Ta).value_or(Ta_);
        Vrmax_   = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_   = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        KF_      = reader.readReal(Params::KF).value_or(KF_);
        Tf_      = reader.readNonNegative(Params::Tf).value_or(Tf_);
        KFW_     = reader.readReal(Params::KFW).value_or(KFW_);
        VFWmax_  = reader.readReal(Params::VFWmax).value_or(VFWmax_);
        VFWmin_  = reader.readReal(Params::VFWmin).value_or(VFWmin_);
        SCT_     = reader.readInteger(Params::SCT).value_or(SCT_);
        KC_      = reader.readNonNegative(Params::KC).value_or(KC_);
        Kd_      = reader.readReal(Params::Kd).value_or(Kd_);
        Ke_      = reader.readReal(Params::Ke).value_or(Ke_);
        Te_      = reader.readNonNegative(Params::Te).value_or(Te_);
        Vfemax_  = reader.readReal(Params::Vfemax).value_or(Vfemax_);
        Vemin_   = reader.readReal(Params::Vemin).value_or(Vemin_);
        E1_      = reader.readReal(Params::E1).value_or(E1_);
        SE1_     = reader.readReal(Params::SE1).value_or(SE1_);
        E2_      = reader.readReal(Params::E2).value_or(E2_);
        SE2_     = reader.readReal(Params::SE2).value_or(SE2_);
        KP_      = reader.readNonNegative(Params::KP).value_or(KP_);
        KI1_     = reader.readNonNegative(Params::KI1).value_or(KI1_);
        KI2_     = reader.readNonNegative(Params::KI2).value_or(KI2_);
        KC1_     = reader.readNonNegative(Params::KC1).value_or(KC1_);
        KC2_     = reader.readNonNegative(Params::KC2).value_or(KC2_);
        XL_      = reader.readReal(Params::XL).value_or(XL_);
        ThetaP_  = reader.readReal(Params::ThetaP).value_or(ThetaP_);
        VbMax1_  = reader.readReal(Params::VbMax1).value_or(VbMax1_);
        VbMax2_  = reader.readReal(Params::VbMax2).value_or(VbMax2_);
        Vlim1_   = reader.readReal(Params::Vlim1).value_or(Vlim1_);
        Vlim2_   = reader.readReal(Params::Vlim2).value_or(Vlim2_);
        Spdmlt_  = reader.readBool(Params::Spdmlt).value_or(Spdmlt_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Ac9c<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[static_cast<size_t>(Ac9cInternalVariables::EFD)]; });
        monitor_->set(Variable::ve, [this]
                      { return y_.getData()[static_cast<size_t>(Ac9cInternalVariables::VE)]; });
        monitor_->set(Variable::efe, [this]
                      { return y_.getData()[static_cast<size_t>(Ac9cInternalVariables::EFE)]; });
        monitor_->set(Variable::vfe, [this]
                      { return y_.getData()[static_cast<size_t>(Ac9cInternalVariables::VFE)]; });
        monitor_->set(Variable::vpid, [this]
                      { return y_.getData()[static_cast<size_t>(Ac9cInternalVariables::VPID)]; });
        monitor_->set(Variable::vavr, [this]
                      { return y_.getData()[static_cast<size_t>(Ac9cInternalVariables::VAVR)]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[static_cast<size_t>(Ac9cInternalVariables::VR)]; });
        monitor_->set(Variable::vb1, [this]
                      { return y_.getData()[static_cast<size_t>(Ac9cInternalVariables::VB1)]; });
        monitor_->set(Variable::vb2, [this]
                      { return y_.getData()[static_cast<size_t>(Ac9cInternalVariables::VB2)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Ac9c<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Ac9c: Tr, Tdr, Ta, Tf, and Te below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Ac9c<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tr_ < TIME_CONSTANT_MINIMUM || Tdr_ < TIME_CONSTANT_MINIMUM || Ta_ < TIME_CONSTANT_MINIMUM || Tf_ < TIME_CONSTANT_MINIMUM || Te_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tr_  = std::max(Tr_, TIME_CONSTANT_MINIMUM);
        Tdr_ = std::max(Tdr_, TIME_CONSTANT_MINIMUM);
        Ta_  = std::max(Ta_, TIME_CONSTANT_MINIMUM);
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
        if (OEL_ == static_cast<IdxT>(1))
        {
          oel1_ = ONE<RealT>;
        }
        if (OEL_ == static_cast<IdxT>(2))
        {
          oel2_ = ONE<RealT>;
        }
        if (SCL_ == static_cast<IdxT>(1))
        {
          scl1_ = ONE<RealT>;
        }
        if (SCL_ == static_cast<IdxT>(2))
        {
          scl2_ = ONE<RealT>;
        }
        if (SW1_ == static_cast<IdxT>(1))
        {
          src_on_ = ONE<RealT>;
        }
        const RealT theta = ThetaP_ * std::numbers::pi_v<RealT> / static_cast<RealT>(180.0);
        gvr_              = src_on_ * KP_ * std::cos(theta);
        gvi_              = src_on_ * KP_ * std::sin(theta);
        gir_              = src_on_ * KI1_ + gvr_ * XL_;
        gii_              = gvi_ * XL_;
        gdc_              = KP_ - src_on_ * KP_;
        if (SCT_ != static_cast<IdxT>(0))
        {
          sct_on_ = ONE<RealT>;
        }
        vi_min_ = static_cast<RealT>(0.001);
        if (Spdmlt_)
        {
          spd_on_ = ONE<RealT>;
        }
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Ac9c<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Ac9c<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
