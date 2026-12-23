/**
 * @file Ex2000Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the EX2000 exciter model.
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
#include <GridKit/Model/PhasorDynamics/Exciter/EX2000/Ex2000.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EX2000/Ex2000Data.hpp>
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
       * @brief Construct a EX2000 exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Ex2000<scalar_type, index_type>::Ex2000(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Ex2000InternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Ex2000<scalar_type, index_type>::~Ex2000()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Ex2000<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Ex2000<scalar_type, index_type>::allocate()
      {
        const auto EFD = static_cast<size_t>(Ex2000InternalVariables::EFD);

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

        const auto signal_size = Utilities::enum_size<Ex2000ExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Ex2000SignalOutputs::efd>())
        {
          port.link(&y[EFD], &(this->getVariableIndex(static_cast<IdxT>(EFD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the EX2000 configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Ex2000<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Ex2000");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(!FCL_, "the field-current limiter is not modeled; FCL must be false");
        checks.check(Kpr_ != ZERO<RealT> || Kir_ != ZERO<RealT>, "Kpr and Kir must not both be zero");
        checks.check(Kpa_ != ZERO<RealT> || Kia_ != ZERO<RealT>, "Kpa and Kia must not both be zero");
        checks.check(Kp_ > ZERO<RealT>, "Kp must be positive");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(VaMin_ < VaMax_, "VaMin must be less than VaMax");
        checks.check((Kc_ == ZERO<RealT> && Kd_ == ZERO<RealT>) || ports_.in.template get<Ex2000SignalInputs::ifd>().connected(), "ifd signal is required when Kc or Kd is nonzero");
        checks.check(Krcc_ == ZERO<RealT> || (ports_.in.template get<Ex2000SignalInputs::ir>().connected() && ports_.in.template get<Ex2000SignalInputs::ii>().connected()), "ir and ii signals are required when Krcc is nonzero");
        checks.check(!MinGate2_ || ports_.in.template get<Ex2000SignalInputs::freq>().connected(), "freq signal is required when MinGate2 is enabled");

        const bool sb_disabled = SE1_ == ZERO<RealT> && SE2_ == ZERO<RealT>;
        const bool sb_ordered  = (E2_ > E1_ && SE2_ > SE1_) || (E2_ < E1_ && SE2_ < SE1_);
        checks.check(SE1_ >= ZERO<RealT> && SE2_ >= ZERO<RealT>, "SE1 and SE2 must be non-negative");
        checks.check(sb_disabled || (E1_ > ZERO<RealT> && E2_ > ZERO<RealT> && sb_ordered), "E1/E2 must be positive and ordered consistently with SE1/SE2");
        checks.check(ports_.out.template get<Ex2000SignalOutputs::efd>().connected(), "efd output signal must be assigned");

        auto check_attached_signal = [&]<Ex2000SignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Ex2000SignalInputs::ifd>("ifd");
        check_attached_signal.template operator()<Ex2000SignalInputs::ir>("ir");
        check_attached_signal.template operator()<Ex2000SignalInputs::ii>("ii");
        check_attached_signal.template operator()<Ex2000SignalInputs::freq>("freq");
        check_attached_signal.template operator()<Ex2000SignalInputs::vref>("vref");
        check_attached_signal.template operator()<Ex2000SignalInputs::vs>("vs");
        check_attached_signal.template operator()<Ex2000SignalInputs::vuel>("vuel");
        check_attached_signal.template operator()<Ex2000SignalInputs::voel>("voel");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Ex2000<scalar_type, index_type>::initialize()
      {
        const auto VE   = static_cast<size_t>(Ex2000InternalVariables::VE);
        const auto VC   = static_cast<size_t>(Ex2000InternalVariables::VC);
        const auto XA   = static_cast<size_t>(Ex2000InternalVariables::XA);
        const auto XR   = static_cast<size_t>(Ex2000InternalVariables::XR);
        const auto IQ   = static_cast<size_t>(Ex2000InternalVariables::IQ);
        const auto VSUM = static_cast<size_t>(Ex2000InternalVariables::VSUM);
        const auto VRL  = static_cast<size_t>(Ex2000InternalVariables::VRL);
        const auto EV   = static_cast<size_t>(Ex2000InternalVariables::EV);
        const auto VPI  = static_cast<size_t>(Ex2000InternalVariables::VPI);
        const auto EA   = static_cast<size_t>(Ex2000InternalVariables::EA);
        const auto VA   = static_cast<size_t>(Ex2000InternalVariables::VA);
        const auto VR   = static_cast<size_t>(Ex2000InternalVariables::VR);
        const auto VFE  = static_cast<size_t>(Ex2000InternalVariables::VFE);
        const auto EFD  = static_cast<size_t>(Ex2000InternalVariables::EFD);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Ex2000: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT efd = static_cast<RealT>(y[EFD]);
        const RealT vtr = static_cast<RealT>(Vr());
        const RealT vti = static_cast<RealT>(Vi());
        const RealT ec  = std::sqrt(vtr * vtr + vti * vti);

        if (auto port = ports_.in.template get<Ex2000SignalInputs::ifd>())
        {
          ifd_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Ex2000SignalInputs::ir>())
        {
          ir_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Ex2000SignalInputs::ii>())
        {
          ii_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Ex2000SignalInputs::freq>())
        {
          freq_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Ex2000SignalInputs::vs>())
        {
          vs_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Ex2000SignalInputs::vuel>())
        {
          vuel_set_ = static_cast<RealT>(port.readSignal());
          vuel_on_  = ONE<RealT>;
        }

        if (auto port = ports_.in.template get<Ex2000SignalInputs::voel>())
        {
          voel_set_ = static_cast<RealT>(port.readSignal());
          voel_on_  = ONE<RealT>;
        }

        const RealT ifd  = static_cast<RealT>(ifd_set_);
        const RealT ir   = this->toComponentBase(static_cast<RealT>(ir_set_));
        const RealT ii   = this->toComponentBase(static_cast<RealT>(ii_set_));
        const RealT freq = static_cast<RealT>(freq_set_);
        const RealT vs   = static_cast<RealT>(vs_set_);
        const RealT vuel = static_cast<RealT>(vuel_set_);
        const RealT voel = static_cast<RealT>(voel_set_);

        ret = std::isfinite(efd) && std::isfinite(ec) && std::isfinite(ifd) && std::isfinite(ir) && std::isfinite(ii) && std::isfinite(freq) && std::isfinite(vs) && std::isfinite(vuel) && std::isfinite(voel);
        if (!ret)
        {
          Log::error() << "Ex2000: initial values must be finite\n";
          return 1;
        }

        ret = ec > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Ex2000: initial bus voltage must be nonzero\n";
          return 1;
        }

        ret = efd > ZERO<RealT> && ifd >= ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Ex2000: initial field voltage must be positive and field current nonnegative\n";
          return 1;
        }

        const RealT ve  = rectifierSource(efd, Kc_ * ifd);
        const RealT vfe = Ke_ * ve + SB_ * Math::qramp(ve - SA_) + Kd_ * ifd;

        ret = ve >= Vemin_ && vfe <= Vfemax_;
        if (!ret)
        {
          Log::error() << "Ex2000: initial alternator voltage is outside the limits\n";
          return 1;
        }

        const RealT vr = vfe;

        ret = vr > -Kl_ * vfe;
        if (!ret)
        {
          Log::error() << "Ex2000: initial exciter field voltage is outside the limits\n";
          return 1;
        }

        const RealT va = inverseMax(vr, -Kl_ * vfe, ONE<RealT>) / (Kp_ * ec);

        ret = va > VaMin_ && va < VaMax_;
        if (!ret)
        {
          Log::error() << "Ex2000: initial amplifier output is outside the limits\n";
          return 1;
        }

        const RealT ua              = inverseClamp(va, VaMin_, VaMax_);
        RealT       amplifier_error = ZERO<RealT>;
        if (Kia_ == ZERO<RealT>)
        {
          amplifier_error = ua / Kpa_;
        }
        const RealT ea  = amplifier_error;
        const RealT xa  = ua - Kpa_ * ea;
        const RealT vpi = ea + KF1_ * efd + KF2_ * vfe;

        ret = vpi > Vrmin_ && vpi < Vrmax_;
        if (!ret)
        {
          Log::error() << "Ex2000: initial voltage-regulator output is outside the limits\n";
          return 1;
        }

        const RealT upi           = inverseClamp(vpi, Vrmin_, Vrmax_);
        RealT       voltage_error = ZERO<RealT>;
        if (Kir_ == ZERO<RealT>)
        {
          voltage_error = upi / Kpr_;
        }
        const RealT ev  = voltage_error;
        const RealT xr  = upi - Kpr_ * ev;
        const RealT vc  = ec;
        const RealT vrl = ev + vc - voel_on_ * voel;

        ret = vrl < Reflimp_;
        if (!ret)
        {
          Log::error() << "Ex2000: initial voltage reference is above its limit\n";
          return 1;
        }

        const RealT vg = inverseMin(vrl, Reflimp_, ONE<RealT>);

        ret = vhz_on_ == ZERO<RealT> || vg < Kvhz_ * freq;
        if (!ret)
        {
          Log::error() << "Ex2000: volts-per-hertz gate is active at initialization\n";
          return 1;
        }

        const RealT vsum = inverseMin(vg, Kvhz_ * freq, vhz_on_);
        const RealT iq   = (vti * ir - vtr * ii) / ec;

        y[VE]   = ve;
        y[VC]   = vc;
        y[XA]   = xa;
        y[XR]   = xr;
        y[IQ]   = iq;
        y[VSUM] = vsum;
        y[VRL]  = vrl;
        y[EV]   = ev;
        y[VPI]  = vpi;
        y[EA]   = ea;
        y[VA]   = va;
        y[VR]   = vr;
        y[VFE]  = vfe;

        vref_set_ = vsum - vs - vuel_on_ * vuel + Krcc_ * iq;
        if (auto port = ports_.in.template get<Ex2000SignalInputs::vref>())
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
      int Ex2000<scalar_type, index_type>::tagDifferentiable()
      {
        const auto VE = static_cast<size_t>(Ex2000InternalVariables::VE);
        const auto VC = static_cast<size_t>(Ex2000InternalVariables::VC);
        const auto XA = static_cast<size_t>(Ex2000InternalVariables::XA);
        const auto XR = static_cast<size_t>(Ex2000InternalVariables::XR);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VE] = true;
        tag_[VC] = true;
        tag_[XA] = true;
        tag_[XR] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Ex2000<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Ex2000<scalar_type, index_type>::setSignalIndices()
      {
        const auto IFD  = static_cast<size_t>(Ex2000ExternalVariables::IFD);
        const auto IR   = static_cast<size_t>(Ex2000ExternalVariables::IR);
        const auto II   = static_cast<size_t>(Ex2000ExternalVariables::II);
        const auto FREQ = static_cast<size_t>(Ex2000ExternalVariables::FREQ);
        const auto VREF = static_cast<size_t>(Ex2000ExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Ex2000ExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(Ex2000ExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(Ex2000ExternalVariables::VOEL);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Ex2000SignalInputs::ifd>())
        {
          ws_indices_[IFD] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ex2000SignalInputs::ir>())
        {
          ws_indices_[IR] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ex2000SignalInputs::ii>())
        {
          ws_indices_[II] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ex2000SignalInputs::freq>())
        {
          ws_indices_[FREQ] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ex2000SignalInputs::vref>())
        {
          ws_indices_[VREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ex2000SignalInputs::vs>())
        {
          ws_indices_[VS] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ex2000SignalInputs::vuel>())
        {
          ws_indices_[VUEL] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ex2000SignalInputs::voel>())
        {
          ws_indices_[VOEL] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Ex2000<scalar_type, index_type>::evaluateResidual()
      {
        const auto IFD  = static_cast<size_t>(Ex2000ExternalVariables::IFD);
        const auto IR   = static_cast<size_t>(Ex2000ExternalVariables::IR);
        const auto II   = static_cast<size_t>(Ex2000ExternalVariables::II);
        const auto FREQ = static_cast<size_t>(Ex2000ExternalVariables::FREQ);
        const auto VREF = static_cast<size_t>(Ex2000ExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Ex2000ExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(Ex2000ExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(Ex2000ExternalVariables::VOEL);

        auto* ws = ws_.getData();

        ws[IFD]  = ifd_set_;
        ws[IR]   = ir_set_;
        ws[II]   = ii_set_;
        ws[FREQ] = freq_set_;
        ws[VREF] = vref_set_;
        ws[VS]   = vs_set_;
        ws[VUEL] = vuel_set_;
        ws[VOEL] = voel_set_;

        if (auto port = ports_.in.template get<Ex2000SignalInputs::ifd>())
        {
          ws[IFD] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ex2000SignalInputs::ir>())
        {
          ws[IR] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ex2000SignalInputs::ii>())
        {
          ws[II] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ex2000SignalInputs::freq>())
        {
          ws[FREQ] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ex2000SignalInputs::vref>())
        {
          ws[VREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ex2000SignalInputs::vs>())
        {
          ws[VS] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ex2000SignalInputs::vuel>())
        {
          ws[VUEL] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ex2000SignalInputs::voel>())
        {
          ws[VOEL] = port.readSignal();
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
      const Model::VariableMonitorBase* Ex2000<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Ex2000<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto VE   = static_cast<size_t>(Ex2000InternalVariables::VE);
        const auto VC   = static_cast<size_t>(Ex2000InternalVariables::VC);
        const auto XA   = static_cast<size_t>(Ex2000InternalVariables::XA);
        const auto XR   = static_cast<size_t>(Ex2000InternalVariables::XR);
        const auto IQ   = static_cast<size_t>(Ex2000InternalVariables::IQ);
        const auto VSUM = static_cast<size_t>(Ex2000InternalVariables::VSUM);
        const auto VRL  = static_cast<size_t>(Ex2000InternalVariables::VRL);
        const auto EV   = static_cast<size_t>(Ex2000InternalVariables::EV);
        const auto VPI  = static_cast<size_t>(Ex2000InternalVariables::VPI);
        const auto EA   = static_cast<size_t>(Ex2000InternalVariables::EA);
        const auto VA   = static_cast<size_t>(Ex2000InternalVariables::VA);
        const auto VR   = static_cast<size_t>(Ex2000InternalVariables::VR);
        const auto VFE  = static_cast<size_t>(Ex2000InternalVariables::VFE);
        const auto EFD  = static_cast<size_t>(Ex2000InternalVariables::EFD);

        const auto IFD  = static_cast<size_t>(Ex2000ExternalVariables::IFD);
        const auto IR   = static_cast<size_t>(Ex2000ExternalVariables::IR);
        const auto II   = static_cast<size_t>(Ex2000ExternalVariables::II);
        const auto FREQ = static_cast<size_t>(Ex2000ExternalVariables::FREQ);
        const auto VREF = static_cast<size_t>(Ex2000ExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Ex2000ExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(Ex2000ExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(Ex2000ExternalVariables::VOEL);

        const ScalarT ve   = y[VE];
        const ScalarT vc   = y[VC];
        const ScalarT xa   = y[XA];
        const ScalarT xr   = y[XR];
        const ScalarT iq   = y[IQ];
        const ScalarT vsum = y[VSUM];
        const ScalarT vrl  = y[VRL];
        const ScalarT ev   = y[EV];
        const ScalarT vpi  = y[VPI];
        const ScalarT ea   = y[EA];
        const ScalarT va   = y[VA];
        const ScalarT vr   = y[VR];
        const ScalarT vfe  = y[VFE];
        const ScalarT efd  = y[EFD];

        const ScalarT ve_dot = yp[VE];
        const ScalarT vc_dot = yp[VC];
        const ScalarT xa_dot = yp[XA];
        const ScalarT xr_dot = yp[XR];

        const ScalarT ifd  = ws[IFD];
        const ScalarT ir   = this->toComponentBase(ws[IR]);
        const ScalarT ii   = this->toComponentBase(ws[II]);
        const ScalarT freq = ws[FREQ];
        const ScalarT vref = ws[VREF];
        const ScalarT vs   = ws[VS];
        const ScalarT vuel = ws[VUEL];
        const ScalarT voel = ws[VOEL];

        const ScalarT ec  = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);
        const ScalarT vtr = wb[0];
        const ScalarT vti = wb[1];

        const ScalarT vg  = vsum + vhz_on_ * (Math::min(vsum, Kvhz_ * freq) - vsum);
        const ScalarT upi = Kpr_ * ev + xr;
        const ScalarT ua  = Kpa_ * ea + xa;

        f[VE]   = -ve_dot + awfe(ve, vfe, (vr - vfe) / Te_, Vemin_, Vfemax_);
        f[VC]   = -vc_dot + (ec - vc) / Tr_;
        f[XA]   = -xa_dot + Math::antiwindup(ua, Kia_ * ea, VaMin_, VaMax_);
        f[XR]   = -xr_dot + Math::antiwindup(upi, Kir_ * ev, Vrmin_, Vrmax_);
        f[IQ]   = -iq + (vti * ir - vtr * ii) / ec;
        f[VSUM] = -vsum + vref + vs + vuel_on_ * vuel - Krcc_ * iq;
        f[VRL]  = -vrl + Math::min(vg, Reflimp_);
        f[EV]   = -ev + vrl + voel_on_ * voel - vc;
        f[VPI]  = -vpi + Math::clamp(upi, Vrmin_, Vrmax_);
        f[EA]   = -ea + vpi - KF1_ * efd - KF2_ * vfe;
        f[VA]   = -va + Math::clamp(ua, VaMin_, VaMax_);
        f[VR]   = -vr + Math::max(Kp_ * ec * va, -Kl_ * vfe);
        f[VFE]  = -vfe + Ke_ * ve + SB_ * Math::qramp(ve - SA_) + Kd_ * ifd;
        f[EFD]  = -efd + ve * rectifier(Kc_ * ifd / ve);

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
      __attribute__((always_inline)) inline scalar_type Ex2000<scalar_type, index_type>::awfe(ScalarT ve, ScalarT vfe, ScalarT f, RealT vemin, RealT vfemax)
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
      __attribute__((always_inline)) inline scalar_type Ex2000<scalar_type, index_type>::rectifier(ScalarT in)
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
      typename Ex2000<scalar_type, index_type>::RealT Ex2000<scalar_type, index_type>::bisect(RealT a, RealT b, FuncT residual)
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
      typename Ex2000<scalar_type, index_type>::RealT Ex2000<scalar_type, index_type>::rectifierSource(RealT target, RealT drop) const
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
      typename Ex2000<scalar_type, index_type>::RealT Ex2000<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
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
      typename Ex2000<scalar_type, index_type>::RealT Ex2000<scalar_type, index_type>::inverseRamp(RealT value) const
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
      typename Ex2000<scalar_type, index_type>::RealT Ex2000<scalar_type, index_type>::inverseMax(RealT value, RealT other, RealT on) const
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
      typename Ex2000<scalar_type, index_type>::RealT Ex2000<scalar_type, index_type>::inverseMin(RealT value, RealT other, RealT on) const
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
      void Ex2000<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Ex2000");

        mva_      = reader.readReal(Params::mva).value_or(mva_);
        FCL_      = reader.readBool(Params::FCL).value_or(FCL_);
        MinGate2_ = reader.readBool(Params::MinGate2).value_or(MinGate2_);
        Kpr_      = reader.readReal(Params::Kpr).value_or(Kpr_);
        Kir_      = reader.readReal(Params::Kir).value_or(Kir_);
        Vrmax_    = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_    = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Kpa_      = reader.readReal(Params::Kpa).value_or(Kpa_);
        Kia_      = reader.readReal(Params::Kia).value_or(Kia_);
        VaMax_    = reader.readReal(Params::VaMax).value_or(VaMax_);
        VaMin_    = reader.readReal(Params::VaMin).value_or(VaMin_);
        Kp_       = reader.readReal(Params::Kp).value_or(Kp_);
        Kl_       = reader.readNonNegative(Params::Kl).value_or(Kl_);
        Te_       = reader.readNonNegative(Params::Te).value_or(Te_);
        Vfemax_   = reader.readReal(Params::Vfemax).value_or(Vfemax_);
        Ke_       = reader.readReal(Params::Ke).value_or(Ke_);
        Kc_       = reader.readNonNegative(Params::Kc).value_or(Kc_);
        Kd_       = reader.readReal(Params::Kd).value_or(Kd_);
        KF1_      = reader.readReal(Params::KF1).value_or(KF1_);
        KF2_      = reader.readReal(Params::KF2).value_or(KF2_);
        E1_       = reader.readReal(Params::E1).value_or(E1_);
        SE1_      = reader.readReal(Params::SE1).value_or(SE1_);
        E2_       = reader.readReal(Params::E2).value_or(E2_);
        SE2_      = reader.readReal(Params::SE2).value_or(SE2_);
        Kvhz_     = reader.readReal(Params::Kvhz).value_or(Kvhz_);
        Krcc_     = reader.readReal(Params::Krcc).value_or(Krcc_);
        Tr_       = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Vemin_    = reader.readReal(Params::Vemin).value_or(Vemin_);
        Reflimp_  = reader.readReal(Params::Reflimp).value_or(Reflimp_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Ex2000<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[static_cast<size_t>(Ex2000InternalVariables::EFD)]; });
        monitor_->set(Variable::ve, [this]
                      { return y_.getData()[static_cast<size_t>(Ex2000InternalVariables::VE)]; });
        monitor_->set(Variable::va, [this]
                      { return y_.getData()[static_cast<size_t>(Ex2000InternalVariables::VA)]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[static_cast<size_t>(Ex2000InternalVariables::VR)]; });
        monitor_->set(Variable::vfe, [this]
                      { return y_.getData()[static_cast<size_t>(Ex2000InternalVariables::VFE)]; });
        monitor_->set(Variable::vrefl, [this]
                      { return y_.getData()[static_cast<size_t>(Ex2000InternalVariables::VRL)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Ex2000<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Ex2000: Te and Tr below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Ex2000<scalar_type, index_type>::setDerivedParameters()
      {
        if (Te_ < TIME_CONSTANT_MINIMUM || Tr_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Te_ = std::max(Te_, TIME_CONSTANT_MINIMUM);
        Tr_ = std::max(Tr_, TIME_CONSTANT_MINIMUM);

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

        if (MinGate2_)
        {
          vhz_on_ = ONE<RealT>;
        }
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Ex2000<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Ex2000<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
