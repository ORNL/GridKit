/**
 * @file Esac7bImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the ESAC7B exciter model.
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
#include <GridKit/Model/PhasorDynamics/Exciter/ESAC7B/Esac7b.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESAC7B/Esac7bData.hpp>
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
       * @brief Construct a ESAC7B exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Esac7b<scalar_type, index_type>::Esac7b(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Esac7bInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Esac7b<scalar_type, index_type>::~Esac7b()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Esac7b<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Esac7b<scalar_type, index_type>::allocate()
      {
        const auto EFD = static_cast<size_t>(Esac7bInternalVariables::EFD);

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

        const auto signal_size = Utilities::enum_size<Esac7bExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Esac7bSignalOutputs::efd>())
        {
          port.link(&y[EFD], &(this->getVariableIndex(static_cast<IdxT>(EFD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the ESAC7B configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Esac7b<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Esac7b");

        bus_ports_.verify(checks);

        checks.check(Kpr_ != ZERO<RealT> || Kir_ != ZERO<RealT>, "Kpr and Kir must not both be zero");
        checks.check(Kpa_ != ZERO<RealT> || Kia_ != ZERO<RealT>, "Kpa and Kia must not both be zero");
        checks.check(Kp_ > ZERO<RealT>, "Kp must be positive");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(VaMin_ < VaMax_, "VaMin must be less than VaMax");
        checks.check((Kc_ == ZERO<RealT> && Kd_ == ZERO<RealT>) || ports_.in.template get<Esac7bSignalInputs::ifd>().connected(), "ifd signal is required when Kc or Kd is nonzero");
        checks.check(!Spdmlt_ || ports_.in.template get<Esac7bSignalInputs::speed>().connected(), "speed signal is required when Spdmlt is enabled");

        const bool sb_disabled = SE1_ == ZERO<RealT> && SE2_ == ZERO<RealT>;
        const bool sb_ordered  = (E2_ > E1_ && SE2_ > SE1_) || (E2_ < E1_ && SE2_ < SE1_);
        checks.check(SE1_ >= ZERO<RealT> && SE2_ >= ZERO<RealT>, "SE1 and SE2 must be non-negative");
        checks.check(sb_disabled || (E1_ > ZERO<RealT> && E2_ > ZERO<RealT> && sb_ordered), "E1/E2 must be positive and ordered consistently with SE1/SE2");
        checks.check(ports_.out.template get<Esac7bSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        auto check_attached_signal = [&]<Esac7bSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Esac7bSignalInputs::speed>("speed");
        check_attached_signal.template operator()<Esac7bSignalInputs::ifd>("ifd");
        check_attached_signal.template operator()<Esac7bSignalInputs::vref>("vref");
        check_attached_signal.template operator()<Esac7bSignalInputs::vs>("vs");
        check_attached_signal.template operator()<Esac7bSignalInputs::vuel>("vuel");
        check_attached_signal.template operator()<Esac7bSignalInputs::voel>("voel");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Esac7b<scalar_type, index_type>::initialize()
      {
        const auto VE    = static_cast<size_t>(Esac7bInternalVariables::VE);
        const auto VC    = static_cast<size_t>(Esac7bInternalVariables::VC);
        const auto XR    = static_cast<size_t>(Esac7bInternalVariables::XR);
        const auto XD    = static_cast<size_t>(Esac7bInternalVariables::XD);
        const auto XA    = static_cast<size_t>(Esac7bInternalVariables::XA);
        const auto XF    = static_cast<size_t>(Esac7bInternalVariables::XF);
        const auto EV    = static_cast<size_t>(Esac7bInternalVariables::EV);
        const auto VPID  = static_cast<size_t>(Esac7bInternalVariables::VPID);
        const auto EA    = static_cast<size_t>(Esac7bInternalVariables::EA);
        const auto VA    = static_cast<size_t>(Esac7bInternalVariables::VA);
        const auto VR    = static_cast<size_t>(Esac7bInternalVariables::VR);
        const auto VFE   = static_cast<size_t>(Esac7bInternalVariables::VFE);
        const auto VRECT = static_cast<size_t>(Esac7bInternalVariables::VRECT);
        const auto EFD   = static_cast<size_t>(Esac7bInternalVariables::EFD);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Esac7b: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT efd = static_cast<RealT>(y[EFD]);
        const RealT ec  = static_cast<RealT>(std::sqrt(Vr() * Vr() + Vi() * Vi()));

        if (auto port = ports_.in.template get<Esac7bSignalInputs::speed>())
        {
          omega_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Esac7bSignalInputs::ifd>())
        {
          ifd_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Esac7bSignalInputs::vs>())
        {
          vs_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Esac7bSignalInputs::vuel>())
        {
          vuel_set_ = static_cast<RealT>(port.readSignal());
          vuel_on_  = ONE<RealT>;
        }

        if (auto port = ports_.in.template get<Esac7bSignalInputs::voel>())
        {
          voel_set_ = static_cast<RealT>(port.readSignal());
          voel_on_  = ONE<RealT>;
        }

        const RealT omega = static_cast<RealT>(omega_set_);
        const RealT ifd   = static_cast<RealT>(ifd_set_);
        const RealT vs    = static_cast<RealT>(vs_set_);
        const RealT vuel  = static_cast<RealT>(vuel_set_);
        const RealT voel  = static_cast<RealT>(voel_set_);

        ret = std::isfinite(efd) && std::isfinite(ec) && std::isfinite(omega) && std::isfinite(ifd) && std::isfinite(vs) && std::isfinite(vuel) && std::isfinite(voel);
        if (!ret)
        {
          Log::error() << "Esac7b: initial values must be finite\n";
          return 1;
        }

        ret = ec > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Esac7b: initial bus voltage must be nonzero\n";
          return 1;
        }

        const RealT vrect = efd / (ONE<RealT> + spd_on_ * omega);

        ret = vrect > ZERO<RealT> && ifd >= ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Esac7b: initial field voltage must be positive and field current nonnegative\n";
          return 1;
        }

        const RealT ve  = rectifierSource(vrect, Kc_ * ifd);
        const RealT vfe = Ke_ * ve + SB_ * Math::qramp(ve - SA_) + Kd_ * ifd;

        ret = ve >= Vemin_ && vfe <= Vfemax_;
        if (!ret)
        {
          Log::error() << "Esac7b: initial alternator voltage is outside the limits\n";
          return 1;
        }

        const RealT vr = vfe;

        ret = vr > -Kl_ * vfe;
        if (!ret)
        {
          Log::error() << "Esac7b: initial exciter field voltage is outside the limits\n";
          return 1;
        }

        const RealT va = inverseMax(vr, -Kl_ * vfe, ONE<RealT>) / (Kp_ * ec);

        ret = va > VaMin_ && va < VaMax_;
        if (!ret)
        {
          Log::error() << "Esac7b: initial amplifier output is outside the limits\n";
          return 1;
        }

        const RealT ua              = inverseClamp(va, VaMin_, VaMax_);
        RealT       amplifier_error = ZERO<RealT>;
        if (Kia_ == ZERO<RealT>)
        {
          amplifier_error = ua / Kpa_;
        }
        const RealT ea   = amplifier_error;
        const RealT xa   = ua - Kpa_ * ea;
        const RealT vpid = ea + KF1_ * efd + KF2_ * vfe;

        ret = vpid > Vrmin_ && vpid < Vrmax_;
        if (!ret)
        {
          Log::error() << "Esac7b: initial voltage-regulator output is outside the limits\n";
          return 1;
        }

        const RealT upid          = inverseClamp(vpid, Vrmin_, Vrmax_);
        RealT       voltage_error = ZERO<RealT>;
        if (Kir_ == ZERO<RealT>)
        {
          voltage_error = upid / Kpr_;
        }
        const RealT ev = voltage_error;
        const RealT xr = upid - Kpr_ * ev;
        const RealT xd = ev;
        const RealT xf = vfe;
        const RealT vc = ec;

        y[VE]    = ve;
        y[VC]    = vc;
        y[XR]    = xr;
        y[XD]    = xd;
        y[XA]    = xa;
        y[XF]    = xf;
        y[EV]    = ev;
        y[VPID]  = vpid;
        y[EA]    = ea;
        y[VA]    = va;
        y[VR]    = vr;
        y[VFE]   = vfe;
        y[VRECT] = vrect;

        vref_set_ = ev + vc - vs - vuel_on_ * vuel - voel_on_ * voel;
        if (auto port = ports_.in.template get<Esac7bSignalInputs::vref>())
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
      int Esac7b<scalar_type, index_type>::tagDifferentiable()
      {
        const auto VE = static_cast<size_t>(Esac7bInternalVariables::VE);
        const auto VC = static_cast<size_t>(Esac7bInternalVariables::VC);
        const auto XR = static_cast<size_t>(Esac7bInternalVariables::XR);
        const auto XD = static_cast<size_t>(Esac7bInternalVariables::XD);
        const auto XA = static_cast<size_t>(Esac7bInternalVariables::XA);
        const auto XF = static_cast<size_t>(Esac7bInternalVariables::XF);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VE] = true;
        tag_[VC] = true;
        tag_[XR] = true;
        tag_[XD] = true;
        tag_[XA] = true;
        tag_[XF] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Esac7b<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Esac7b<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA = static_cast<size_t>(Esac7bExternalVariables::OMEGA);
        const auto IFD   = static_cast<size_t>(Esac7bExternalVariables::IFD);
        const auto VREF  = static_cast<size_t>(Esac7bExternalVariables::VREF);
        const auto VS    = static_cast<size_t>(Esac7bExternalVariables::VS);
        const auto VUEL  = static_cast<size_t>(Esac7bExternalVariables::VUEL);
        const auto VOEL  = static_cast<size_t>(Esac7bExternalVariables::VOEL);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Esac7bSignalInputs::speed>())
        {
          ws_indices_[OMEGA] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Esac7bSignalInputs::ifd>())
        {
          ws_indices_[IFD] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Esac7bSignalInputs::vref>())
        {
          ws_indices_[VREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Esac7bSignalInputs::vs>())
        {
          ws_indices_[VS] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Esac7bSignalInputs::vuel>())
        {
          ws_indices_[VUEL] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Esac7bSignalInputs::voel>())
        {
          ws_indices_[VOEL] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Esac7b<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA = static_cast<size_t>(Esac7bExternalVariables::OMEGA);
        const auto IFD   = static_cast<size_t>(Esac7bExternalVariables::IFD);
        const auto VREF  = static_cast<size_t>(Esac7bExternalVariables::VREF);
        const auto VS    = static_cast<size_t>(Esac7bExternalVariables::VS);
        const auto VUEL  = static_cast<size_t>(Esac7bExternalVariables::VUEL);
        const auto VOEL  = static_cast<size_t>(Esac7bExternalVariables::VOEL);

        auto* ws = ws_.getData();

        ws[OMEGA] = omega_set_;
        ws[IFD]   = ifd_set_;
        ws[VREF]  = vref_set_;
        ws[VS]    = vs_set_;
        ws[VUEL]  = vuel_set_;
        ws[VOEL]  = voel_set_;

        if (auto port = ports_.in.template get<Esac7bSignalInputs::speed>())
        {
          ws[OMEGA] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Esac7bSignalInputs::ifd>())
        {
          ws[IFD] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Esac7bSignalInputs::vref>())
        {
          ws[VREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Esac7bSignalInputs::vs>())
        {
          ws[VS] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Esac7bSignalInputs::vuel>())
        {
          ws[VUEL] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Esac7bSignalInputs::voel>())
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
      const Model::VariableMonitorBase* Esac7b<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Esac7b<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto VE    = static_cast<size_t>(Esac7bInternalVariables::VE);
        const auto VC    = static_cast<size_t>(Esac7bInternalVariables::VC);
        const auto XR    = static_cast<size_t>(Esac7bInternalVariables::XR);
        const auto XD    = static_cast<size_t>(Esac7bInternalVariables::XD);
        const auto XA    = static_cast<size_t>(Esac7bInternalVariables::XA);
        const auto XF    = static_cast<size_t>(Esac7bInternalVariables::XF);
        const auto EV    = static_cast<size_t>(Esac7bInternalVariables::EV);
        const auto VPID  = static_cast<size_t>(Esac7bInternalVariables::VPID);
        const auto EA    = static_cast<size_t>(Esac7bInternalVariables::EA);
        const auto VA    = static_cast<size_t>(Esac7bInternalVariables::VA);
        const auto VR    = static_cast<size_t>(Esac7bInternalVariables::VR);
        const auto VFE   = static_cast<size_t>(Esac7bInternalVariables::VFE);
        const auto VRECT = static_cast<size_t>(Esac7bInternalVariables::VRECT);
        const auto EFD   = static_cast<size_t>(Esac7bInternalVariables::EFD);

        const auto OMEGA = static_cast<size_t>(Esac7bExternalVariables::OMEGA);
        const auto IFD   = static_cast<size_t>(Esac7bExternalVariables::IFD);
        const auto VREF  = static_cast<size_t>(Esac7bExternalVariables::VREF);
        const auto VS    = static_cast<size_t>(Esac7bExternalVariables::VS);
        const auto VUEL  = static_cast<size_t>(Esac7bExternalVariables::VUEL);
        const auto VOEL  = static_cast<size_t>(Esac7bExternalVariables::VOEL);

        const ScalarT ve    = y[VE];
        const ScalarT vc    = y[VC];
        const ScalarT xr    = y[XR];
        const ScalarT xd    = y[XD];
        const ScalarT xa    = y[XA];
        const ScalarT xf    = y[XF];
        const ScalarT ev    = y[EV];
        const ScalarT vpid  = y[VPID];
        const ScalarT ea    = y[EA];
        const ScalarT va    = y[VA];
        const ScalarT vr    = y[VR];
        const ScalarT vfe   = y[VFE];
        const ScalarT vrect = y[VRECT];
        const ScalarT efd   = y[EFD];

        const ScalarT ve_dot = yp[VE];
        const ScalarT vc_dot = yp[VC];
        const ScalarT xr_dot = yp[XR];
        const ScalarT xd_dot = yp[XD];
        const ScalarT xa_dot = yp[XA];
        const ScalarT xf_dot = yp[XF];

        const ScalarT omega = ws[OMEGA];
        const ScalarT ifd   = ws[IFD];
        const ScalarT vref  = ws[VREF];
        const ScalarT vs    = ws[VS];
        const ScalarT vuel  = ws[VUEL];
        const ScalarT voel  = ws[VOEL];

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);

        const ScalarT upid = Kpr_ * ev + xr + Kdr_ / Tdr_ * (ev - xd);
        const ScalarT ua   = Kpa_ * ea + xa;
        const ScalarT vf   = KF3_ / Tf_ * (vfe - xf);

        f[VE]    = -ve_dot + awfe(ve, vfe, (vr - vfe) / Te_, Vemin_, Vfemax_);
        f[VC]    = -vc_dot + (ec - vc) / Tr_;
        f[XR]    = -xr_dot + Math::antiwindup(upid, Kir_ * ev, Vrmin_, Vrmax_);
        f[XD]    = -xd_dot + (ev - xd) / Tdr_;
        f[XA]    = -xa_dot + Math::antiwindup(ua, Kia_ * ea, VaMin_, VaMax_);
        f[XF]    = -xf_dot + (vfe - xf) / Tf_;
        f[EV]    = -ev + vref + vs + vuel_on_ * vuel + voel_on_ * voel - vc - vf;
        f[VPID]  = -vpid + Math::clamp(upid, Vrmin_, Vrmax_);
        f[EA]    = -ea + vpid - KF1_ * efd - KF2_ * vfe;
        f[VA]    = -va + Math::clamp(ua, VaMin_, VaMax_);
        f[VR]    = -vr + Math::max(Kp_ * ec * va, -Kl_ * vfe);
        f[VFE]   = -vfe + Ke_ * ve + SB_ * Math::qramp(ve - SA_) + Kd_ * ifd;
        f[VRECT] = -vrect + ve * rectifier(Kc_ * ifd / ve);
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
      __attribute__((always_inline)) inline scalar_type Esac7b<scalar_type, index_type>::awfe(ScalarT ve, ScalarT vfe, ScalarT f, RealT vemin, RealT vfemax)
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
      __attribute__((always_inline)) inline scalar_type Esac7b<scalar_type, index_type>::rectifier(ScalarT in)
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
      typename Esac7b<scalar_type, index_type>::RealT Esac7b<scalar_type, index_type>::bisect(RealT a, RealT b, FuncT residual)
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
      typename Esac7b<scalar_type, index_type>::RealT Esac7b<scalar_type, index_type>::rectifierSource(RealT target, RealT drop) const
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
      typename Esac7b<scalar_type, index_type>::RealT Esac7b<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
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
      typename Esac7b<scalar_type, index_type>::RealT Esac7b<scalar_type, index_type>::inverseRamp(RealT value) const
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
      typename Esac7b<scalar_type, index_type>::RealT Esac7b<scalar_type, index_type>::inverseMax(RealT value, RealT other, RealT on) const
      {
        if (on == ZERO<RealT>)
        {
          return value;
        }
        return other + inverseRamp(value - other);
      }

      /**
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Esac7b<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Esac7b");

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
        Kp_     = reader.readReal(Params::Kp).value_or(Kp_);
        Kl_     = reader.readNonNegative(Params::Kl).value_or(Kl_);
        Te_     = reader.readNonNegative(Params::Te).value_or(Te_);
        Vfemax_ = reader.readReal(Params::Vfemax).value_or(Vfemax_);
        Vemin_  = reader.readReal(Params::Vemin).value_or(Vemin_);
        Ke_     = reader.readReal(Params::Ke).value_or(Ke_);
        Kc_     = reader.readNonNegative(Params::Kc).value_or(Kc_);
        Kd_     = reader.readReal(Params::Kd).value_or(Kd_);
        KF1_    = reader.readReal(Params::KF1).value_or(KF1_);
        KF2_    = reader.readReal(Params::KF2).value_or(KF2_);
        KF3_    = reader.readReal(Params::KF3).value_or(KF3_);
        Tf_     = reader.readNonNegative(Params::Tf).value_or(Tf_);
        E1_     = reader.readReal(Params::E1).value_or(E1_);
        SE1_    = reader.readReal(Params::SE1).value_or(SE1_);
        E2_     = reader.readReal(Params::E2).value_or(E2_);
        SE2_    = reader.readReal(Params::SE2).value_or(SE2_);
        Spdmlt_ = reader.readBool(Params::Spdmlt).value_or(Spdmlt_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Esac7b<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[static_cast<size_t>(Esac7bInternalVariables::EFD)]; });
        monitor_->set(Variable::ve, [this]
                      { return y_.getData()[static_cast<size_t>(Esac7bInternalVariables::VE)]; });
        monitor_->set(Variable::va, [this]
                      { return y_.getData()[static_cast<size_t>(Esac7bInternalVariables::VA)]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[static_cast<size_t>(Esac7bInternalVariables::VR)]; });
        monitor_->set(Variable::vfe, [this]
                      { return y_.getData()[static_cast<size_t>(Esac7bInternalVariables::VFE)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Esac7b<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Esac7b: Tr, Tdr, Te, and Tf below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Esac7b<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tr_ < TIME_CONSTANT_MINIMUM || Tdr_ < TIME_CONSTANT_MINIMUM || Te_ < TIME_CONSTANT_MINIMUM || Tf_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tr_  = std::max(Tr_, TIME_CONSTANT_MINIMUM);
        Tdr_ = std::max(Tdr_, TIME_CONSTANT_MINIMUM);
        Te_  = std::max(Te_, TIME_CONSTANT_MINIMUM);
        Tf_  = std::max(Tf_, TIME_CONSTANT_MINIMUM);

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

        if (Spdmlt_)
        {
          spd_on_ = ONE<RealT>;
        }
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Esac7b<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Esac7b<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
