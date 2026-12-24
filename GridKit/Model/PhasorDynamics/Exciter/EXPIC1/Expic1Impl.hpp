/**
 * @file Expic1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the EXPIC1 exciter model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>
#include <limits>
#include <numbers>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXPIC1/Expic1.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXPIC1/Expic1Data.hpp>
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
       * @brief Construct a EXPIC1 exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Expic1<scalar_type, index_type>::Expic1(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Expic1InternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Expic1<scalar_type, index_type>::~Expic1()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Expic1<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Expic1<scalar_type, index_type>::allocate()
      {
        const auto EFD = static_cast<size_t>(Expic1InternalVariables::EFD);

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

        const auto signal_size = Utilities::enum_size<Expic1ExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Expic1SignalOutputs::efd>())
        {
          port.link(&y[EFD], &(this->getVariableIndex(static_cast<IdxT>(EFD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the EXPIC1 configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Expic1<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Expic1");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Ka_ > ZERO<RealT>, "Ka must be positive");
        checks.check(Vr2_ < Vr1_, "Vr2 must be less than Vr1");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(Efdmin_ < Efdmax_, "Efdmin must be less than Efdmax");
        checks.check(src_on_ * Kc_ == ZERO<RealT> || ports_.in.template get<Expic1SignalInputs::ifd>().connected(), "ifd signal is required when Kc is nonzero");
        checks.check(Ki_ == ZERO<RealT> || (ports_.in.template get<Expic1SignalInputs::ir>().connected() && ports_.in.template get<Expic1SignalInputs::ii>().connected()), "ir and ii signals are required when Ki is nonzero");

        const bool sb_disabled = SE1_ == ZERO<RealT> && SE2_ == ZERO<RealT>;
        const bool sb_ordered  = (E2_ > E1_ && SE2_ > SE1_) || (E2_ < E1_ && SE2_ < SE1_);
        checks.check(SE1_ >= ZERO<RealT> && SE2_ >= ZERO<RealT>, "SE1 and SE2 must be non-negative");
        checks.check(sb_disabled || (E1_ > ZERO<RealT> && E2_ > ZERO<RealT> && sb_ordered), "E1/E2 must be positive and ordered consistently with SE1/SE2");
        checks.check(ports_.out.template get<Expic1SignalOutputs::efd>().connected(), "efd output signal must be assigned");

        auto check_attached_signal = [&]<Expic1SignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Expic1SignalInputs::vref>("vref");
        check_attached_signal.template operator()<Expic1SignalInputs::vuel>("vuel");
        check_attached_signal.template operator()<Expic1SignalInputs::vs>("vs");
        check_attached_signal.template operator()<Expic1SignalInputs::voel>("voel");
        check_attached_signal.template operator()<Expic1SignalInputs::ir>("ir");
        check_attached_signal.template operator()<Expic1SignalInputs::ii>("ii");
        check_attached_signal.template operator()<Expic1SignalInputs::ifd>("ifd");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Expic1<scalar_type, index_type>::initialize()
      {
        const auto EFD  = static_cast<size_t>(Expic1InternalVariables::EFD);
        const auto ET   = static_cast<size_t>(Expic1InternalVariables::ET);
        const auto XA   = static_cast<size_t>(Expic1InternalVariables::XA);
        const auto XR1  = static_cast<size_t>(Expic1InternalVariables::XR1);
        const auto XR2  = static_cast<size_t>(Expic1InternalVariables::XR2);
        const auto VF1  = static_cast<size_t>(Expic1InternalVariables::VF1);
        const auto XF2  = static_cast<size_t>(Expic1InternalVariables::XF2);
        const auto EV   = static_cast<size_t>(Expic1InternalVariables::EV);
        const auto VA   = static_cast<size_t>(Expic1InternalVariables::VA);
        const auto VR   = static_cast<size_t>(Expic1InternalVariables::VR);
        const auto SE   = static_cast<size_t>(Expic1InternalVariables::SE);
        const auto VSRC = static_cast<size_t>(Expic1InternalVariables::VSRC);
        const auto FEX  = static_cast<size_t>(Expic1InternalVariables::FEX);
        const auto VB   = static_cast<size_t>(Expic1InternalVariables::VB);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Expic1: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT efd = static_cast<RealT>(y[EFD]);
        const RealT vtr = static_cast<RealT>(Vr());
        const RealT vti = static_cast<RealT>(Vi());
        const RealT ec  = std::sqrt(vtr * vtr + vti * vti);

        if (auto port = ports_.in.template get<Expic1SignalInputs::vuel>())
        {
          vuel_set_ = static_cast<RealT>(port.readSignal());
          vuel_on_  = ONE<RealT>;
        }

        if (auto port = ports_.in.template get<Expic1SignalInputs::vs>())
        {
          vs_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Expic1SignalInputs::voel>())
        {
          voel_set_ = static_cast<RealT>(port.readSignal());
          voel_on_  = ONE<RealT>;
        }

        if (auto port = ports_.in.template get<Expic1SignalInputs::ir>())
        {
          ir_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Expic1SignalInputs::ii>())
        {
          ii_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Expic1SignalInputs::ifd>())
        {
          ifd_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT vuel = static_cast<RealT>(vuel_set_);
        const RealT vs   = static_cast<RealT>(vs_set_);
        const RealT voel = static_cast<RealT>(voel_set_);
        const RealT ir   = this->toComponentBase(static_cast<RealT>(ir_set_));
        const RealT ii   = this->toComponentBase(static_cast<RealT>(ii_set_));
        const RealT ifd  = static_cast<RealT>(ifd_set_);

        ret = std::isfinite(efd) && std::isfinite(ec) && std::isfinite(vuel) && std::isfinite(vs) && std::isfinite(voel) && std::isfinite(ir) && std::isfinite(ii) && std::isfinite(ifd);
        if (!ret)
        {
          Log::error() << "Expic1: initial values must be finite\n";
          return 1;
        }

        ret = ec > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Expic1: initial bus voltage must be nonzero\n";
          return 1;
        }

        const RealT srcr = Kp_ * vtr - Ki_ * ii;
        const RealT srci = Kp_ * vti + Ki_ * ir;
        const RealT vsrc = std::sqrt(srcr * srcr + srci * srci + std::numeric_limits<RealT>::epsilon());
        const RealT fex  = static_cast<RealT>(rectifier(static_cast<ScalarT>(src_on_ * Kc_ * ifd / vsrc)));
        const RealT vb   = src_on_ * vsrc * fex + ONE<RealT> - src_on_;

        ret = vb > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Expic1: initial rectified source voltage must be positive\n";
          return 1;
        }

        const RealT se = SB_ * Math::qramp(efd - SA_);
        const RealT e0 = exc_on_ * (Ke_ * efd + se) + (ONE<RealT> - exc_on_) * efd;

        ret = e0 > Efdmin_ && e0 < Efdmax_;
        if (!ret)
        {
          Log::error() << "Expic1: initial exciter input is outside the limits\n";
          return 1;
        }

        const RealT vr = inverseClamp(e0, Efdmin_, Efdmax_) / vb;

        ret = vr > Vrmin_ && vr < Vrmax_;
        if (!ret)
        {
          Log::error() << "Expic1: initial regulator output is outside the limits\n";
          return 1;
        }

        const RealT xr1 = inverseClamp(vr, Vrmin_, Vrmax_);
        const RealT xr2 = xr1;
        const RealT va  = xr1;

        ret = va > Vr2_ && va < Vr1_;
        if (!ret)
        {
          Log::error() << "Expic1: initial PI regulator output is outside the limits\n";
          return 1;
        }

        const RealT xa  = inverseClamp(va, Vr2_, Vr1_);
        const RealT ev  = ZERO<RealT>;
        const RealT vf1 = vr;
        const RealT xf2 = vr;
        const RealT et  = ec;

        y[ET]   = et;
        y[XA]   = xa;
        y[XR1]  = xr1;
        y[XR2]  = xr2;
        y[VF1]  = vf1;
        y[XF2]  = xf2;
        y[EV]   = ev;
        y[VA]   = va;
        y[VR]   = vr;
        y[SE]   = se;
        y[VSRC] = vsrc;
        y[FEX]  = fex;
        y[VB]   = vb;

        vref_set_ = ev + et - vuel - vs - voel;
        if (auto port = ports_.in.template get<Expic1SignalInputs::vref>())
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
      int Expic1<scalar_type, index_type>::tagDifferentiable()
      {
        const auto EFD = static_cast<size_t>(Expic1InternalVariables::EFD);
        const auto ET  = static_cast<size_t>(Expic1InternalVariables::ET);
        const auto XA  = static_cast<size_t>(Expic1InternalVariables::XA);
        const auto XR1 = static_cast<size_t>(Expic1InternalVariables::XR1);
        const auto XR2 = static_cast<size_t>(Expic1InternalVariables::XR2);
        const auto VF1 = static_cast<size_t>(Expic1InternalVariables::VF1);
        const auto XF2 = static_cast<size_t>(Expic1InternalVariables::XF2);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[EFD] = true;
        tag_[ET]  = true;
        tag_[XA]  = true;
        tag_[XR1] = true;
        tag_[XR2] = true;
        tag_[VF1] = true;
        tag_[XF2] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Expic1<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Expic1<scalar_type, index_type>::setSignalIndices()
      {
        const auto VREF = static_cast<size_t>(Expic1ExternalVariables::VREF);
        const auto VUEL = static_cast<size_t>(Expic1ExternalVariables::VUEL);
        const auto VS   = static_cast<size_t>(Expic1ExternalVariables::VS);
        const auto VOEL = static_cast<size_t>(Expic1ExternalVariables::VOEL);
        const auto IR   = static_cast<size_t>(Expic1ExternalVariables::IR);
        const auto II   = static_cast<size_t>(Expic1ExternalVariables::II);
        const auto IFD  = static_cast<size_t>(Expic1ExternalVariables::IFD);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Expic1SignalInputs::vref>())
        {
          ws_indices_[VREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Expic1SignalInputs::vuel>())
        {
          ws_indices_[VUEL] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Expic1SignalInputs::vs>())
        {
          ws_indices_[VS] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Expic1SignalInputs::voel>())
        {
          ws_indices_[VOEL] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Expic1SignalInputs::ir>())
        {
          ws_indices_[IR] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Expic1SignalInputs::ii>())
        {
          ws_indices_[II] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Expic1SignalInputs::ifd>())
        {
          ws_indices_[IFD] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Expic1<scalar_type, index_type>::evaluateResidual()
      {
        const auto VREF = static_cast<size_t>(Expic1ExternalVariables::VREF);
        const auto VUEL = static_cast<size_t>(Expic1ExternalVariables::VUEL);
        const auto VS   = static_cast<size_t>(Expic1ExternalVariables::VS);
        const auto VOEL = static_cast<size_t>(Expic1ExternalVariables::VOEL);
        const auto IR   = static_cast<size_t>(Expic1ExternalVariables::IR);
        const auto II   = static_cast<size_t>(Expic1ExternalVariables::II);
        const auto IFD  = static_cast<size_t>(Expic1ExternalVariables::IFD);

        auto* ws = ws_.getData();

        ws[VREF] = vref_set_;
        ws[VUEL] = vuel_set_;
        ws[VS]   = vs_set_;
        ws[VOEL] = voel_set_;
        ws[IR]   = ir_set_;
        ws[II]   = ii_set_;
        ws[IFD]  = ifd_set_;

        if (auto port = ports_.in.template get<Expic1SignalInputs::vref>())
        {
          ws[VREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Expic1SignalInputs::vuel>())
        {
          ws[VUEL] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Expic1SignalInputs::vs>())
        {
          ws[VS] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Expic1SignalInputs::voel>())
        {
          ws[VOEL] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Expic1SignalInputs::ir>())
        {
          ws[IR] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Expic1SignalInputs::ii>())
        {
          ws[II] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Expic1SignalInputs::ifd>())
        {
          ws[IFD] = port.readSignal();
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
      const Model::VariableMonitorBase* Expic1<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Expic1<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto EFD  = static_cast<size_t>(Expic1InternalVariables::EFD);
        const auto ET   = static_cast<size_t>(Expic1InternalVariables::ET);
        const auto XA   = static_cast<size_t>(Expic1InternalVariables::XA);
        const auto XR1  = static_cast<size_t>(Expic1InternalVariables::XR1);
        const auto XR2  = static_cast<size_t>(Expic1InternalVariables::XR2);
        const auto VF1  = static_cast<size_t>(Expic1InternalVariables::VF1);
        const auto XF2  = static_cast<size_t>(Expic1InternalVariables::XF2);
        const auto EV   = static_cast<size_t>(Expic1InternalVariables::EV);
        const auto VA   = static_cast<size_t>(Expic1InternalVariables::VA);
        const auto VR   = static_cast<size_t>(Expic1InternalVariables::VR);
        const auto SE   = static_cast<size_t>(Expic1InternalVariables::SE);
        const auto VSRC = static_cast<size_t>(Expic1InternalVariables::VSRC);
        const auto FEX  = static_cast<size_t>(Expic1InternalVariables::FEX);
        const auto VB   = static_cast<size_t>(Expic1InternalVariables::VB);

        const auto VREF = static_cast<size_t>(Expic1ExternalVariables::VREF);
        const auto VUEL = static_cast<size_t>(Expic1ExternalVariables::VUEL);
        const auto VS   = static_cast<size_t>(Expic1ExternalVariables::VS);
        const auto VOEL = static_cast<size_t>(Expic1ExternalVariables::VOEL);
        const auto IR   = static_cast<size_t>(Expic1ExternalVariables::IR);
        const auto II   = static_cast<size_t>(Expic1ExternalVariables::II);
        const auto IFD  = static_cast<size_t>(Expic1ExternalVariables::IFD);

        const ScalarT efd  = y[EFD];
        const ScalarT et   = y[ET];
        const ScalarT xa   = y[XA];
        const ScalarT xr1  = y[XR1];
        const ScalarT xr2  = y[XR2];
        const ScalarT vf1  = y[VF1];
        const ScalarT xf2  = y[XF2];
        const ScalarT ev   = y[EV];
        const ScalarT va   = y[VA];
        const ScalarT vr   = y[VR];
        const ScalarT se   = y[SE];
        const ScalarT vsrc = y[VSRC];
        const ScalarT fex  = y[FEX];
        const ScalarT vb   = y[VB];

        const ScalarT efd_dot = yp[EFD];
        const ScalarT et_dot  = yp[ET];
        const ScalarT xa_dot  = yp[XA];
        const ScalarT xr1_dot = yp[XR1];
        const ScalarT xr2_dot = yp[XR2];
        const ScalarT vf1_dot = yp[VF1];
        const ScalarT xf2_dot = yp[XF2];

        const ScalarT vref = ws[VREF];
        const ScalarT vuel = ws[VUEL];
        const ScalarT vs   = ws[VS];
        const ScalarT voel = ws[VOEL];
        const ScalarT ir   = this->toComponentBase(ws[IR]);
        const ScalarT ii   = this->toComponentBase(ws[II]);
        const ScalarT ifd  = ws[IFD];

        const ScalarT ec  = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);
        const ScalarT vtr = wb[0];
        const ScalarT vti = wb[1];

        const ScalarT upi  = Ka_ * Ta1_ * ev + xa;
        const ScalarT vf   = Kf_ / Tf2_ * (vf1 - xf2);
        const ScalarT srcr = Kp_ * vtr - Ki_ * ii;
        const ScalarT srci = Kp_ * vti + Ki_ * ir;
        const ScalarT e0   = Math::clamp(vb * vr, Efdmin_, Efdmax_);

        f[EFD]  = -efd_dot + (e0 - exc_on_ * (Ke_ * efd + se) - (ONE<RealT> - exc_on_) * efd) / Tex_;
        f[ET]   = -et_dot + (ec - et) / Tr_;
        f[XA]   = -xa_dot + Math::antiwindup(upi, Ka_ * ev, Vr2_, Vr1_);
        f[XR1]  = -xr1_dot + (va - xr1) / Ta2_;
        f[XR2]  = -xr2_dot + (xr1 - xr2) / Ta4_;
        f[VF1]  = -vf1_dot + (vr - vf1) / Tf1_;
        f[XF2]  = -xf2_dot + (vf1 - xf2) / Tf2_;
        f[EV]   = -ev + vref + vs + vuel_on_ * vuel + voel_on_ * voel - et - vf;
        f[VA]   = -va + Math::clamp(upi, Vr2_, Vr1_);
        f[VR]   = -vr + Math::clamp(Math::leadlag(xr1, xr2, Ta3_, Ta4_), Vrmin_, Vrmax_);
        f[SE]   = -se + SB_ * Math::qramp(efd - SA_);
        f[VSRC] = -vsrc + std::sqrt(srcr * srcr + srci * srci + std::numeric_limits<RealT>::epsilon());
        f[FEX]  = -fex + rectifier(src_on_ * Kc_ * ifd / vsrc);
        f[VB]   = -vb + src_on_ * vsrc * fex + ONE<RealT> - src_on_;

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Rectifier loading factor
       *
       * Smooth form of the three-mode commutation characteristic. Its pieces meet at the mode boundaries.
       *
       * @param[in] in Normalized field current.
       * @return Rectifier loading factor.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Expic1<scalar_type, index_type>::rectifier(ScalarT in)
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
      typename Expic1<scalar_type, index_type>::RealT Expic1<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
      {
        const RealT mu = Math::MU<RealT>;
        return value + (std::log(-std::expm1(-mu * (value - lower))) - std::log(-std::expm1(-mu * (upper - value)))) / mu;
      }

      /**
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Expic1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Expic1");

        mva_    = reader.readReal(Params::mva).value_or(mva_);
        Tr_     = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Ka_     = reader.readReal(Params::Ka).value_or(Ka_);
        Ta1_    = reader.readNonNegative(Params::Ta1).value_or(Ta1_);
        Vr1_    = reader.readReal(Params::Vr1).value_or(Vr1_);
        Vr2_    = reader.readReal(Params::Vr2).value_or(Vr2_);
        Ta2_    = reader.readNonNegative(Params::Ta2).value_or(Ta2_);
        Ta3_    = reader.readNonNegative(Params::Ta3).value_or(Ta3_);
        Ta4_    = reader.readNonNegative(Params::Ta4).value_or(Ta4_);
        Vrmax_  = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_  = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Kf_     = reader.readReal(Params::Kf).value_or(Kf_);
        Tf1_    = reader.readNonNegative(Params::Tf1).value_or(Tf1_);
        Tf2_    = reader.readNonNegative(Params::Tf2).value_or(Tf2_);
        Efdmax_ = reader.readReal(Params::Efdmax).value_or(Efdmax_);
        Efdmin_ = reader.readReal(Params::Efdmin).value_or(Efdmin_);
        Ke_     = reader.readReal(Params::Ke).value_or(Ke_);
        Te_     = reader.readNonNegative(Params::Te).value_or(Te_);
        E1_     = reader.readReal(Params::E1).value_or(E1_);
        SE1_    = reader.readReal(Params::SE1).value_or(SE1_);
        E2_     = reader.readReal(Params::E2).value_or(E2_);
        SE2_    = reader.readReal(Params::SE2).value_or(SE2_);
        Kp_     = reader.readNonNegative(Params::Kp).value_or(Kp_);
        Ki_     = reader.readNonNegative(Params::Ki).value_or(Ki_);
        Kc_     = reader.readNonNegative(Params::Kc).value_or(Kc_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Expic1<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[static_cast<size_t>(Expic1InternalVariables::EFD)]; });
        monitor_->set(Variable::et, [this]
                      { return y_.getData()[static_cast<size_t>(Expic1InternalVariables::ET)]; });
        monitor_->set(Variable::va, [this]
                      { return y_.getData()[static_cast<size_t>(Expic1InternalVariables::VA)]; });
        monitor_->set(Variable::vr1, [this]
                      { return y_.getData()[static_cast<size_t>(Expic1InternalVariables::XR1)]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[static_cast<size_t>(Expic1InternalVariables::VR)]; });
        monitor_->set(Variable::vf1, [this]
                      { return y_.getData()[static_cast<size_t>(Expic1InternalVariables::VF1)]; });
        monitor_->set(Variable::vf, [this]
                      { return Kf_ / Tf2_ * (y_.getData()[static_cast<size_t>(Expic1InternalVariables::VF1)] - y_.getData()[static_cast<size_t>(Expic1InternalVariables::XF2)]); });
        monitor_->set(Variable::vb, [this]
                      { return y_.getData()[static_cast<size_t>(Expic1InternalVariables::VB)]; });
        monitor_->set(Variable::in, [this]
                      { return src_on_ * Kc_ * ws_.getData()[static_cast<size_t>(Expic1ExternalVariables::IFD)] / y_.getData()[static_cast<size_t>(Expic1InternalVariables::VSRC)]; });
        monitor_->set(Variable::fex, [this]
                      { return y_.getData()[static_cast<size_t>(Expic1InternalVariables::FEX)]; });
        monitor_->set(Variable::se, [this]
                      { return y_.getData()[static_cast<size_t>(Expic1InternalVariables::SE)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Expic1<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Expic1: Tr, Ta2, Ta4, Tf1, and Tf2 below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Expic1<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tr_ < TIME_CONSTANT_MINIMUM || Ta2_ < TIME_CONSTANT_MINIMUM || Ta4_ < TIME_CONSTANT_MINIMUM || Tf1_ < TIME_CONSTANT_MINIMUM || Tf2_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tr_  = std::max(Tr_, TIME_CONSTANT_MINIMUM);
        Ta2_ = std::max(Ta2_, TIME_CONSTANT_MINIMUM);
        Ta4_ = std::max(Ta4_, TIME_CONSTANT_MINIMUM);
        Tf1_ = std::max(Tf1_, TIME_CONSTANT_MINIMUM);
        Tf2_ = std::max(Tf2_, TIME_CONSTANT_MINIMUM);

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

        if (Kp_ != ZERO<RealT> || Ki_ != ZERO<RealT>)
        {
          src_on_ = ONE<RealT>;
        }
        if (Te_ > ZERO<RealT>)
        {
          exc_on_ = ONE<RealT>;
        }
        Tex_ = std::max(Te_, TIME_CONSTANT_MINIMUM);
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Expic1<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Expic1<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
