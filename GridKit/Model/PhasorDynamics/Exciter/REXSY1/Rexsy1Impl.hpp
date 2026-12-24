/**
 * @file Rexsy1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the REXSY1 exciter model.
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
#include <GridKit/Model/PhasorDynamics/Exciter/REXSY1/Rexsy1.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/REXSY1/Rexsy1Data.hpp>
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
       * @brief Construct a REXSY1 exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Rexsy1<scalar_type, index_type>::Rexsy1(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Rexsy1InternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Rexsy1<scalar_type, index_type>::~Rexsy1()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Rexsy1<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Rexsy1<scalar_type, index_type>::allocate()
      {
        const auto EFD = static_cast<size_t>(Rexsy1InternalVariables::EFD);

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

        const auto signal_size = Utilities::enum_size<Rexsy1ExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Rexsy1SignalOutputs::efd>())
        {
          port.link(&y[EFD], &(this->getVariableIndex(static_cast<IdxT>(EFD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the REXSY1 configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Rexsy1<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Rexsy1");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Kvp_ != ZERO<RealT> || Kvi_ != ZERO<RealT>, "Kvp and Kvi must not both be zero");
        checks.check(Kip_ != ZERO<RealT> || Kii_ != ZERO<RealT>, "Kip and Kii must not both be zero");
        checks.check(Ke_ + Kd_ > ZERO<RealT>, "Ke and Kd must have a positive sum");
        checks.check(ViMax_ > ZERO<RealT>, "ViMax must be positive");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(VfMin_ < VfMax_, "VfMin must be less than VfMax");
        checks.check(Fbf_ >= static_cast<IdxT>(0) && Fbf_ <= static_cast<IdxT>(2), "Fbf must be 0, 1, or 2");
        checks.check((Kc_ == ZERO<RealT> && Kd_ == ZERO<RealT>) || ports_.in.template get<Rexsy1SignalInputs::ifd>().connected(), "ifd signal is required when Kc or Kd is nonzero");
        checks.check(Xc_ == ZERO<RealT> || (ports_.in.template get<Rexsy1SignalInputs::ir>().connected() && ports_.in.template get<Rexsy1SignalInputs::ii>().connected()), "ir and ii signals are required when Xc is nonzero");

        const bool sb_disabled = SE1_ == ZERO<RealT> && SE2_ == ZERO<RealT>;
        const bool sb_ordered  = (E2_ > E1_ && SE2_ > SE1_) || (E2_ < E1_ && SE2_ < SE1_);
        checks.check(SE1_ >= ZERO<RealT> && SE2_ >= ZERO<RealT>, "SE1 and SE2 must be non-negative");
        checks.check(sb_disabled || (E1_ > ZERO<RealT> && E2_ > ZERO<RealT> && sb_ordered), "E1/E2 must be positive and ordered consistently with SE1/SE2");
        checks.check(ports_.out.template get<Rexsy1SignalOutputs::efd>().connected(), "efd output signal must be assigned");

        auto check_attached_signal = [&]<Rexsy1SignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Rexsy1SignalInputs::ir>("ir");
        check_attached_signal.template operator()<Rexsy1SignalInputs::ii>("ii");
        check_attached_signal.template operator()<Rexsy1SignalInputs::ifd>("ifd");
        check_attached_signal.template operator()<Rexsy1SignalInputs::vref>("vref");
        check_attached_signal.template operator()<Rexsy1SignalInputs::vs>("vs");
        check_attached_signal.template operator()<Rexsy1SignalInputs::vuel>("vuel");
        check_attached_signal.template operator()<Rexsy1SignalInputs::voel>("voel");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Rexsy1<scalar_type, index_type>::initialize()
      {
        const auto VE   = static_cast<size_t>(Rexsy1InternalVariables::VE);
        const auto VC   = static_cast<size_t>(Rexsy1InternalVariables::VC);
        const auto XP   = static_cast<size_t>(Rexsy1InternalVariables::XP);
        const auto XI   = static_cast<size_t>(Rexsy1InternalVariables::XI);
        const auto XA   = static_cast<size_t>(Rexsy1InternalVariables::XA);
        const auto XV   = static_cast<size_t>(Rexsy1InternalVariables::XV);
        const auto X1   = static_cast<size_t>(Rexsy1InternalVariables::X1);
        const auto X2   = static_cast<size_t>(Rexsy1InternalVariables::X2);
        const auto XF   = static_cast<size_t>(Rexsy1InternalVariables::XF);
        const auto XFL  = static_cast<size_t>(Rexsy1InternalVariables::XFL);
        const auto FLIM = static_cast<size_t>(Rexsy1InternalVariables::FLIM);
        const auto VR   = static_cast<size_t>(Rexsy1InternalVariables::VR);
        const auto VP   = static_cast<size_t>(Rexsy1InternalVariables::VP);
        const auto IFE  = static_cast<size_t>(Rexsy1InternalVariables::IFE);
        const auto EFD  = static_cast<size_t>(Rexsy1InternalVariables::EFD);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Rexsy1: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT efd = static_cast<RealT>(y[EFD]);
        const RealT ec  = static_cast<RealT>(std::sqrt(Vr() * Vr() + Vi() * Vi()));

        if (auto port = ports_.in.template get<Rexsy1SignalInputs::ir>())
        {
          ir_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Rexsy1SignalInputs::ii>())
        {
          ii_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Rexsy1SignalInputs::ifd>())
        {
          ifd_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Rexsy1SignalInputs::vs>())
        {
          vs_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Rexsy1SignalInputs::vuel>())
        {
          vuel_set_ = static_cast<RealT>(port.readSignal());
          vuel_on_  = ONE<RealT>;
        }

        if (auto port = ports_.in.template get<Rexsy1SignalInputs::voel>())
        {
          voel_set_ = static_cast<RealT>(port.readSignal());
          voel_on_  = ONE<RealT>;
        }

        const RealT ir   = this->toComponentBase(static_cast<RealT>(ir_set_));
        const RealT ii   = this->toComponentBase(static_cast<RealT>(ii_set_));
        const RealT ifd  = static_cast<RealT>(ifd_set_);
        const RealT vs   = static_cast<RealT>(vs_set_);
        const RealT vuel = static_cast<RealT>(vuel_set_);
        const RealT voel = static_cast<RealT>(voel_set_);

        ret = std::isfinite(efd) && std::isfinite(ec) && std::isfinite(ir) && std::isfinite(ii) && std::isfinite(ifd) && std::isfinite(vs) && std::isfinite(vuel) && std::isfinite(voel);
        if (!ret)
        {
          Log::error() << "Rexsy1: initial values must be finite\n";
          return 1;
        }

        ret = ec > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Rexsy1: initial bus voltage must be nonzero\n";
          return 1;
        }

        ret = efd > ZERO<RealT> && ifd >= ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Rexsy1: initial field voltage must be positive and field current nonnegative\n";
          return 1;
        }

        const RealT ve   = rectifierSource(efd, Kc_ * ifd);
        const RealT ife  = Ke_ * ve + SB_ * Math::qramp(ve - SA_) + Kd_ * ifd;
        const RealT flim = (ONE<RealT> + lim_on_ * (ec - ONE<RealT>) ) * (Ke_ + Kd_ + SB_ * Math::qramp(ve - SA_) / ve);

        ret = flim > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Rexsy1: initial limit factor must be positive\n";
          return 1;
        }

        const RealT iterm = std::sqrt(ir * ir + ii * ii + ONE<RealT> - cmp_on_);

        ret = iterm > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Rexsy1: initial terminal current must be nonzero when Xc is nonzero\n";
          return 1;
        }

        const RealT vp = ife - cmp_on_ * Math::min(Xc_ * iterm, VcMax_);

        ret = vp > flim * VfMin_ && vp < flim * VfMax_;
        if (!ret)
        {
          Log::error() << "Rexsy1: initial bridge output is outside the limits\n";
          return 1;
        }

        const RealT xp            = inverseClamp(vp, flim * VfMin_, flim * VfMax_);
        RealT       current_error = ZERO<RealT>;
        if (Kii_ == ZERO<RealT>)
        {
          current_error = xp / Kip_;
        }
        const RealT ei = current_error;
        const RealT xi = xp - Kip_ * ei;
        const RealT vr = ei + Kh_ * ife;

        ret = vr > flim * Vrmin_ && vr < flim * Vrmax_;
        if (!ret)
        {
          Log::error() << "Rexsy1: initial voltage-regulator output is outside the limits\n";
          return 1;
        }

        const RealT xa            = inverseClamp(vr, flim * Vrmin_, flim * Vrmax_);
        const RealT x1            = xa;
        const RealT x2            = xa;
        RealT       voltage_error = ZERO<RealT>;
        if (Kvi_ == ZERO<RealT>)
        {
          voltage_error = xa / Kvp_;
        }
        const RealT verr = voltage_error;

        ret = std::abs(verr) < ViMax_;
        if (!ret)
        {
          Log::error() << "Rexsy1: initial voltage error is outside the limits\n";
          return 1;
        }

        const RealT xv  = xa - Kvp_ * verr;
        const RealT xf  = fb0_ * vr + fb1_ * ife + fb2_ * efd;
        const RealT xfl = ZERO<RealT>;
        const RealT vc  = ec;

        y[VE]   = ve;
        y[VC]   = vc;
        y[XP]   = xp;
        y[XI]   = xi;
        y[XA]   = xa;
        y[XV]   = xv;
        y[X1]   = x1;
        y[X2]   = x2;
        y[XF]   = xf;
        y[XFL]  = xfl;
        y[FLIM] = flim;
        y[VR]   = vr;
        y[VP]   = vp;
        y[IFE]  = ife;

        vref_set_ = inverseClamp(verr, -ViMax_, ViMax_) + vc - vs - vuel_on_ * vuel - voel_on_ * voel;
        if (auto port = ports_.in.template get<Rexsy1SignalInputs::vref>())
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
      int Rexsy1<scalar_type, index_type>::tagDifferentiable()
      {
        const auto VE  = static_cast<size_t>(Rexsy1InternalVariables::VE);
        const auto VC  = static_cast<size_t>(Rexsy1InternalVariables::VC);
        const auto XP  = static_cast<size_t>(Rexsy1InternalVariables::XP);
        const auto XI  = static_cast<size_t>(Rexsy1InternalVariables::XI);
        const auto XA  = static_cast<size_t>(Rexsy1InternalVariables::XA);
        const auto XV  = static_cast<size_t>(Rexsy1InternalVariables::XV);
        const auto X1  = static_cast<size_t>(Rexsy1InternalVariables::X1);
        const auto X2  = static_cast<size_t>(Rexsy1InternalVariables::X2);
        const auto XF  = static_cast<size_t>(Rexsy1InternalVariables::XF);
        const auto XFL = static_cast<size_t>(Rexsy1InternalVariables::XFL);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VE]  = true;
        tag_[VC]  = true;
        tag_[XP]  = true;
        tag_[XI]  = true;
        tag_[XA]  = true;
        tag_[XV]  = true;
        tag_[X1]  = true;
        tag_[X2]  = true;
        tag_[XF]  = true;
        tag_[XFL] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Rexsy1<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Rexsy1<scalar_type, index_type>::setSignalIndices()
      {
        const auto IR   = static_cast<size_t>(Rexsy1ExternalVariables::IR);
        const auto II   = static_cast<size_t>(Rexsy1ExternalVariables::II);
        const auto IFD  = static_cast<size_t>(Rexsy1ExternalVariables::IFD);
        const auto VREF = static_cast<size_t>(Rexsy1ExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Rexsy1ExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(Rexsy1ExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(Rexsy1ExternalVariables::VOEL);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Rexsy1SignalInputs::ir>())
        {
          ws_indices_[IR] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Rexsy1SignalInputs::ii>())
        {
          ws_indices_[II] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Rexsy1SignalInputs::ifd>())
        {
          ws_indices_[IFD] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Rexsy1SignalInputs::vref>())
        {
          ws_indices_[VREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Rexsy1SignalInputs::vs>())
        {
          ws_indices_[VS] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Rexsy1SignalInputs::vuel>())
        {
          ws_indices_[VUEL] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Rexsy1SignalInputs::voel>())
        {
          ws_indices_[VOEL] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Rexsy1<scalar_type, index_type>::evaluateResidual()
      {
        const auto IR   = static_cast<size_t>(Rexsy1ExternalVariables::IR);
        const auto II   = static_cast<size_t>(Rexsy1ExternalVariables::II);
        const auto IFD  = static_cast<size_t>(Rexsy1ExternalVariables::IFD);
        const auto VREF = static_cast<size_t>(Rexsy1ExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Rexsy1ExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(Rexsy1ExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(Rexsy1ExternalVariables::VOEL);

        auto* ws = ws_.getData();

        ws[IR]   = ir_set_;
        ws[II]   = ii_set_;
        ws[IFD]  = ifd_set_;
        ws[VREF] = vref_set_;
        ws[VS]   = vs_set_;
        ws[VUEL] = vuel_set_;
        ws[VOEL] = voel_set_;

        if (auto port = ports_.in.template get<Rexsy1SignalInputs::ir>())
        {
          ws[IR] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Rexsy1SignalInputs::ii>())
        {
          ws[II] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Rexsy1SignalInputs::ifd>())
        {
          ws[IFD] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Rexsy1SignalInputs::vref>())
        {
          ws[VREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Rexsy1SignalInputs::vs>())
        {
          ws[VS] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Rexsy1SignalInputs::vuel>())
        {
          ws[VUEL] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Rexsy1SignalInputs::voel>())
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
      const Model::VariableMonitorBase* Rexsy1<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Rexsy1<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto VE   = static_cast<size_t>(Rexsy1InternalVariables::VE);
        const auto VC   = static_cast<size_t>(Rexsy1InternalVariables::VC);
        const auto XP   = static_cast<size_t>(Rexsy1InternalVariables::XP);
        const auto XI   = static_cast<size_t>(Rexsy1InternalVariables::XI);
        const auto XA   = static_cast<size_t>(Rexsy1InternalVariables::XA);
        const auto XV   = static_cast<size_t>(Rexsy1InternalVariables::XV);
        const auto X1   = static_cast<size_t>(Rexsy1InternalVariables::X1);
        const auto X2   = static_cast<size_t>(Rexsy1InternalVariables::X2);
        const auto XF   = static_cast<size_t>(Rexsy1InternalVariables::XF);
        const auto XFL  = static_cast<size_t>(Rexsy1InternalVariables::XFL);
        const auto FLIM = static_cast<size_t>(Rexsy1InternalVariables::FLIM);
        const auto VR   = static_cast<size_t>(Rexsy1InternalVariables::VR);
        const auto VP   = static_cast<size_t>(Rexsy1InternalVariables::VP);
        const auto IFE  = static_cast<size_t>(Rexsy1InternalVariables::IFE);
        const auto EFD  = static_cast<size_t>(Rexsy1InternalVariables::EFD);

        const auto IR   = static_cast<size_t>(Rexsy1ExternalVariables::IR);
        const auto II   = static_cast<size_t>(Rexsy1ExternalVariables::II);
        const auto IFD  = static_cast<size_t>(Rexsy1ExternalVariables::IFD);
        const auto VREF = static_cast<size_t>(Rexsy1ExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Rexsy1ExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(Rexsy1ExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(Rexsy1ExternalVariables::VOEL);

        const ScalarT ve   = y[VE];
        const ScalarT vc   = y[VC];
        const ScalarT xp   = y[XP];
        const ScalarT xi   = y[XI];
        const ScalarT xa   = y[XA];
        const ScalarT xv   = y[XV];
        const ScalarT x1   = y[X1];
        const ScalarT x2   = y[X2];
        const ScalarT xf   = y[XF];
        const ScalarT xfl  = y[XFL];
        const ScalarT flim = y[FLIM];
        const ScalarT vr   = y[VR];
        const ScalarT vp   = y[VP];
        const ScalarT ife  = y[IFE];
        const ScalarT efd  = y[EFD];

        const ScalarT ve_dot  = yp[VE];
        const ScalarT vc_dot  = yp[VC];
        const ScalarT xp_dot  = yp[XP];
        const ScalarT xi_dot  = yp[XI];
        const ScalarT xa_dot  = yp[XA];
        const ScalarT xv_dot  = yp[XV];
        const ScalarT x1_dot  = yp[X1];
        const ScalarT x2_dot  = yp[X2];
        const ScalarT xf_dot  = yp[XF];
        const ScalarT xfl_dot = yp[XFL];

        const ScalarT ir   = this->toComponentBase(ws[IR]);
        const ScalarT ii   = this->toComponentBase(ws[II]);
        const ScalarT ifd  = ws[IFD];
        const ScalarT vref = ws[VREF];
        const ScalarT vs   = ws[VS];
        const ScalarT vuel = ws[VUEL];
        const ScalarT voel = ws[VOEL];

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);

        const ScalarT vfb   = fb0_ * vr + fb1_ * ife + fb2_ * efd;
        const ScalarT vw    = Kf_ / Tf_ * (vfb - xf);
        const ScalarT vf    = Math::leadlag(vw, xfl, Tf1_, Tf2_);
        const ScalarT verr  = Math::clamp(vref + vs + vuel_on_ * vuel + voel_on_ * voel - vc - vf, -ViMax_, ViMax_);
        const ScalarT upi   = Kvp_ * verr + xv;
        const ScalarT vl1   = Math::leadlag(upi, x1, Tc1_, Tb1_);
        const ScalarT vl2   = Math::leadlag(vl1, x2, Tc2_, Tb2_);
        const ScalarT ei    = vr - Kh_ * ife;
        const ScalarT iterm = std::sqrt(ir * ir + ii * ii + ONE<RealT> - cmp_on_);
        const ScalarT vcmp  = cmp_on_ * Math::min(Xc_ * iterm, VcMax_);

        f[VE]   = -ve_dot + awmin(ve, (vp + vcmp - ife) / Te_, ZERO<RealT>);
        f[VC]   = -vc_dot + (ec - vc) / Tr_;
        f[XP]   = -xp_dot + awmoving(xp, (Kip_ * ei + xi - xp) / Tp_, flim * VfMin_, flim * VfMax_);
        f[XI]   = -xi_dot + Kii_ * ei;
        f[XA]   = -xa_dot + awmoving(xa, (vl2 - xa) / Ta_, flim * Vrmin_, flim * Vrmax_);
        f[XV]   = -xv_dot + Kvi_ * verr;
        f[X1]   = -x1_dot + (upi - x1) / Tb1_;
        f[X2]   = -x2_dot + (vl1 - x2) / Tb2_;
        f[XF]   = -xf_dot + (vfb - xf) / Tf_;
        f[XFL]  = -xfl_dot + (vw - xfl) / Tf2_;
        f[FLIM] = -flim + (ONE<RealT> + lim_on_ * (ec - ONE<RealT>) ) * (Ke_ + Kd_ + SB_ * Math::qramp(ve - SA_) / ve);
        f[VR]   = -vr + Math::clamp(xa, flim * Vrmin_, flim * Vrmax_);
        f[VP]   = -vp + Math::clamp(xp, flim * VfMin_, flim * VfMax_);
        f[IFE]  = -ife + Ke_ * ve + SB_ * Math::qramp(ve - SA_) + Kd_ * ifd;
        f[EFD]  = -efd + ve * rectifier(Kc_ * ifd / ve);

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Smooth anti-windup derivative above a fixed lower bound
       *
       * @param[in] x State limited from below.
       * @param[in] f Unconstrained derivative of @p x.
       * @param[in] xmin Fixed lower bound on @p x.
       * @return Anti-windup-limited derivative.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Rexsy1<scalar_type, index_type>::awmin(ScalarT x, ScalarT f, RealT xmin)
      {
        const ScalarT above = Math::above(x, xmin);
        return (above + (ONE<RealT> - above) * Math::sigmoid(f)) * f;
      }

      /**
       * @brief Smooth anti-windup derivative between moving limits
       *
       * @param[in] x Limited state.
       * @param[in] f Unconstrained derivative of @p x.
       * @param[in] lower Lower limit.
       * @param[in] upper Upper limit.
       * @return Anti-windup-limited derivative.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Rexsy1<scalar_type, index_type>::awmoving(ScalarT x, ScalarT f, ScalarT lower, ScalarT upper)
      {
        const ScalarT above = Math::above(x - lower, ZERO<RealT>);
        const ScalarT below = Math::below(x - upper, ZERO<RealT>);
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
      __attribute__((always_inline)) inline scalar_type Rexsy1<scalar_type, index_type>::rectifier(ScalarT in)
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
      typename Rexsy1<scalar_type, index_type>::RealT Rexsy1<scalar_type, index_type>::bisect(RealT a, RealT b, FuncT residual)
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
      typename Rexsy1<scalar_type, index_type>::RealT Rexsy1<scalar_type, index_type>::rectifierSource(RealT target, RealT drop) const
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
      typename Rexsy1<scalar_type, index_type>::RealT Rexsy1<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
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
      void Rexsy1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Rexsy1");

        mva_   = reader.readReal(Params::mva).value_or(mva_);
        Tr_    = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Kvp_   = reader.readReal(Params::Kvp).value_or(Kvp_);
        Kvi_   = reader.readReal(Params::Kvi).value_or(Kvi_);
        ViMax_ = reader.readReal(Params::ViMax).value_or(ViMax_);
        Ta_    = reader.readNonNegative(Params::Ta).value_or(Ta_);
        Tb1_   = reader.readNonNegative(Params::Tb1).value_or(Tb1_);
        Tc1_   = reader.readNonNegative(Params::Tc1).value_or(Tc1_);
        Tb2_   = reader.readNonNegative(Params::Tb2).value_or(Tb2_);
        Tc2_   = reader.readNonNegative(Params::Tc2).value_or(Tc2_);
        Vrmax_ = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_ = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Kf_    = reader.readReal(Params::Kf).value_or(Kf_);
        Tf_    = reader.readNonNegative(Params::Tf).value_or(Tf_);
        Tf1_   = reader.readNonNegative(Params::Tf1).value_or(Tf1_);
        Tf2_   = reader.readNonNegative(Params::Tf2).value_or(Tf2_);
        Fbf_   = reader.readInteger(Params::Fbf).value_or(Fbf_);
        Kip_   = reader.readReal(Params::Kip).value_or(Kip_);
        Kii_   = reader.readReal(Params::Kii).value_or(Kii_);
        Tp_    = reader.readNonNegative(Params::Tp).value_or(Tp_);
        VfMax_ = reader.readReal(Params::VfMax).value_or(VfMax_);
        VfMin_ = reader.readReal(Params::VfMin).value_or(VfMin_);
        Kh_    = reader.readReal(Params::Kh).value_or(Kh_);
        Ke_    = reader.readReal(Params::Ke).value_or(Ke_);
        Te_    = reader.readNonNegative(Params::Te).value_or(Te_);
        Kc_    = reader.readNonNegative(Params::Kc).value_or(Kc_);
        Kd_    = reader.readReal(Params::Kd).value_or(Kd_);
        E1_    = reader.readReal(Params::E1).value_or(E1_);
        SE1_   = reader.readReal(Params::SE1).value_or(SE1_);
        E2_    = reader.readReal(Params::E2).value_or(E2_);
        SE2_   = reader.readReal(Params::SE2).value_or(SE2_);
        Flimf_ = reader.readBool(Params::Flimf).value_or(Flimf_);
        Xc_    = reader.readNonNegative(Params::Xc).value_or(Xc_);
        VcMax_ = reader.readNonNegative(Params::VcMax).value_or(VcMax_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Rexsy1<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[static_cast<size_t>(Rexsy1InternalVariables::EFD)]; });
        monitor_->set(Variable::ve, [this]
                      { return y_.getData()[static_cast<size_t>(Rexsy1InternalVariables::VE)]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[static_cast<size_t>(Rexsy1InternalVariables::VR)]; });
        monitor_->set(Variable::ife, [this]
                      { return y_.getData()[static_cast<size_t>(Rexsy1InternalVariables::IFE)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Rexsy1<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Rexsy1: Tr, Ta, Tb1, Tb2, Tf, Tf2, Tp, and Te below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Rexsy1<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tr_ < TIME_CONSTANT_MINIMUM || Ta_ < TIME_CONSTANT_MINIMUM || Tb1_ < TIME_CONSTANT_MINIMUM || Tb2_ < TIME_CONSTANT_MINIMUM || Tf_ < TIME_CONSTANT_MINIMUM || Tf2_ < TIME_CONSTANT_MINIMUM || Tp_ < TIME_CONSTANT_MINIMUM || Te_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tr_  = std::max(Tr_, TIME_CONSTANT_MINIMUM);
        Ta_  = std::max(Ta_, TIME_CONSTANT_MINIMUM);
        Tb1_ = std::max(Tb1_, TIME_CONSTANT_MINIMUM);
        Tb2_ = std::max(Tb2_, TIME_CONSTANT_MINIMUM);
        Tf_  = std::max(Tf_, TIME_CONSTANT_MINIMUM);
        Tf2_ = std::max(Tf2_, TIME_CONSTANT_MINIMUM);
        Tp_  = std::max(Tp_, TIME_CONSTANT_MINIMUM);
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

        if (Fbf_ == static_cast<IdxT>(0))
        {
          fb0_ = ONE<RealT>;
        }
        if (Fbf_ == static_cast<IdxT>(1))
        {
          fb1_ = ONE<RealT>;
        }
        if (Fbf_ == static_cast<IdxT>(2))
        {
          fb2_ = ONE<RealT>;
        }
        if (Flimf_)
        {
          lim_on_ = ONE<RealT>;
        }
        if (Xc_ > ZERO<RealT>)
        {
          cmp_on_ = ONE<RealT>;
        }
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Rexsy1<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Rexsy1<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
