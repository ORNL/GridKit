/**
 * @file CelinImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the CELIN exciter model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/CELIN/Celin.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/CELIN/CelinData.hpp>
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
       * @brief Construct a CELIN exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Celin<scalar_type, index_type>::Celin(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<CelinInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Celin<scalar_type, index_type>::~Celin()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Celin<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Celin<scalar_type, index_type>::allocate()
      {
        const auto EFD = static_cast<size_t>(CelinInternalVariables::EFD);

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

        const auto signal_size = Utilities::enum_size<CelinExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<CelinSignalOutputs::efd>())
        {
          port.link(&y[EFD], &(this->getVariableIndex(static_cast<IdxT>(EFD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the CELIN configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Celin<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Celin");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(K2_ == ZERO<RealT> && K12_ == ZERO<RealT>, "K2 and K12 must be 0, because the stabilizer block F(s) is not defined");
        checks.check(Psslim_ >= ZERO<RealT>, "Psslim must be nonnegative");
        checks.check(NomEFD_ > ZERO<RealT>, "NomEFD must be positive");
        checks.check(K1_ > ZERO<RealT>, "K1 must be positive");
        checks.check(KIEC_ > ZERO<RealT>, "KIEC must be positive");
        checks.check(K21_ > ZERO<RealT>, "K21 must be positive");
        checks.check(KETB_ > ZERO<RealT>, "KETB must be positive");
        checks.check(LIMMIN_PID1_ < LIMMAX_PID1_, "LIMMIN_PID1 must be less than LIMMAX_PID1");
        checks.check(Upmin_ < Upmax_, "Upmin must be less than Upmax");
        checks.check(Iefmin_ < Iefmax1_, "Iefmin must be less than Iefmax1");
        checks.check(Iefmax2_ > ZERO<RealT>, "Iefmax2 must be positive");
        checks.check(K3_ > ZERO<RealT> || T13_ > ZERO<RealT>, "K3 must be positive when T13 is 0");
        checks.check(K4_ > ZERO<RealT> || T14_ > ZERO<RealT>, "K4 must be positive when T14 is 0");
        checks.check((Alpha_ == ZERO<RealT> && Beta_ == ZERO<RealT>) || (ports_.in.template get<CelinSignalInputs::ir>().connected() && ports_.in.template get<CelinSignalInputs::ii>().connected()), "ir and ii signals are required when Alpha or Beta is nonzero");

        const bool sb_disabled = SE1_ == ZERO<RealT> && SE2_ == ZERO<RealT>;
        const bool sb_ordered  = (E2_ > E1_ && SE2_ > SE1_) || (E2_ < E1_ && SE2_ < SE1_);
        checks.check(SE1_ >= ZERO<RealT> && SE2_ >= ZERO<RealT>, "SE1 and SE2 must be non-negative");
        checks.check(sb_disabled || (E1_ > ZERO<RealT> && E2_ > ZERO<RealT> && sb_ordered), "E1/E2 must be positive and ordered consistently with SE1/SE2");
        checks.check(ports_.out.template get<CelinSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        auto check_attached_signal = [&]<CelinSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<CelinSignalInputs::ir>("ir");
        check_attached_signal.template operator()<CelinSignalInputs::ii>("ii");
        check_attached_signal.template operator()<CelinSignalInputs::vref>("vref");
        check_attached_signal.template operator()<CelinSignalInputs::vs>("vs");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Celin<scalar_type, index_type>::initialize()
      {
        const auto E     = static_cast<size_t>(CelinInternalVariables::E);
        const auto VC    = static_cast<size_t>(CelinInternalVariables::VC);
        const auto XW    = static_cast<size_t>(CelinInternalVariables::XW);
        const auto XB    = static_cast<size_t>(CelinInternalVariables::XB);
        const auto XD    = static_cast<size_t>(CelinInternalVariables::XD);
        const auto XI    = static_cast<size_t>(CelinInternalVariables::XI);
        const auto XE    = static_cast<size_t>(CelinInternalVariables::XE);
        const auto XMIN  = static_cast<size_t>(CelinInternalVariables::XMIN);
        const auto XMAX  = static_cast<size_t>(CelinInternalVariables::XMAX);
        const auto IEF   = static_cast<size_t>(CelinInternalVariables::IEF);
        const auto UREG  = static_cast<size_t>(CelinInternalVariables::UREG);
        const auto IEREF = static_cast<size_t>(CelinInternalVariables::IEREF);
        const auto VR    = static_cast<size_t>(CelinInternalVariables::VR);
        const auto UE    = static_cast<size_t>(CelinInternalVariables::UE);
        const auto IE    = static_cast<size_t>(CelinInternalVariables::IE);
        const auto EFD   = static_cast<size_t>(CelinInternalVariables::EFD);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Celin: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT efd = static_cast<RealT>(y[EFD]);
        const RealT vtr = static_cast<RealT>(Vr());
        const RealT vti = static_cast<RealT>(Vi());
        const RealT ec  = std::sqrt(vtr * vtr + vti * vti);

        if (auto port = ports_.in.template get<CelinSignalInputs::ir>())
        {
          ir_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<CelinSignalInputs::ii>())
        {
          ii_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<CelinSignalInputs::vs>())
        {
          vs_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT ir = this->toComponentBase(static_cast<RealT>(ir_set_));
        const RealT ii = this->toComponentBase(static_cast<RealT>(ii_set_));
        const RealT vs = static_cast<RealT>(vs_set_);

        ret = std::isfinite(efd) && std::isfinite(ec) && std::isfinite(ir) && std::isfinite(ii) && std::isfinite(vs);
        if (!ret)
        {
          Log::error() << "Celin: initial values must be finite\n";
          return 1;
        }

        ret = ec > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Celin: initial bus voltage must be nonzero\n";
          return 1;
        }

        const RealT e   = efd / NomEFD_;
        const RealT ie  = KE2_ * e + SB_ * Math::qramp(e - SA_);
        const RealT ief = ie;

        ret = ief > Iefmin_ && ief < Iefmax1_;
        if (!ret)
        {
          Log::error() << "Celin: initial exciter field current is outside the limits\n";
          return 1;
        }

        const RealT ue = (ONE<RealT> + Xp_) * ie;

        ret = ue > ec * Upmin_ && ue < ec * Upmax_;
        if (!ret)
        {
          Log::error() << "Celin: initial exciter supply voltage is outside the limits\n";
          return 1;
        }

        const RealT xe = inverseClamp(ue, ec * Upmin_, ec * Upmax_);
        const RealT vr = xe / KETB_;

        ret = vr > Upmin_ && vr < Upmax_;
        if (!ret)
        {
          Log::error() << "Celin: initial field-current regulator output is outside the limits\n";
          return 1;
        }

        // Distance beyond a limit at which the smooth limiter is closed to rounding
        const RealT closed  = static_cast<RealT>(36.0) / Math::MU<RealT>;
        RealT       minimum = ZERO<RealT>;
        RealT       maximum = ZERO<RealT>;
        if (T13_ > ZERO<RealT>)
        {
          minimum = -closed;
        }
        if (T14_ > ZERO<RealT>)
        {
          maximum = closed;
        }
        const RealT xmin  = minimum;
        const RealT xmax  = maximum;
        const RealT imin  = Math::clamp(K3_ * (Iefmin_ - ief) + xmin, ZERO<RealT>, limit_);
        const RealT imax  = Math::clamp(K4_ * (Iefmax1_ - ief) + xmax, -limit_, ZERO<RealT>);
        const RealT ieref = inverseClamp(vr, Upmin_, Upmax_) / K21_ + ief - imin - imax;

        ret = ieref > LIMMIN_PID1_ && ieref < LIMMAX_PID1_;
        if (!ret)
        {
          Log::error() << "Celin: initial field-current reference is outside the limits\n";
          return 1;
        }

        const RealT deriv    = Math::clamp(ZERO<RealT>, LIMMIN_PID1_, LIMMAX_PID1_);
        const RealT usum     = inverseClamp(ieref, LIMMIN_PID1_, LIMMAX_PID1_) - deriv;
        RealT       integral = usum;
        if (T11_ == ZERO<RealT>)
        {
          integral = ZERO<RealT>;
        }
        const RealT xi   = integral;
        const RealT ureg = usum - integral;

        ret = xi >= ZERO<RealT> && xi <= Iefmax2_;
        if (!ret)
        {
          Log::error() << "Celin: initial voltage-regulator integrator output is outside the limits\n";
          return 1;
        }

        ret = std::abs(ureg) < TWO<RealT> * KIEC_;
        if (!ret)
        {
          Log::error() << "Celin: initial voltage-regulator input is outside the limits\n";
          return 1;
        }

        const RealT xd = ureg;
        const RealT vc = ec;
        const RealT xw = (vtr * ir + vti * ii) / ec;
        const RealT xb = (vti * ir - vtr * ii) / ec;
        const RealT ev = inverseClamp(ureg, -TWO<RealT> * KIEC_, TWO<RealT> * KIEC_) / K1_;

        y[E]     = e;
        y[VC]    = vc;
        y[XW]    = xw;
        y[XB]    = xb;
        y[XD]    = xd;
        y[XI]    = xi;
        y[XE]    = xe;
        y[XMIN]  = xmin;
        y[XMAX]  = xmax;
        y[IEF]   = ief;
        y[UREG]  = ureg;
        y[IEREF] = ieref;
        y[VR]    = vr;
        y[UE]    = ue;
        y[IE]    = ie;

        vref_set_ = ev + vc - Alpha_ * xw - Beta_ * xb - Math::clamp(vs, -Psslim_, Psslim_);
        if (auto port = ports_.in.template get<CelinSignalInputs::vref>())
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
      int Celin<scalar_type, index_type>::tagDifferentiable()
      {
        const auto E    = static_cast<size_t>(CelinInternalVariables::E);
        const auto VC   = static_cast<size_t>(CelinInternalVariables::VC);
        const auto XW   = static_cast<size_t>(CelinInternalVariables::XW);
        const auto XB   = static_cast<size_t>(CelinInternalVariables::XB);
        const auto XD   = static_cast<size_t>(CelinInternalVariables::XD);
        const auto XI   = static_cast<size_t>(CelinInternalVariables::XI);
        const auto XE   = static_cast<size_t>(CelinInternalVariables::XE);
        const auto XMIN = static_cast<size_t>(CelinInternalVariables::XMIN);
        const auto XMAX = static_cast<size_t>(CelinInternalVariables::XMAX);
        const auto IEF  = static_cast<size_t>(CelinInternalVariables::IEF);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[E]    = true;
        tag_[VC]   = true;
        tag_[XW]   = true;
        tag_[XB]   = true;
        tag_[XD]   = true;
        tag_[XI]   = true;
        tag_[XE]   = true;
        tag_[XMIN] = true;
        tag_[XMAX] = true;
        tag_[IEF]  = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Celin<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Celin<scalar_type, index_type>::setSignalIndices()
      {
        const auto IR   = static_cast<size_t>(CelinExternalVariables::IR);
        const auto II   = static_cast<size_t>(CelinExternalVariables::II);
        const auto VREF = static_cast<size_t>(CelinExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(CelinExternalVariables::VS);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<CelinSignalInputs::ir>())
        {
          ws_indices_[IR] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<CelinSignalInputs::ii>())
        {
          ws_indices_[II] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<CelinSignalInputs::vref>())
        {
          ws_indices_[VREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<CelinSignalInputs::vs>())
        {
          ws_indices_[VS] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Celin<scalar_type, index_type>::evaluateResidual()
      {
        const auto IR   = static_cast<size_t>(CelinExternalVariables::IR);
        const auto II   = static_cast<size_t>(CelinExternalVariables::II);
        const auto VREF = static_cast<size_t>(CelinExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(CelinExternalVariables::VS);

        auto* ws = ws_.getData();

        ws[IR]   = ir_set_;
        ws[II]   = ii_set_;
        ws[VREF] = vref_set_;
        ws[VS]   = vs_set_;

        if (auto port = ports_.in.template get<CelinSignalInputs::ir>())
        {
          ws[IR] = port.readSignal();
        }
        if (auto port = ports_.in.template get<CelinSignalInputs::ii>())
        {
          ws[II] = port.readSignal();
        }
        if (auto port = ports_.in.template get<CelinSignalInputs::vref>())
        {
          ws[VREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<CelinSignalInputs::vs>())
        {
          ws[VS] = port.readSignal();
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
      const Model::VariableMonitorBase* Celin<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Celin<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto E     = static_cast<size_t>(CelinInternalVariables::E);
        const auto VC    = static_cast<size_t>(CelinInternalVariables::VC);
        const auto XW    = static_cast<size_t>(CelinInternalVariables::XW);
        const auto XB    = static_cast<size_t>(CelinInternalVariables::XB);
        const auto XD    = static_cast<size_t>(CelinInternalVariables::XD);
        const auto XI    = static_cast<size_t>(CelinInternalVariables::XI);
        const auto XE    = static_cast<size_t>(CelinInternalVariables::XE);
        const auto XMIN  = static_cast<size_t>(CelinInternalVariables::XMIN);
        const auto XMAX  = static_cast<size_t>(CelinInternalVariables::XMAX);
        const auto IEF   = static_cast<size_t>(CelinInternalVariables::IEF);
        const auto UREG  = static_cast<size_t>(CelinInternalVariables::UREG);
        const auto IEREF = static_cast<size_t>(CelinInternalVariables::IEREF);
        const auto VR    = static_cast<size_t>(CelinInternalVariables::VR);
        const auto UE    = static_cast<size_t>(CelinInternalVariables::UE);
        const auto IE    = static_cast<size_t>(CelinInternalVariables::IE);
        const auto EFD   = static_cast<size_t>(CelinInternalVariables::EFD);

        const auto IR   = static_cast<size_t>(CelinExternalVariables::IR);
        const auto II   = static_cast<size_t>(CelinExternalVariables::II);
        const auto VREF = static_cast<size_t>(CelinExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(CelinExternalVariables::VS);

        const ScalarT e     = y[E];
        const ScalarT vc    = y[VC];
        const ScalarT xw    = y[XW];
        const ScalarT xb    = y[XB];
        const ScalarT xd    = y[XD];
        const ScalarT xi    = y[XI];
        const ScalarT xe    = y[XE];
        const ScalarT xmin  = y[XMIN];
        const ScalarT xmax  = y[XMAX];
        const ScalarT ief   = y[IEF];
        const ScalarT ureg  = y[UREG];
        const ScalarT ieref = y[IEREF];
        const ScalarT vr    = y[VR];
        const ScalarT ue    = y[UE];
        const ScalarT ie    = y[IE];
        const ScalarT efd   = y[EFD];

        const ScalarT e_dot    = yp[E];
        const ScalarT vc_dot   = yp[VC];
        const ScalarT xw_dot   = yp[XW];
        const ScalarT xb_dot   = yp[XB];
        const ScalarT xd_dot   = yp[XD];
        const ScalarT xi_dot   = yp[XI];
        const ScalarT xe_dot   = yp[XE];
        const ScalarT xmin_dot = yp[XMIN];
        const ScalarT xmax_dot = yp[XMAX];
        const ScalarT ief_dot  = yp[IEF];

        const ScalarT ir   = this->toComponentBase(ws[IR]);
        const ScalarT ii   = this->toComponentBase(ws[II]);
        const ScalarT vref = ws[VREF];
        const ScalarT vs   = ws[VS];

        const ScalarT ec  = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);
        const ScalarT vtr = wb[0];
        const ScalarT vti = wb[1];

        const ScalarT vss   = Math::clamp(vs, -Psslim_, Psslim_);
        const ScalarT ev    = vref + vss + Alpha_ * xw + Beta_ * xb - vc;
        const ScalarT deriv = Math::clamp(KD1_ / TB1_ * (ureg - xd), LIMMIN_PID1_, LIMMAX_PID1_);
        const ScalarT emin  = Iefmin_ - ief;
        const ScalarT emax  = Iefmax1_ - ief;
        const ScalarT imin  = Math::clamp(K3_ * emin + xmin, ZERO<RealT>, limit_);
        const ScalarT imax  = Math::clamp(K4_ * emax + xmax, -limit_, ZERO<RealT>);

        f[E]     = -e_dot + (ue - Xp_ * ie - ie) / TE2_;
        f[VC]    = -vc_dot + (ec - vc) / TR1_;
        f[XW]    = -xw_dot + ((vtr * ir + vti * ii) / ec - xw) / TR2_;
        f[XB]    = -xb_dot + ((vti * ir - vtr * ii) / ec - xb) / TR3_;
        f[XD]    = -xd_dot + (ureg - xd) / TB1_;
        f[XI]    = -xi_dot + Math::antiwindup(xi, K11i_ * ureg, ZERO<RealT>, Iefmax2_);
        f[XE]    = -xe_dot + awmoving(xe, (KETB_ * vr - xe) / TE_, ec * Upmin_, ec * Upmax_);
        f[XMIN]  = -xmin_dot + Math::antiwindup(xmin, K13i_ * emin, ZERO<RealT>, limit_);
        f[XMAX]  = -xmax_dot + Math::antiwindup(xmax, K14i_ * emax, -limit_, ZERO<RealT>);
        f[IEF]   = -ief_dot + (ie - ief) / TR4_;
        f[UREG]  = -ureg + Math::clamp(K1_ * ev, -TWO<RealT> * KIEC_, TWO<RealT> * KIEC_);
        f[IEREF] = -ieref + Math::clamp(ureg + deriv + xi, LIMMIN_PID1_, LIMMAX_PID1_);
        f[VR]    = -vr + Math::clamp(K21_ * (ieref - ief + imin + imax), Upmin_, Upmax_);
        f[UE]    = -ue + Math::clamp(xe, ec * Upmin_, ec * Upmax_);
        f[IE]    = -ie + KE2_ * e + SB_ * Math::qramp(e - SA_);
        f[EFD]   = -efd + NomEFD_ * e;

        return 0;
      }

      //
      //  Private methods
      //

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
      __attribute__((always_inline)) inline scalar_type Celin<scalar_type, index_type>::awmoving(ScalarT x, ScalarT f, ScalarT lower, ScalarT upper)
      {
        const ScalarT above = Math::above(x - lower, ZERO<RealT>);
        const ScalarT below = Math::below(x - upper, ZERO<RealT>);
        return (above * below + (ONE<RealT> - below) * Math::sigmoid(-f) + (ONE<RealT> - above) * Math::sigmoid(f)) * f;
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
      typename Celin<scalar_type, index_type>::RealT Celin<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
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
      void Celin<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Celin");

        mva_         = reader.readReal(Params::mva).value_or(mva_);
        TR1_         = reader.readNonNegative(Params::TR1).value_or(TR1_);
        TR2_         = reader.readNonNegative(Params::TR2).value_or(TR2_);
        TR3_         = reader.readNonNegative(Params::TR3).value_or(TR3_);
        Alpha_       = reader.readReal(Params::Alpha).value_or(Alpha_);
        Beta_        = reader.readReal(Params::Beta).value_or(Beta_);
        TE2_         = reader.readNonNegative(Params::TE2).value_or(TE2_);
        NomEFD_      = reader.readReal(Params::NomEFD).value_or(NomEFD_);
        KE2_         = reader.readReal(Params::KE2).value_or(KE2_);
        TR4_         = reader.readNonNegative(Params::TR4).value_or(TR4_);
        K12_         = reader.readReal(Params::K12).value_or(K12_);
        K2_          = reader.readReal(Params::K2).value_or(K2_);
        Psslim_      = reader.readReal(Params::Psslim).value_or(Psslim_);
        K1_          = reader.readReal(Params::K1).value_or(K1_);
        KIEC_        = reader.readReal(Params::KIEC).value_or(KIEC_);
        KD1_         = reader.readReal(Params::KD1).value_or(KD1_);
        TB1_         = reader.readNonNegative(Params::TB1).value_or(TB1_);
        T11_         = reader.readNonNegative(Params::T11).value_or(T11_);
        LIMMAX_PID1_ = reader.readReal(Params::LIMMAX_PID1).value_or(LIMMAX_PID1_);
        LIMMIN_PID1_ = reader.readReal(Params::LIMMIN_PID1).value_or(LIMMIN_PID1_);
        K21_         = reader.readReal(Params::K21).value_or(K21_);
        Upmax_       = reader.readReal(Params::Upmax).value_or(Upmax_);
        Upmin_       = reader.readReal(Params::Upmin).value_or(Upmin_);
        K3_          = reader.readNonNegative(Params::K3).value_or(K3_);
        T13_         = reader.readNonNegative(Params::T13).value_or(T13_);
        K4_          = reader.readNonNegative(Params::K4).value_or(K4_);
        T14_         = reader.readNonNegative(Params::T14).value_or(T14_);
        KETB_        = reader.readReal(Params::KETB).value_or(KETB_);
        TE_          = reader.readNonNegative(Params::TE).value_or(TE_);
        Xp_          = reader.readNonNegative(Params::Xp).value_or(Xp_);
        Iefmax1_     = reader.readReal(Params::Iefmax1).value_or(Iefmax1_);
        Iefmax2_     = reader.readReal(Params::Iefmax2).value_or(Iefmax2_);
        Iefmin_      = reader.readReal(Params::Iefmin).value_or(Iefmin_);
        E1_          = reader.readReal(Params::E1).value_or(E1_);
        SE1_         = reader.readReal(Params::SE1).value_or(SE1_);
        E2_          = reader.readReal(Params::E2).value_or(E2_);
        SE2_         = reader.readReal(Params::SE2).value_or(SE2_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Celin<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[static_cast<size_t>(CelinInternalVariables::EFD)]; });
        monitor_->set(Variable::ie, [this]
                      { return y_.getData()[static_cast<size_t>(CelinInternalVariables::IE)]; });
        monitor_->set(Variable::ieref, [this]
                      { return y_.getData()[static_cast<size_t>(CelinInternalVariables::IEREF)]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[static_cast<size_t>(CelinInternalVariables::VR)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Celin<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Celin: TR1, TR2, TR3, TE2, TR4, TB1, and TE below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Celin<scalar_type, index_type>::setDerivedParameters()
      {
        if (TR1_ < TIME_CONSTANT_MINIMUM || TR2_ < TIME_CONSTANT_MINIMUM || TR3_ < TIME_CONSTANT_MINIMUM || TE2_ < TIME_CONSTANT_MINIMUM || TR4_ < TIME_CONSTANT_MINIMUM || TB1_ < TIME_CONSTANT_MINIMUM || TE_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        TR1_ = std::max(TR1_, TIME_CONSTANT_MINIMUM);
        TR2_ = std::max(TR2_, TIME_CONSTANT_MINIMUM);
        TR3_ = std::max(TR3_, TIME_CONSTANT_MINIMUM);
        TE2_ = std::max(TE2_, TIME_CONSTANT_MINIMUM);
        TR4_ = std::max(TR4_, TIME_CONSTANT_MINIMUM);
        TB1_ = std::max(TB1_, TIME_CONSTANT_MINIMUM);
        TE_  = std::max(TE_, TIME_CONSTANT_MINIMUM);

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

        if (T11_ > ZERO<RealT>)
        {
          K11i_ = ONE<RealT> / T11_;
        }
        if (T13_ > ZERO<RealT>)
        {
          K13i_ = ONE<RealT> / T13_;
        }
        if (T14_ > ZERO<RealT>)
        {
          K14i_ = ONE<RealT> / T14_;
        }
        limit_ = static_cast<RealT>(3.56) * KIEC_;
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Celin<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Celin<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
