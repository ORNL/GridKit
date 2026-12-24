/**
 * @file Esst4bImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the ESST4B exciter model.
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
#include <GridKit/Model/PhasorDynamics/Exciter/ESST4B/Esst4b.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESST4B/Esst4bData.hpp>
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
       * @brief Construct a ESST4B exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Esst4b<scalar_type, index_type>::Esst4b(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Esst4bInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Esst4b<scalar_type, index_type>::~Esst4b()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Esst4b<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Esst4b<scalar_type, index_type>::allocate()
      {
        const auto EFD = static_cast<size_t>(Esst4bInternalVariables::EFD);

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

        const auto signal_size = Utilities::enum_size<Esst4bExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Esst4bSignalOutputs::efd>())
        {
          port.link(&y[EFD], &(this->getVariableIndex(static_cast<IdxT>(EFD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the ESST4B configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Esst4b<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Esst4b");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Kpr_ != ZERO<RealT> || Kir_ != ZERO<RealT>, "Kpr and Kir must not both be zero");
        checks.check(Kpm_ != ZERO<RealT> || Kim_ != ZERO<RealT>, "Kpm and Kim must not both be zero");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(VmMin_ < VmMax_, "VmMin must be less than VmMax");
        checks.check(VgMax_ >= ZERO<RealT>, "VgMax must be nonnegative");
        checks.check(Kp_ + Ki_ > ZERO<RealT>, "Kp and Ki must not both be zero");
        checks.check(VbMax_ > ZERO<RealT>, "VbMax must be positive");
        checks.check((ki_re_ == ZERO<RealT> && ki_im_ == ZERO<RealT>) || (ports_.in.template get<Esst4bSignalInputs::ir>().connected() && ports_.in.template get<Esst4bSignalInputs::ii>().connected()), "ir and ii signals are required when Ki or Kp and Xl are nonzero");
        checks.check(Kc_ == ZERO<RealT> || ports_.in.template get<Esst4bSignalInputs::ifd>().connected(), "ifd signal is required when Kc is nonzero");
        checks.check(ports_.out.template get<Esst4bSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        auto check_attached_signal = [&]<Esst4bSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Esst4bSignalInputs::vref>("vref");
        check_attached_signal.template operator()<Esst4bSignalInputs::vuel>("vuel");
        check_attached_signal.template operator()<Esst4bSignalInputs::vs>("vs");
        check_attached_signal.template operator()<Esst4bSignalInputs::voel>("voel");
        check_attached_signal.template operator()<Esst4bSignalInputs::ir>("ir");
        check_attached_signal.template operator()<Esst4bSignalInputs::ii>("ii");
        check_attached_signal.template operator()<Esst4bSignalInputs::ifd>("ifd");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Esst4b<scalar_type, index_type>::initialize()
      {
        const auto XM  = static_cast<size_t>(Esst4bInternalVariables::XM);
        const auto VC  = static_cast<size_t>(Esst4bInternalVariables::VC);
        const auto VA  = static_cast<size_t>(Esst4bInternalVariables::VA);
        const auto XR  = static_cast<size_t>(Esst4bInternalVariables::XR);
        const auto VR  = static_cast<size_t>(Esst4bInternalVariables::VR);
        const auto VG  = static_cast<size_t>(Esst4bInternalVariables::VG);
        const auto VM  = static_cast<size_t>(Esst4bInternalVariables::VM);
        const auto VLV = static_cast<size_t>(Esst4bInternalVariables::VLV);
        const auto VE  = static_cast<size_t>(Esst4bInternalVariables::VE);
        const auto IN  = static_cast<size_t>(Esst4bInternalVariables::IN);
        const auto FEX = static_cast<size_t>(Esst4bInternalVariables::FEX);
        const auto VB  = static_cast<size_t>(Esst4bInternalVariables::VB);
        const auto EFD = static_cast<size_t>(Esst4bInternalVariables::EFD);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Esst4b: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT efd = static_cast<RealT>(y[EFD]);
        const RealT vtr = static_cast<RealT>(Vr());
        const RealT vti = static_cast<RealT>(Vi());
        const RealT ec  = std::sqrt(vtr * vtr + vti * vti);

        if (auto port = ports_.in.template get<Esst4bSignalInputs::vuel>())
        {
          vuel_set_ = static_cast<RealT>(port.readSignal());
          vuel_on_  = ONE<RealT>;
        }

        if (auto port = ports_.in.template get<Esst4bSignalInputs::vs>())
        {
          vs_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Esst4bSignalInputs::voel>())
        {
          voel_set_ = static_cast<RealT>(port.readSignal());
          voel_on_  = ONE<RealT>;
        }

        if (auto port = ports_.in.template get<Esst4bSignalInputs::ir>())
        {
          ir_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Esst4bSignalInputs::ii>())
        {
          ii_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Esst4bSignalInputs::ifd>())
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
          Log::error() << "Esst4b: initial values must be finite\n";
          return 1;
        }

        ret = ec > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Esst4b: initial bus voltage must be nonzero\n";
          return 1;
        }

        const RealT ver = kp_re_ * vtr - kp_im_ * vti - ki_re_ * ii - ki_im_ * ir;
        const RealT vei = kp_re_ * vti + kp_im_ * vtr + ki_re_ * ir - ki_im_ * ii;
        const RealT ve  = std::sqrt(ver * ver + vei * vei);
        const RealT in  = Kc_ * ifd / ve;
        const RealT fex = static_cast<RealT>(rectifier(static_cast<ScalarT>(in)));
        const RealT vb  = Math::min(ve * fex, VbMax_);

        ret = vb > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Esst4b: initial rectified source voltage must be positive\n";
          return 1;
        }

        const RealT vlv = efd / vb;

        ret = voel_on_ == ZERO<RealT> || vlv < voel;
        if (!ret)
        {
          Log::error() << "Esst4b: over-excitation limiter gate is active at initialization\n";
          return 1;
        }

        const RealT vm = inverseMin(vlv, voel, voel_on_);

        ret = vm > VmMin_ && vm < VmMax_;
        if (!ret)
        {
          Log::error() << "Esst4b: initial inner regulator output is outside the limits\n";
          return 1;
        }

        const RealT um      = inverseClamp(vm, VmMin_, VmMax_);
        RealT       rest_em = ZERO<RealT>;
        if (Kim_ == ZERO<RealT>)
        {
          rest_em = um / Kpm_;
        }
        const RealT em = rest_em;
        const RealT xm = um - Kpm_ * em;
        const RealT vg = Math::min(Kg_ * efd, VgMax_);
        const RealT va = em + vg;
        const RealT vr = va;

        ret = vr > Vrmin_ && vr < Vrmax_;
        if (!ret)
        {
          Log::error() << "Esst4b: initial outer regulator output is outside the limits\n";
          return 1;
        }

        const RealT ur      = inverseClamp(vr, Vrmin_, Vrmax_);
        RealT       rest_ev = ZERO<RealT>;
        if (Kir_ == ZERO<RealT>)
        {
          rest_ev = ur / Kpr_;
        }
        const RealT ev = rest_ev;
        const RealT xr = ur - Kpr_ * ev;
        const RealT vc = ec;

        y[XM]  = xm;
        y[VC]  = vc;
        y[VA]  = va;
        y[XR]  = xr;
        y[VR]  = vr;
        y[VG]  = vg;
        y[VM]  = vm;
        y[VLV] = vlv;
        y[VE]  = ve;
        y[IN]  = in;
        y[FEX] = fex;
        y[VB]  = vb;

        vref_set_ = ev + vc - vuel_on_ * vuel - vs;
        if (auto port = ports_.in.template get<Esst4bSignalInputs::vref>())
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
      int Esst4b<scalar_type, index_type>::tagDifferentiable()
      {
        const auto XM = static_cast<size_t>(Esst4bInternalVariables::XM);
        const auto VC = static_cast<size_t>(Esst4bInternalVariables::VC);
        const auto VA = static_cast<size_t>(Esst4bInternalVariables::VA);
        const auto XR = static_cast<size_t>(Esst4bInternalVariables::XR);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XM] = true;
        tag_[VC] = true;
        tag_[VA] = true;
        tag_[XR] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Esst4b<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Esst4b<scalar_type, index_type>::setSignalIndices()
      {
        const auto VREF = static_cast<size_t>(Esst4bExternalVariables::VREF);
        const auto VUEL = static_cast<size_t>(Esst4bExternalVariables::VUEL);
        const auto VS   = static_cast<size_t>(Esst4bExternalVariables::VS);
        const auto VOEL = static_cast<size_t>(Esst4bExternalVariables::VOEL);
        const auto IR   = static_cast<size_t>(Esst4bExternalVariables::IR);
        const auto II   = static_cast<size_t>(Esst4bExternalVariables::II);
        const auto IFD  = static_cast<size_t>(Esst4bExternalVariables::IFD);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Esst4bSignalInputs::vref>())
        {
          ws_indices_[VREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Esst4bSignalInputs::vuel>())
        {
          ws_indices_[VUEL] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Esst4bSignalInputs::vs>())
        {
          ws_indices_[VS] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Esst4bSignalInputs::voel>())
        {
          ws_indices_[VOEL] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Esst4bSignalInputs::ir>())
        {
          ws_indices_[IR] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Esst4bSignalInputs::ii>())
        {
          ws_indices_[II] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Esst4bSignalInputs::ifd>())
        {
          ws_indices_[IFD] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Esst4b<scalar_type, index_type>::evaluateResidual()
      {
        const auto VREF = static_cast<size_t>(Esst4bExternalVariables::VREF);
        const auto VUEL = static_cast<size_t>(Esst4bExternalVariables::VUEL);
        const auto VS   = static_cast<size_t>(Esst4bExternalVariables::VS);
        const auto VOEL = static_cast<size_t>(Esst4bExternalVariables::VOEL);
        const auto IR   = static_cast<size_t>(Esst4bExternalVariables::IR);
        const auto II   = static_cast<size_t>(Esst4bExternalVariables::II);
        const auto IFD  = static_cast<size_t>(Esst4bExternalVariables::IFD);

        auto* ws = ws_.getData();

        ws[VREF] = vref_set_;
        ws[VUEL] = vuel_set_;
        ws[VS]   = vs_set_;
        ws[VOEL] = voel_set_;
        ws[IR]   = ir_set_;
        ws[II]   = ii_set_;
        ws[IFD]  = ifd_set_;

        if (auto port = ports_.in.template get<Esst4bSignalInputs::vref>())
        {
          ws[VREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Esst4bSignalInputs::vuel>())
        {
          ws[VUEL] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Esst4bSignalInputs::vs>())
        {
          ws[VS] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Esst4bSignalInputs::voel>())
        {
          ws[VOEL] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Esst4bSignalInputs::ir>())
        {
          ws[IR] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Esst4bSignalInputs::ii>())
        {
          ws[II] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Esst4bSignalInputs::ifd>())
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
      const Model::VariableMonitorBase* Esst4b<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Esst4b<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto XM  = static_cast<size_t>(Esst4bInternalVariables::XM);
        const auto VC  = static_cast<size_t>(Esst4bInternalVariables::VC);
        const auto VA  = static_cast<size_t>(Esst4bInternalVariables::VA);
        const auto XR  = static_cast<size_t>(Esst4bInternalVariables::XR);
        const auto VR  = static_cast<size_t>(Esst4bInternalVariables::VR);
        const auto VG  = static_cast<size_t>(Esst4bInternalVariables::VG);
        const auto VM  = static_cast<size_t>(Esst4bInternalVariables::VM);
        const auto VLV = static_cast<size_t>(Esst4bInternalVariables::VLV);
        const auto VE  = static_cast<size_t>(Esst4bInternalVariables::VE);
        const auto IN  = static_cast<size_t>(Esst4bInternalVariables::IN);
        const auto FEX = static_cast<size_t>(Esst4bInternalVariables::FEX);
        const auto VB  = static_cast<size_t>(Esst4bInternalVariables::VB);
        const auto EFD = static_cast<size_t>(Esst4bInternalVariables::EFD);

        const auto VREF = static_cast<size_t>(Esst4bExternalVariables::VREF);
        const auto VUEL = static_cast<size_t>(Esst4bExternalVariables::VUEL);
        const auto VS   = static_cast<size_t>(Esst4bExternalVariables::VS);
        const auto VOEL = static_cast<size_t>(Esst4bExternalVariables::VOEL);
        const auto IR   = static_cast<size_t>(Esst4bExternalVariables::IR);
        const auto II   = static_cast<size_t>(Esst4bExternalVariables::II);
        const auto IFD  = static_cast<size_t>(Esst4bExternalVariables::IFD);

        const ScalarT xm  = y[XM];
        const ScalarT vc  = y[VC];
        const ScalarT va  = y[VA];
        const ScalarT xr  = y[XR];
        const ScalarT vr  = y[VR];
        const ScalarT vg  = y[VG];
        const ScalarT vm  = y[VM];
        const ScalarT vlv = y[VLV];
        const ScalarT ve  = y[VE];
        const ScalarT in  = y[IN];
        const ScalarT fex = y[FEX];
        const ScalarT vb  = y[VB];
        const ScalarT efd = y[EFD];

        const ScalarT xm_dot = yp[XM];
        const ScalarT vc_dot = yp[VC];
        const ScalarT va_dot = yp[VA];
        const ScalarT xr_dot = yp[XR];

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

        const ScalarT ev  = vref + vuel_on_ * vuel + vs - vc;
        const ScalarT ur  = Kpr_ * ev + xr;
        const ScalarT em  = va - vg;
        const ScalarT um  = Kpm_ * em + xm;
        const ScalarT ver = kp_re_ * vtr - kp_im_ * vti - ki_re_ * ii - ki_im_ * ir;
        const ScalarT vei = kp_re_ * vti + kp_im_ * vtr + ki_re_ * ir - ki_im_ * ii;

        f[XM]  = -xm_dot + Math::antiwindup(um, Kim_ * em, VmMin_, VmMax_);
        f[VC]  = -vc_dot + (ec - vc) / Tr_;
        f[VA]  = -va_dot + (vr - va) / Ta_;
        f[XR]  = -xr_dot + Math::antiwindup(ur, Kir_ * ev, Vrmin_, Vrmax_);
        f[VR]  = -vr + Math::clamp(ur, Vrmin_, Vrmax_);
        f[VG]  = -vg + Math::min(Kg_ * efd, VgMax_);
        f[VM]  = -vm + Math::clamp(um, VmMin_, VmMax_);
        f[VLV] = -vlv + vm + voel_on_ * (Math::min(vm, voel) - vm);
        f[VE]  = -ve + std::sqrt(ver * ver + vei * vei);
        f[IN]  = -in + Kc_ * ifd / ve;
        f[FEX] = -fex + rectifier(in);
        f[VB]  = -vb + Math::min(ve * fex, VbMax_);
        f[EFD] = -efd + vlv * vb;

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
      __attribute__((always_inline)) inline scalar_type Esst4b<scalar_type, index_type>::rectifier(ScalarT in)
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
      typename Esst4b<scalar_type, index_type>::RealT Esst4b<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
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
      typename Esst4b<scalar_type, index_type>::RealT Esst4b<scalar_type, index_type>::inverseRamp(RealT value) const
      {
        const RealT mu = Math::MU<RealT>;
        return value + std::log(-std::expm1(-mu * value)) / mu;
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
      typename Esst4b<scalar_type, index_type>::RealT Esst4b<scalar_type, index_type>::inverseMin(RealT value, RealT other, RealT on) const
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
      void Esst4b<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Esst4b");

        mva_       = reader.readReal(Params::mva).value_or(mva_);
        Tr_        = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Kpr_       = reader.readReal(Params::Kpr).value_or(Kpr_);
        Kir_       = reader.readNonNegative(Params::Kir).value_or(Kir_);
        Vrmax_     = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_     = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Ta_        = reader.readNonNegative(Params::Ta).value_or(Ta_);
        Kpm_       = reader.readReal(Params::Kpm).value_or(Kpm_);
        Kim_       = reader.readNonNegative(Params::Kim).value_or(Kim_);
        VmMax_     = reader.readReal(Params::VmMax).value_or(VmMax_);
        VmMin_     = reader.readReal(Params::VmMin).value_or(VmMin_);
        Kg_        = reader.readNonNegative(Params::Kg).value_or(Kg_);
        Kp_        = reader.readNonNegative(Params::Kp).value_or(Kp_);
        Ki_        = reader.readNonNegative(Params::Ki).value_or(Ki_);
        VbMax_     = reader.readReal(Params::VbMax).value_or(VbMax_);
        Kc_        = reader.readNonNegative(Params::Kc).value_or(Kc_);
        Xl_        = reader.readReal(Params::Xl).value_or(Xl_);
        ThetaPDeg_ = reader.readReal(Params::ThetaPDeg).value_or(ThetaPDeg_);
        VgMax_     = reader.readReal(Params::VgMax).value_or(VgMax_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Esst4b<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[static_cast<size_t>(Esst4bInternalVariables::EFD)]; });
        monitor_->set(Variable::vm, [this]
                      { return y_.getData()[static_cast<size_t>(Esst4bInternalVariables::VM)]; });
        monitor_->set(Variable::vc, [this]
                      { return y_.getData()[static_cast<size_t>(Esst4bInternalVariables::VC)]; });
        monitor_->set(Variable::va, [this]
                      { return y_.getData()[static_cast<size_t>(Esst4bInternalVariables::VA)]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[static_cast<size_t>(Esst4bInternalVariables::VR)]; });
        monitor_->set(Variable::vg, [this]
                      { return y_.getData()[static_cast<size_t>(Esst4bInternalVariables::VG)]; });
        monitor_->set(Variable::vlv, [this]
                      { return y_.getData()[static_cast<size_t>(Esst4bInternalVariables::VLV)]; });
        monitor_->set(Variable::ve, [this]
                      { return y_.getData()[static_cast<size_t>(Esst4bInternalVariables::VE)]; });
        monitor_->set(Variable::vb, [this]
                      { return y_.getData()[static_cast<size_t>(Esst4bInternalVariables::VB)]; });
        monitor_->set(Variable::in, [this]
                      { return y_.getData()[static_cast<size_t>(Esst4bInternalVariables::IN)]; });
        monitor_->set(Variable::fex, [this]
                      { return y_.getData()[static_cast<size_t>(Esst4bInternalVariables::FEX)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Esst4b<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Esst4b: Tr and Ta below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Esst4b<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tr_ < TIME_CONSTANT_MINIMUM || Ta_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tr_ = std::max(Tr_, TIME_CONSTANT_MINIMUM);
        Ta_ = std::max(Ta_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        const RealT theta = ThetaPDeg_ * std::numbers::pi_v<RealT> / static_cast<RealT>(180.0);
        kp_re_            = Kp_ * std::cos(theta);
        kp_im_            = Kp_ * std::sin(theta);
        ki_re_            = Ki_ + kp_re_ * Xl_;
        ki_im_            = kp_im_ * Xl_;
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Esst4b<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Esst4b<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
