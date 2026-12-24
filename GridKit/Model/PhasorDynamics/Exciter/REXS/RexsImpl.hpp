/**
 * @file RexsImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the REXS exciter model.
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
#include <GridKit/Model/PhasorDynamics/Exciter/REXS/Rexs.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/REXS/RexsData.hpp>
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
       * @brief Construct a REXS exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Rexs<scalar_type, index_type>::Rexs(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<RexsInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Rexs<scalar_type, index_type>::~Rexs()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Rexs<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Rexs<scalar_type, index_type>::allocate()
      {
        const auto EFD = static_cast<size_t>(RexsInternalVariables::EFD);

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

        const auto signal_size = Utilities::enum_size<RexsExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<RexsSignalOutputs::efd>())
        {
          port.link(&y[EFD], &(this->getVariableIndex(static_cast<IdxT>(EFD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the REXS configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Rexs<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Rexs");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Kvp_ != ZERO<RealT> || Kvi_ != ZERO<RealT>, "Kvp and Kvi must not both be zero");
        checks.check(Kip_ != ZERO<RealT> || Kii_ != ZERO<RealT>, "Kip and Kii must not both be zero");
        checks.check(ViMax_ > ZERO<RealT>, "ViMax must be positive");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(VfMin_ < VfMax_, "VfMin must be less than VfMax");
        checks.check(Fbf_ >= static_cast<IdxT>(0) && Fbf_ <= static_cast<IdxT>(2), "Fbf must be 0, 1, or 2");
        checks.check(Kvphz_ == ZERO<RealT>, "the V/Hz limiter is not modeled; Kvphz must be zero");
        checks.check(Limflg_ == static_cast<IdxT>(0), "Limflg is not modeled and must be zero");
        checks.check((Kc_ == ZERO<RealT> && Kd_ == ZERO<RealT>) || ports_.in.template get<RexsSignalInputs::ifd>().connected(), "ifd signal is required when Kc or Kd is nonzero");
        checks.check(Xc_ == ZERO<RealT> || (ports_.in.template get<RexsSignalInputs::ir>().connected() && ports_.in.template get<RexsSignalInputs::ii>().connected()), "ir and ii signals are required when Xc is nonzero");

        const bool sb_disabled = SE1_ == ZERO<RealT> && SE2_ == ZERO<RealT>;
        const bool sb_ordered  = (E2_ > E1_ && SE2_ > SE1_) || (E2_ < E1_ && SE2_ < SE1_);
        checks.check(SE1_ >= ZERO<RealT> && SE2_ >= ZERO<RealT>, "SE1 and SE2 must be non-negative");
        checks.check(sb_disabled || (E1_ > ZERO<RealT> && E2_ > ZERO<RealT> && sb_ordered), "E1/E2 must be positive and ordered consistently with SE1/SE2");
        checks.check(ports_.out.template get<RexsSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        auto check_attached_signal = [&]<RexsSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<RexsSignalInputs::speed>("speed");
        check_attached_signal.template operator()<RexsSignalInputs::ir>("ir");
        check_attached_signal.template operator()<RexsSignalInputs::ii>("ii");
        check_attached_signal.template operator()<RexsSignalInputs::ifd>("ifd");
        check_attached_signal.template operator()<RexsSignalInputs::vref>("vref");
        check_attached_signal.template operator()<RexsSignalInputs::vs>("vs");
        check_attached_signal.template operator()<RexsSignalInputs::vuel>("vuel");
        check_attached_signal.template operator()<RexsSignalInputs::voel>("voel");

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Rexs<scalar_type, index_type>::initialize()
      {
        const auto VE  = static_cast<size_t>(RexsInternalVariables::VE);
        const auto VC  = static_cast<size_t>(RexsInternalVariables::VC);
        const auto XP  = static_cast<size_t>(RexsInternalVariables::XP);
        const auto XI  = static_cast<size_t>(RexsInternalVariables::XI);
        const auto XA  = static_cast<size_t>(RexsInternalVariables::XA);
        const auto XV  = static_cast<size_t>(RexsInternalVariables::XV);
        const auto X1  = static_cast<size_t>(RexsInternalVariables::X1);
        const auto X2  = static_cast<size_t>(RexsInternalVariables::X2);
        const auto XF  = static_cast<size_t>(RexsInternalVariables::XF);
        const auto XFL = static_cast<size_t>(RexsInternalVariables::XFL);
        const auto EV  = static_cast<size_t>(RexsInternalVariables::EV);
        const auto VR  = static_cast<size_t>(RexsInternalVariables::VR);
        const auto VP  = static_cast<size_t>(RexsInternalVariables::VP);
        const auto IFE = static_cast<size_t>(RexsInternalVariables::IFE);
        const auto EFD = static_cast<size_t>(RexsInternalVariables::EFD);

        if (!this->verifyAndLog())
        {
          Log::error() << "Rexs: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const ScalarT ec = std::sqrt(Vr() * Vr() + Vi() * Vi());
        const ScalarT efd{efd_};
        const ScalarT ve{ve_};
        const ScalarT ir{this->toComponentBase(ir_)};
        const ScalarT ii{this->toComponentBase(ii_)};
        const ScalarT ifd{ifd_};
        const ScalarT vref{vref_};
        const ScalarT vs{vs_};
        const ScalarT vuel{vuel_};
        const ScalarT voel{voel_};

        if (ports_.in.template get<RexsSignalInputs::vuel>().connected())
        {
          vuel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<RexsSignalInputs::voel>().connected())
        {
          voel_on_ = ONE<RealT>;
        }

        const ScalarT ife   = Ke_ * ve + SB_ * Math::qramp(ve - SA_) + Kd_ * ifd;
        const ScalarT iterm = std::sqrt(ir * ir + ii * ii + ONE<RealT> - cmp_on_);
        const ScalarT vp    = ife - cmp_on_ * Math::min(Xc_ * iterm, VcMax_);

        ScalarT current_error{ZERO<RealT>};
        if (Kii_ == ZERO<RealT>)
        {
          current_error = vp / Kip_;
        }

        const ScalarT vr  = current_error - Kefd_ * efd + Kh_ * ife;
        const ScalarT vfb = fb0_ * vr + fb1_ * ife + fb2_ * efd;
        const ScalarT ev  = Math::clamp(vref + vs + vuel_on_ * vuel + voel_on_ * voel - ec, -ViMax_, ViMax_);
        const ScalarT xv  = vr - Kvp_ * ev;
        const ScalarT upi = Kvp_ * ev + xv;

        y[VE]  = ve_;
        y[VC]  = ec;
        y[XP]  = vp;
        y[XI]  = vp - Kip_ * current_error;
        y[XA]  = vr;
        y[XV]  = xv;
        y[X1]  = upi;
        y[X2]  = upi;
        y[XF]  = vfb;
        y[XFL] = vfb;
        y[EV]  = ev;
        y[VR]  = vr;
        y[VP]  = vp;
        y[IFE] = ife;
        y[EFD] = efd_;

        ports_.in.template get<RexsSignalInputs::speed>().writeValue(ScalarT{speed_});
        ports_.in.template get<RexsSignalInputs::ir>().writeValue(ScalarT{ir_});
        ports_.in.template get<RexsSignalInputs::ii>().writeValue(ScalarT{ii_});
        ports_.in.template get<RexsSignalInputs::ifd>().writeValue(ScalarT{ifd_});
        ports_.in.template get<RexsSignalInputs::vref>().writeValue(ScalarT{vref_});
        ports_.in.template get<RexsSignalInputs::vs>().writeValue(ScalarT{vs_});
        ports_.in.template get<RexsSignalInputs::vuel>().writeValue(ScalarT{vuel_});
        ports_.in.template get<RexsSignalInputs::voel>().writeValue(ScalarT{voel_});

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
      int Rexs<scalar_type, index_type>::tagDifferentiable()
      {
        const auto VE  = static_cast<size_t>(RexsInternalVariables::VE);
        const auto VC  = static_cast<size_t>(RexsInternalVariables::VC);
        const auto XP  = static_cast<size_t>(RexsInternalVariables::XP);
        const auto XI  = static_cast<size_t>(RexsInternalVariables::XI);
        const auto XA  = static_cast<size_t>(RexsInternalVariables::XA);
        const auto XV  = static_cast<size_t>(RexsInternalVariables::XV);
        const auto X1  = static_cast<size_t>(RexsInternalVariables::X1);
        const auto X2  = static_cast<size_t>(RexsInternalVariables::X2);
        const auto XF  = static_cast<size_t>(RexsInternalVariables::XF);
        const auto XFL = static_cast<size_t>(RexsInternalVariables::XFL);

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
      int Rexs<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Rexs<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA = static_cast<size_t>(RexsExternalVariables::OMEGA);
        const auto IR    = static_cast<size_t>(RexsExternalVariables::IR);
        const auto II    = static_cast<size_t>(RexsExternalVariables::II);
        const auto IFD   = static_cast<size_t>(RexsExternalVariables::IFD);
        const auto VREF  = static_cast<size_t>(RexsExternalVariables::VREF);
        const auto VS    = static_cast<size_t>(RexsExternalVariables::VS);
        const auto VUEL  = static_cast<size_t>(RexsExternalVariables::VUEL);
        const auto VOEL  = static_cast<size_t>(RexsExternalVariables::VOEL);

        ws_indices_[OMEGA] = ports_.in.template get<RexsSignalInputs::speed>().signalVariableIndex();
        ws_indices_[IR]    = ports_.in.template get<RexsSignalInputs::ir>().signalVariableIndex();
        ws_indices_[II]    = ports_.in.template get<RexsSignalInputs::ii>().signalVariableIndex();
        ws_indices_[IFD]   = ports_.in.template get<RexsSignalInputs::ifd>().signalVariableIndex();
        ws_indices_[VREF]  = ports_.in.template get<RexsSignalInputs::vref>().signalVariableIndex();
        ws_indices_[VS]    = ports_.in.template get<RexsSignalInputs::vs>().signalVariableIndex();
        ws_indices_[VUEL]  = ports_.in.template get<RexsSignalInputs::vuel>().signalVariableIndex();
        ws_indices_[VOEL]  = ports_.in.template get<RexsSignalInputs::voel>().signalVariableIndex();

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Rexs<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA = static_cast<size_t>(RexsExternalVariables::OMEGA);
        const auto IR    = static_cast<size_t>(RexsExternalVariables::IR);
        const auto II    = static_cast<size_t>(RexsExternalVariables::II);
        const auto IFD   = static_cast<size_t>(RexsExternalVariables::IFD);
        const auto VREF  = static_cast<size_t>(RexsExternalVariables::VREF);
        const auto VS    = static_cast<size_t>(RexsExternalVariables::VS);
        const auto VUEL  = static_cast<size_t>(RexsExternalVariables::VUEL);
        const auto VOEL  = static_cast<size_t>(RexsExternalVariables::VOEL);

        auto* ws = ws_.getData();

        ws[OMEGA] = ports_.in.template get<RexsSignalInputs::speed>().readSignal();
        ws[IR]    = ports_.in.template get<RexsSignalInputs::ir>().readSignal();
        ws[II]    = ports_.in.template get<RexsSignalInputs::ii>().readSignal();
        ws[IFD]   = ports_.in.template get<RexsSignalInputs::ifd>().readSignal();
        ws[VREF]  = ports_.in.template get<RexsSignalInputs::vref>().readSignal();
        ws[VS]    = ports_.in.template get<RexsSignalInputs::vs>().readSignal();
        ws[VUEL]  = ports_.in.template get<RexsSignalInputs::vuel>().readSignal();
        ws[VOEL]  = ports_.in.template get<RexsSignalInputs::voel>().readSignal();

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
      const Model::VariableMonitorBase* Rexs<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Rexs<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto VE  = static_cast<size_t>(RexsInternalVariables::VE);
        const auto VC  = static_cast<size_t>(RexsInternalVariables::VC);
        const auto XP  = static_cast<size_t>(RexsInternalVariables::XP);
        const auto XI  = static_cast<size_t>(RexsInternalVariables::XI);
        const auto XA  = static_cast<size_t>(RexsInternalVariables::XA);
        const auto XV  = static_cast<size_t>(RexsInternalVariables::XV);
        const auto X1  = static_cast<size_t>(RexsInternalVariables::X1);
        const auto X2  = static_cast<size_t>(RexsInternalVariables::X2);
        const auto XF  = static_cast<size_t>(RexsInternalVariables::XF);
        const auto XFL = static_cast<size_t>(RexsInternalVariables::XFL);
        const auto EV  = static_cast<size_t>(RexsInternalVariables::EV);
        const auto VR  = static_cast<size_t>(RexsInternalVariables::VR);
        const auto VP  = static_cast<size_t>(RexsInternalVariables::VP);
        const auto IFE = static_cast<size_t>(RexsInternalVariables::IFE);
        const auto EFD = static_cast<size_t>(RexsInternalVariables::EFD);

        const auto OMEGA = static_cast<size_t>(RexsExternalVariables::OMEGA);
        const auto IR    = static_cast<size_t>(RexsExternalVariables::IR);
        const auto II    = static_cast<size_t>(RexsExternalVariables::II);
        const auto IFD   = static_cast<size_t>(RexsExternalVariables::IFD);
        const auto VREF  = static_cast<size_t>(RexsExternalVariables::VREF);
        const auto VS    = static_cast<size_t>(RexsExternalVariables::VS);
        const auto VUEL  = static_cast<size_t>(RexsExternalVariables::VUEL);
        const auto VOEL  = static_cast<size_t>(RexsExternalVariables::VOEL);

        const ScalarT ve  = y[VE];
        const ScalarT vc  = y[VC];
        const ScalarT xp  = y[XP];
        const ScalarT xi  = y[XI];
        const ScalarT xa  = y[XA];
        const ScalarT xv  = y[XV];
        const ScalarT x1  = y[X1];
        const ScalarT x2  = y[X2];
        const ScalarT xf  = y[XF];
        const ScalarT xfl = y[XFL];
        const ScalarT ev  = y[EV];
        const ScalarT vr  = y[VR];
        const ScalarT vp  = y[VP];
        const ScalarT ife = y[IFE];
        const ScalarT efd = y[EFD];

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

        const ScalarT omega = ws[OMEGA];
        const ScalarT ir    = this->toComponentBase(ws[IR]);
        const ScalarT ii    = this->toComponentBase(ws[II]);
        const ScalarT ifd   = ws[IFD];
        const ScalarT vref  = ws[VREF];
        const ScalarT vs    = ws[VS];
        const ScalarT vuel  = ws[VUEL];
        const ScalarT voel  = ws[VOEL];

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);

        const ScalarT klim  = ONE<RealT> + lim_on_ * (ec - ONE<RealT>);
        const ScalarT upi   = Kvp_ * ev + xv;
        const ScalarT vl1   = Math::leadlag(upi, x1, Tc1_, Tb1_);
        const ScalarT vl2   = Math::leadlag(vl1, x2, Tc2_, Tb2_);
        const ScalarT ei    = vr + Kefd_ * efd - Kh_ * ife;
        const ScalarT vfb   = fb0_ * vr + fb1_ * ife + fb2_ * efd;
        const ScalarT vfl   = Math::leadlag(vfb, xfl, Tf1_, Tf2_);
        const ScalarT vf    = Kf_ / Tf_ * (vfl - xf);
        const ScalarT iterm = std::sqrt(ir * ir + ii * ii + ONE<RealT> - cmp_on_);
        const ScalarT vcmp  = cmp_on_ * Math::min(Xc_ * iterm, VcMax_);

        f[VE]  = -ve_dot + awmin(ve, (vp + vcmp - ife) / Te_, ZERO<RealT>);
        f[VC]  = -vc_dot + (ec - vc) / Tr_;
        f[XP]  = -xp_dot + awmoving(xp, (Kip_ * ei + xi - xp) / Tp_, klim * VfMin_, klim * VfMax_);
        f[XI]  = -xi_dot + Kii_ * ei;
        f[XA]  = -xa_dot + awmoving(xa, (vl2 - xa) / Ta_, klim * Vrmin_, klim * Vrmax_);
        f[XV]  = -xv_dot + Kvi_ * ev;
        f[X1]  = -x1_dot + (upi - x1) / Tb1_;
        f[X2]  = -x2_dot + (vl1 - x2) / Tb2_;
        f[XF]  = -xf_dot + (vfl - xf) / Tf_;
        f[XFL] = -xfl_dot + (vfb - xfl) / Tf2_;
        f[EV]  = -ev + Math::clamp(vref + vs + vuel_on_ * vuel + voel_on_ * voel - vc - vf, -ViMax_, ViMax_);
        f[VR]  = -vr + Math::clamp(xa, klim * Vrmin_, klim * Vrmax_);
        f[VP]  = -vp + Math::clamp(xp, klim * VfMin_, klim * VfMax_);
        f[IFE] = -ife + Ke_ * ve + SB_ * Math::qramp(ve - SA_) + Kd_ * ifd;
        f[EFD] = -efd / (ONE<RealT> + omega) + ve * rectifier(Kc_ * ifd / ve);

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
      __attribute__((always_inline)) inline scalar_type Rexs<scalar_type, index_type>::awmin(ScalarT x, ScalarT f, RealT xmin)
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
      __attribute__((always_inline)) inline scalar_type Rexs<scalar_type, index_type>::awmoving(ScalarT x, ScalarT f, ScalarT lower, ScalarT upper)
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
      __attribute__((always_inline)) inline scalar_type Rexs<scalar_type, index_type>::rectifier(ScalarT in)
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
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Rexs<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Rexs");
        const Model::ParameterReader    reader(data, "Rexs");

        efd_   = initial_values.readReal(InitialValue::efd).value_or(efd_);
        ve_    = initial_values.readReal(InitialValue::ve).value_or(ve_);
        speed_ = initial_values.readReal(InitialValue::speed).value_or(speed_);
        ir_    = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_    = initial_values.readReal(InitialValue::ii).value_or(ii_);
        ifd_   = initial_values.readReal(InitialValue::ifd).value_or(ifd_);
        vref_  = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vs_    = initial_values.readReal(InitialValue::vs).value_or(vs_);
        vuel_  = initial_values.readReal(InitialValue::vuel).value_or(vuel_);
        voel_  = initial_values.readReal(InitialValue::voel).value_or(voel_);

        mva_    = reader.readReal(Params::mva).value_or(mva_);
        Tr_     = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Kvp_    = reader.readReal(Params::Kvp).value_or(Kvp_);
        Kvi_    = reader.readReal(Params::Kvi).value_or(Kvi_);
        ViMax_  = reader.readReal(Params::ViMax).value_or(ViMax_);
        Ta_     = reader.readNonNegative(Params::Ta).value_or(Ta_);
        Tb1_    = reader.readNonNegative(Params::Tb1).value_or(Tb1_);
        Tc1_    = reader.readNonNegative(Params::Tc1).value_or(Tc1_);
        Tb2_    = reader.readNonNegative(Params::Tb2).value_or(Tb2_);
        Tc2_    = reader.readNonNegative(Params::Tc2).value_or(Tc2_);
        Vrmax_  = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_  = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Kf_     = reader.readReal(Params::Kf).value_or(Kf_);
        Tf_     = reader.readNonNegative(Params::Tf).value_or(Tf_);
        Tf1_    = reader.readNonNegative(Params::Tf1).value_or(Tf1_);
        Tf2_    = reader.readNonNegative(Params::Tf2).value_or(Tf2_);
        Fbf_    = reader.readInteger(Params::Fbf).value_or(Fbf_);
        Kip_    = reader.readReal(Params::Kip).value_or(Kip_);
        Kii_    = reader.readReal(Params::Kii).value_or(Kii_);
        Tp_     = reader.readNonNegative(Params::Tp).value_or(Tp_);
        VfMax_  = reader.readReal(Params::VfMax).value_or(VfMax_);
        VfMin_  = reader.readReal(Params::VfMin).value_or(VfMin_);
        Kh_     = reader.readReal(Params::Kh).value_or(Kh_);
        Ke_     = reader.readReal(Params::Ke).value_or(Ke_);
        Te_     = reader.readNonNegative(Params::Te).value_or(Te_);
        Kc_     = reader.readNonNegative(Params::Kc).value_or(Kc_);
        Kd_     = reader.readReal(Params::Kd).value_or(Kd_);
        E1_     = reader.readReal(Params::E1).value_or(E1_);
        SE1_    = reader.readReal(Params::SE1).value_or(SE1_);
        E2_     = reader.readReal(Params::E2).value_or(E2_);
        SE2_    = reader.readReal(Params::SE2).value_or(SE2_);
        Nvphz_  = reader.readReal(Params::Nvphz).value_or(Nvphz_);
        Kvphz_  = reader.readReal(Params::Kvphz).value_or(Kvphz_);
        Flimf_  = reader.readBool(Params::Flimf).value_or(Flimf_);
        Xc_     = reader.readNonNegative(Params::Xc).value_or(Xc_);
        VcMax_  = reader.readNonNegative(Params::VcMax).value_or(VcMax_);
        Kefd_   = reader.readReal(Params::Kefd).value_or(Kefd_);
        Limflg_ = reader.readInteger(Params::Limflg).value_or(Limflg_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Rexs<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[static_cast<size_t>(RexsInternalVariables::EFD)]; });
        monitor_->set(Variable::ve, [this]
                      { return y_.getData()[static_cast<size_t>(RexsInternalVariables::VE)]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[static_cast<size_t>(RexsInternalVariables::VR)]; });
        monitor_->set(Variable::ife, [this]
                      { return y_.getData()[static_cast<size_t>(RexsInternalVariables::IFE)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Rexs<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Rexs: Tr, Ta, Tb1, Tb2, Tf, Tf2, Tp, and Te below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Rexs<scalar_type, index_type>::setDerivedParameters()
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
      scalar_type& Rexs<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Rexs<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
