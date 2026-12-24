/**
 * @file ReeceImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the REECE electrical control model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REECE/Reece.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REECE/ReeceData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Construct a REECE electrical control from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Reece<scalar_type, index_type>::Reece(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<ReeceInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Reece<scalar_type, index_type>::~Reece()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Reece<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Reece<scalar_type, index_type>::allocate()
      {
        const auto IQCMD = static_cast<size_t>(ReeceInternalVariables::IQCMD);
        const auto IPCMD = static_cast<size_t>(ReeceInternalVariables::IPCMD);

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

        const auto signal_size = Utilities::enum_size<ReeceExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<ReeceSignalOutputs::iqcmd>())
        {
          port.link(&y[IQCMD], &(this->getVariableIndex(static_cast<IdxT>(IQCMD))));
        }
        if (auto port = ports_.out.template get<ReeceSignalOutputs::ipcmd>())
        {
          port.link(&y[IPCMD], &(this->getVariableIndex(static_cast<IdxT>(IPCMD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the REECE configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Reece<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Reece");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "MVABase must be positive");
        checks.check(QFlag_ == 0 || QFlag_ == 1 || QFlag_ == 2, "QFlag must be 0, 1 or 2");
        checks.check(Vdip_ < Vup_, "Vdip must be less than Vup");
        checks.check(dbd1_ <= ZERO<RealT> && dbd2_ >= ZERO<RealT>, "dbd1 must be nonpositive and dbd2 nonnegative");
        checks.check(Iql1_ <= Iqh1_, "Iql1 must not exceed Iqh1");
        checks.check(Vmin_ < Vmax_, "Vmin must be less than Vmax");
        checks.check(dPmin_ < ZERO<RealT> && dPmax_ > ZERO<RealT>, "dPmin must be negative and dPmax positive");
        checks.check(Pmin_ < Pmax_, "Pmin must be less than Pmax");
        checks.check(Imax_ > ZERO<RealT>, "Imax must be positive");
        checks.check(Thld_ == ZERO<RealT> && Thld2_ == ZERO<RealT> && Tblkdelay_ == ZERO<RealT>, "Thld, Thld2 and Tblkdelay must be 0; timed actions after a voltage dip or a block are not modeled");
        checks.check(QVmin_ < QVmax_, "QVmin must be less than QVmax");
        checks.check(Ke_ <= ONE<RealT>, "Ke must not exceed 1");
        checks.check(Vlow_ < Vblkh_, "Vblkl must be less than Vblkh");
        checks.check(Vq1_ < Vq2_ && Vq2_ < Vq3_ && Vq3_ < Vq4_ && Vq4_ < Vq5_ && Vq5_ < Vq6_ && Vq6_ < Vq7_ && Vq7_ < Vq8_ && Vq8_ < Vq9_ && Vq9_ < Vq10_, "Vq1 to Vq10 must be strictly increasing");
        checks.check(Vp1_ < Vp2_ && Vp2_ < Vp3_ && Vp3_ < Vp4_ && Vp4_ < Vp5_ && Vp5_ < Vp6_ && Vp6_ < Vp7_ && Vp7_ < Vp8_ && Vp8_ < Vp9_ && Vp9_ < Vp10_, "Vp1 to Vp10 must be strictly increasing");
        checks.check(Ip1_ >= ZERO<RealT> && Ip2_ >= ZERO<RealT> && Ip3_ >= ZERO<RealT> && Ip4_ >= ZERO<RealT> && Ip5_ >= ZERO<RealT> && Ip6_ >= ZERO<RealT> && Ip7_ >= ZERO<RealT> && Ip8_ >= ZERO<RealT> && Ip9_ >= ZERO<RealT> && Ip10_ >= ZERO<RealT>, "Ip1 to Ip10 must be nonnegative");
        checks.check(!Pflag_ || ports_.in.template get<ReeceSignalInputs::speed>().connected(), "Pflag needs the speed input signal");
        checks.check(!Vcmpflag_ || (Rc_ == ZERO<RealT> && Xc_ == ZERO<RealT>) || (ports_.in.template get<ReeceSignalInputs::ir>().connected() && ports_.in.template get<ReeceSignalInputs::ii>().connected()), "current compensation needs the ir and ii input signals");
        checks.check(ports_.out.template get<ReeceSignalOutputs::iqcmd>().connected(), "iqcmd output signal must be assigned");
        checks.check(ports_.out.template get<ReeceSignalOutputs::ipcmd>().connected(), "ipcmd output signal must be assigned");
        checks.check(ports_.in.template get<ReeceSignalInputs::pe>().connected(), "pe input signal must be assigned");
        checks.check(ports_.in.template get<ReeceSignalInputs::qgen>().connected(), "qgen input signal must be assigned");

        auto check_attached_signal = [&]<ReeceSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<ReeceSignalInputs::speed>("speed");
        check_attached_signal.template operator()<ReeceSignalInputs::pe>("pe");
        check_attached_signal.template operator()<ReeceSignalInputs::qgen>("qgen");
        check_attached_signal.template operator()<ReeceSignalInputs::ir>("ir");
        check_attached_signal.template operator()<ReeceSignalInputs::ii>("ii");
        check_attached_signal.template operator()<ReeceSignalInputs::paux>("paux");
        check_attached_signal.template operator()<ReeceSignalInputs::qext>("qext");
        check_attached_signal.template operator()<ReeceSignalInputs::pref>("pref");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Reece<scalar_type, index_type>::initialize()
      {
        const auto VM     = static_cast<size_t>(ReeceInternalVariables::VM);
        const auto PM     = static_cast<size_t>(ReeceInternalVariables::PM);
        const auto XPIQ   = static_cast<size_t>(ReeceInternalVariables::XPIQ);
        const auto XPIV   = static_cast<size_t>(ReeceInternalVariables::XPIV);
        const auto QV     = static_cast<size_t>(ReeceInternalVariables::QV);
        const auto PORD   = static_cast<size_t>(ReeceInternalVariables::PORD);
        const auto VCOMP  = static_cast<size_t>(ReeceInternalVariables::VCOMP);
        const auto XPIP   = static_cast<size_t>(ReeceInternalVariables::XPIP);
        const auto PRL    = static_cast<size_t>(ReeceInternalVariables::PRL);
        const auto IQINJ  = static_cast<size_t>(ReeceInternalVariables::IQINJ);
        const auto QSEL   = static_cast<size_t>(ReeceInternalVariables::QSEL);
        const auto VPIQ   = static_cast<size_t>(ReeceInternalVariables::VPIQ);
        const auto IQTAB  = static_cast<size_t>(ReeceInternalVariables::IQTAB);
        const auto IPTAB  = static_cast<size_t>(ReeceInternalVariables::IPTAB);
        const auto ICIRC  = static_cast<size_t>(ReeceInternalVariables::ICIRC);
        const auto IQMAX  = static_cast<size_t>(ReeceInternalVariables::IQMAX);
        const auto IPMAX  = static_cast<size_t>(ReeceInternalVariables::IPMAX);
        const auto IQBASE = static_cast<size_t>(ReeceInternalVariables::IQBASE);
        const auto IQRAW  = static_cast<size_t>(ReeceInternalVariables::IQRAW);
        const auto IQCMD  = static_cast<size_t>(ReeceInternalVariables::IQCMD);
        const auto IPCMD  = static_cast<size_t>(ReeceInternalVariables::IPCMD);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Reece: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT iqcmd = static_cast<RealT>(y[IQCMD]);
        const RealT ipcmd = static_cast<RealT>(y[IPCMD]);
        const RealT vtr   = static_cast<RealT>(Vr());
        const RealT vti   = static_cast<RealT>(Vi());
        const RealT ec    = std::sqrt(vtr * vtr + vti * vti);

        if (auto port = ports_.in.template get<ReeceSignalInputs::speed>())
        {
          omega_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<ReeceSignalInputs::pe>())
        {
          pe_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<ReeceSignalInputs::qgen>())
        {
          qgen_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<ReeceSignalInputs::ir>())
        {
          ir_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<ReeceSignalInputs::ii>())
        {
          ii_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<ReeceSignalInputs::paux>())
        {
          paux_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT omega = static_cast<RealT>(omega_set_);
        const RealT pe    = this->toComponentBase(static_cast<RealT>(pe_set_));
        const RealT qgen  = this->toComponentBase(static_cast<RealT>(qgen_set_));
        const RealT ir    = this->toComponentBase(static_cast<RealT>(ir_set_));
        const RealT ii    = this->toComponentBase(static_cast<RealT>(ii_set_));
        const RealT paux  = this->toComponentBase(static_cast<RealT>(paux_set_));

        ret = std::isfinite(iqcmd) && std::isfinite(ipcmd) && std::isfinite(ec) && std::isfinite(omega) && std::isfinite(pe) && std::isfinite(qgen) && std::isfinite(ir) && std::isfinite(ii) && std::isfinite(paux);
        if (!ret)
        {
          Log::error() << "Reece: initial values must be finite\n";
          return 1;
        }

        ret = ec > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Reece: initial bus voltage must be nonzero\n";
          return 1;
        }

        const RealT vm    = ec;
        const RealT pm    = pe;
        const RealT vcr   = vtr - Rc_ * ir + Xc_ * ii;
        const RealT vci   = vti - Rc_ * ii - Xc_ * ir;
        const RealT vldc  = std::sqrt(vcr * vcr + vci * vci);
        const RealT vcomp = vcmp_on_ * vldc + (ONE<RealT> - vcmp_on_) * (ec + Kc_ * qgen);
        Vref_             = Vref0_;
        if (Vref0_ == ZERO<RealT>)
        {
          Vref_ = ec;
        }
        const RealT iqinj = Math::clamp(kqv_ * Math::deadband2(Vref_ - vm, dbd1_, dbd2_), Iql1_, Iqh1_);
        const RealT awake = Math::inside(vm, Vlow_, Vblkh_);
        const RealT pq    = pq_on_ + Math::outside(vm, Vdip_, Vup_) * (frt_on_ - pq_on_);
        const RealT iq    = this->toComponentBase(iqcmd);
        const RealT ip    = this->toComponentBase(ipcmd);
        const RealT ih    = pq * ip + (ONE<RealT> - pq) * iq;
        const RealT icirc = static_cast<RealT>(sqrtramp(static_cast<ScalarT>((Imax_ - ih) * (Imax_ + ih))));
        const RealT iqtab = Iq1_ + Math::linseg(vm, Vq1_, Vq2_, Iq2_ - Iq1_) + Math::linseg(vm, Vq2_, Vq3_, Iq3_ - Iq2_) + Math::linseg(vm, Vq3_, Vq4_, Iq4_ - Iq3_) + Math::linseg(vm, Vq4_, Vq5_, Iq5_ - Iq4_) + Math::linseg(vm, Vq5_, Vq6_, Iq6_ - Iq5_) + Math::linseg(vm, Vq6_, Vq7_, Iq7_ - Iq6_) + Math::linseg(vm, Vq7_, Vq8_, Iq8_ - Iq7_) + Math::linseg(vm, Vq8_, Vq9_, Iq9_ - Iq8_) + Math::linseg(vm, Vq9_, Vq10_, Iq10_ - Iq9_);
        const RealT iptab = Ip1_ + Math::linseg(vm, Vp1_, Vp2_, Ip2_ - Ip1_) + Math::linseg(vm, Vp2_, Vp3_, Ip3_ - Ip2_) + Math::linseg(vm, Vp3_, Vp4_, Ip4_ - Ip3_) + Math::linseg(vm, Vp4_, Vp5_, Ip5_ - Ip4_) + Math::linseg(vm, Vp5_, Vp6_, Ip6_ - Ip5_) + Math::linseg(vm, Vp6_, Vp7_, Ip7_ - Ip6_) + Math::linseg(vm, Vp7_, Vp8_, Ip8_ - Ip7_) + Math::linseg(vm, Vp8_, Vp9_, Ip9_ - Ip8_) + Math::linseg(vm, Vp9_, Vp10_, Ip10_ - Ip9_);
        const RealT iqmax = awake * Math::min(pq * icirc + (ONE<RealT> - pq) * Imax_, iqtab);
        const RealT ipmax = awake * Math::min(pq * Imax_ + (ONE<RealT> - pq) * icirc, iptab);
        const RealT iqmin = -std::sqrt(iqmax * iqmax + Ieps_ * Ieps_);

        ret = iq > iqmin && iq < iqmax && ip > -Ke_ * ipmax && ip < ipmax;
        if (!ret)
        {
          Log::error() << "Reece: initial current commands exceed the current limits\n";
          return 1;
        }

        const RealT iqraw = inverseClamp(iq, iqmin, iqmax);
        const RealT vsafe = Math::max(vm, Vdiv_);
        const RealT pord  = vsafe * inverseClamp(ip, -Ke_ * ipmax, ipmax) - paux;

        ret = pord >= Pmin_ && pord <= Pmax_;
        if (!ret)
        {
          Log::error() << "Reece: initial active-power order is outside Pmin and Pmax\n";
          return 1;
        }

        const RealT iqctl = iqraw - iqinj;

        ret = lag_on_ > ZERO<RealT> || (iqctl > iqmin && iqctl < iqmax);
        if (!ret)
        {
          Log::error() << "Reece: initial reactive control output exceeds the reactive-current limit\n";
          return 1;
        }

        ret = q_on_ == ZERO<RealT> || (vcomp > Vmin_ && vcomp < Vmax_);
        if (!ret)
        {
          Log::error() << "Reece: initial compensated voltage is outside Vmin and Vmax\n";
          return 1;
        }

        RealT selected  = vsafe * iqctl;
        RealT integralq = Math::clamp(vcomp, Vmin_, Vmax_);
        RealT integralv = ZERO<RealT>;
        if (direct_on_ > ZERO<RealT>)
        {
          selected = inverseClamp(vcomp, Vmin_, Vmax_) - Vref1_;
        }
        if (pi_on_ > ZERO<RealT>)
        {
          selected = qgen;
        }
        if (q_on_ * pi_on_ > ZERO<RealT>)
        {
          integralq = inverseClamp(vcomp, Vmin_, Vmax_);
        }
        if (q_on_ > ZERO<RealT>)
        {
          integralv = inverseClamp(iqctl, iqmin, iqmax);
        }
        if (q2_on_ > ZERO<RealT>)
        {
          integralq = inverseClamp(iqctl, iqmin, iqmax);
        }
        const RealT qsel = selected;

        ret = qsel > QVmin_ && qsel < QVmax_;
        if (!ret)
        {
          Log::error() << "Reece: initial reactive-power or voltage reference is outside QVmin and QVmax\n";
          return 1;
        }

        const RealT qraw   = inverseClamp(qsel, QVmin_, QVmax_);
        const RealT qv     = lag_on_ * iqctl;
        const RealT xpiq   = integralq;
        const RealT xpiv   = integralv;
        const RealT qlo    = Vmin_ + q2_on_ * (iqmin - Vmin_);
        const RealT qhi    = Vmax_ + q2_on_ * (iqmax - Vmax_);
        const RealT vpiq   = Math::clamp(xpiq, qlo, qhi);
        const RealT iqbase = Math::clamp(xpiv, iqmin, iqmax);

        ret = pf_on_ == ZERO<RealT> || pm != ZERO<RealT> || qraw == ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Reece: power-factor control needs nonzero initial active power\n";
          return 1;
        }

        const RealT gain = ONE<RealT> + speed_on_ * omega;

        ret = gain > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Reece: initial generator speed must be positive\n";
          return 1;
        }

        const RealT pset = pord;

        ret = pe_on_ == ZERO<RealT> || (pset > Pmin_ && pset < Pmax_);
        if (!ret)
        {
          Log::error() << "Reece: initial active-power control output is outside Pmin and Pmax\n";
          return 1;
        }

        RealT ratio = ZERO<RealT>;
        if (pm != ZERO<RealT>)
        {
          ratio = qraw / pm;
        }
        RealT reference = this->toSystemBase(qraw);
        if (direct_on_ > ZERO<RealT>)
        {
          reference = qraw;
        }
        if (pf_on_ > ZERO<RealT>)
        {
          reference = ratio;
        }
        RealT integralp = Math::clamp(pset, Pmin_, Pmax_);
        RealT ordered   = pset;
        if (pe_on_ > ZERO<RealT>)
        {
          integralp = inverseClamp(pset, Pmin_, Pmax_);
          ordered   = pm;
        }
        const RealT xpip = integralp;
        const RealT prl  = ordered / gain;

        y[VM]     = vm;
        y[PM]     = pm;
        y[XPIQ]   = xpiq;
        y[XPIV]   = xpiv;
        y[QV]     = qv;
        y[PORD]   = pord;
        y[VCOMP]  = vcomp;
        y[XPIP]   = xpip;
        y[PRL]    = prl;
        y[IQINJ]  = iqinj;
        y[QSEL]   = qsel;
        y[VPIQ]   = vpiq;
        y[IQTAB]  = iqtab;
        y[IPTAB]  = iptab;
        y[ICIRC]  = icirc;
        y[IQMAX]  = iqmax;
        y[IPMAX]  = ipmax;
        y[IQBASE] = iqbase;
        y[IQRAW]  = iqraw;

        qext_set_ = reference;
        if (auto port = ports_.in.template get<ReeceSignalInputs::qext>())
        {
          port.writeValue(qext_set_);
        }
        pref_set_ = this->toSystemBase(prl + Trl_ * inverseClamp(ZERO<RealT>, dPmin_, dPmax_));
        if (auto port = ports_.in.template get<ReeceSignalInputs::pref>())
        {
          port.writeValue(pref_set_);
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
      int Reece<scalar_type, index_type>::tagDifferentiable()
      {
        const auto VM    = static_cast<size_t>(ReeceInternalVariables::VM);
        const auto PM    = static_cast<size_t>(ReeceInternalVariables::PM);
        const auto XPIQ  = static_cast<size_t>(ReeceInternalVariables::XPIQ);
        const auto XPIV  = static_cast<size_t>(ReeceInternalVariables::XPIV);
        const auto QV    = static_cast<size_t>(ReeceInternalVariables::QV);
        const auto PORD  = static_cast<size_t>(ReeceInternalVariables::PORD);
        const auto VCOMP = static_cast<size_t>(ReeceInternalVariables::VCOMP);
        const auto XPIP  = static_cast<size_t>(ReeceInternalVariables::XPIP);
        const auto PRL   = static_cast<size_t>(ReeceInternalVariables::PRL);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VM]    = true;
        tag_[PM]    = true;
        tag_[XPIQ]  = true;
        tag_[XPIV]  = true;
        tag_[QV]    = true;
        tag_[PORD]  = true;
        tag_[VCOMP] = true;
        tag_[XPIP]  = true;
        tag_[PRL]   = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Reece<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Reece<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA = static_cast<size_t>(ReeceExternalVariables::OMEGA);
        const auto PE    = static_cast<size_t>(ReeceExternalVariables::PE);
        const auto QGEN  = static_cast<size_t>(ReeceExternalVariables::QGEN);
        const auto IR    = static_cast<size_t>(ReeceExternalVariables::IR);
        const auto II    = static_cast<size_t>(ReeceExternalVariables::II);
        const auto PAUX  = static_cast<size_t>(ReeceExternalVariables::PAUX);
        const auto QEXT  = static_cast<size_t>(ReeceExternalVariables::QEXT);
        const auto PREF  = static_cast<size_t>(ReeceExternalVariables::PREF);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<ReeceSignalInputs::speed>())
        {
          ws_indices_[OMEGA] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<ReeceSignalInputs::pe>())
        {
          ws_indices_[PE] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<ReeceSignalInputs::qgen>())
        {
          ws_indices_[QGEN] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<ReeceSignalInputs::ir>())
        {
          ws_indices_[IR] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<ReeceSignalInputs::ii>())
        {
          ws_indices_[II] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<ReeceSignalInputs::paux>())
        {
          ws_indices_[PAUX] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<ReeceSignalInputs::qext>())
        {
          ws_indices_[QEXT] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<ReeceSignalInputs::pref>())
        {
          ws_indices_[PREF] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Reece<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA = static_cast<size_t>(ReeceExternalVariables::OMEGA);
        const auto PE    = static_cast<size_t>(ReeceExternalVariables::PE);
        const auto QGEN  = static_cast<size_t>(ReeceExternalVariables::QGEN);
        const auto IR    = static_cast<size_t>(ReeceExternalVariables::IR);
        const auto II    = static_cast<size_t>(ReeceExternalVariables::II);
        const auto PAUX  = static_cast<size_t>(ReeceExternalVariables::PAUX);
        const auto QEXT  = static_cast<size_t>(ReeceExternalVariables::QEXT);
        const auto PREF  = static_cast<size_t>(ReeceExternalVariables::PREF);

        auto* ws = ws_.getData();

        ws[OMEGA] = omega_set_;
        ws[PE]    = pe_set_;
        ws[QGEN]  = qgen_set_;
        ws[IR]    = ir_set_;
        ws[II]    = ii_set_;
        ws[PAUX]  = paux_set_;
        ws[QEXT]  = qext_set_;
        ws[PREF]  = pref_set_;

        if (auto port = ports_.in.template get<ReeceSignalInputs::speed>())
        {
          ws[OMEGA] = port.readSignal();
        }
        if (auto port = ports_.in.template get<ReeceSignalInputs::pe>())
        {
          ws[PE] = port.readSignal();
        }
        if (auto port = ports_.in.template get<ReeceSignalInputs::qgen>())
        {
          ws[QGEN] = port.readSignal();
        }
        if (auto port = ports_.in.template get<ReeceSignalInputs::ir>())
        {
          ws[IR] = port.readSignal();
        }
        if (auto port = ports_.in.template get<ReeceSignalInputs::ii>())
        {
          ws[II] = port.readSignal();
        }
        if (auto port = ports_.in.template get<ReeceSignalInputs::paux>())
        {
          ws[PAUX] = port.readSignal();
        }
        if (auto port = ports_.in.template get<ReeceSignalInputs::qext>())
        {
          ws[QEXT] = port.readSignal();
        }
        if (auto port = ports_.in.template get<ReeceSignalInputs::pref>())
        {
          ws[PREF] = port.readSignal();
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
      const Model::VariableMonitorBase* Reece<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Reece<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto VM     = static_cast<size_t>(ReeceInternalVariables::VM);
        const auto PM     = static_cast<size_t>(ReeceInternalVariables::PM);
        const auto XPIQ   = static_cast<size_t>(ReeceInternalVariables::XPIQ);
        const auto XPIV   = static_cast<size_t>(ReeceInternalVariables::XPIV);
        const auto QV     = static_cast<size_t>(ReeceInternalVariables::QV);
        const auto PORD   = static_cast<size_t>(ReeceInternalVariables::PORD);
        const auto VCOMP  = static_cast<size_t>(ReeceInternalVariables::VCOMP);
        const auto XPIP   = static_cast<size_t>(ReeceInternalVariables::XPIP);
        const auto PRL    = static_cast<size_t>(ReeceInternalVariables::PRL);
        const auto IQINJ  = static_cast<size_t>(ReeceInternalVariables::IQINJ);
        const auto QSEL   = static_cast<size_t>(ReeceInternalVariables::QSEL);
        const auto VPIQ   = static_cast<size_t>(ReeceInternalVariables::VPIQ);
        const auto IQTAB  = static_cast<size_t>(ReeceInternalVariables::IQTAB);
        const auto IPTAB  = static_cast<size_t>(ReeceInternalVariables::IPTAB);
        const auto ICIRC  = static_cast<size_t>(ReeceInternalVariables::ICIRC);
        const auto IQMAX  = static_cast<size_t>(ReeceInternalVariables::IQMAX);
        const auto IPMAX  = static_cast<size_t>(ReeceInternalVariables::IPMAX);
        const auto IQBASE = static_cast<size_t>(ReeceInternalVariables::IQBASE);
        const auto IQRAW  = static_cast<size_t>(ReeceInternalVariables::IQRAW);
        const auto IQCMD  = static_cast<size_t>(ReeceInternalVariables::IQCMD);
        const auto IPCMD  = static_cast<size_t>(ReeceInternalVariables::IPCMD);

        const auto OMEGA = static_cast<size_t>(ReeceExternalVariables::OMEGA);
        const auto PE    = static_cast<size_t>(ReeceExternalVariables::PE);
        const auto QGEN  = static_cast<size_t>(ReeceExternalVariables::QGEN);
        const auto IR    = static_cast<size_t>(ReeceExternalVariables::IR);
        const auto II    = static_cast<size_t>(ReeceExternalVariables::II);
        const auto PAUX  = static_cast<size_t>(ReeceExternalVariables::PAUX);
        const auto QEXT  = static_cast<size_t>(ReeceExternalVariables::QEXT);
        const auto PREF  = static_cast<size_t>(ReeceExternalVariables::PREF);

        const ScalarT vm     = y[VM];
        const ScalarT pm     = y[PM];
        const ScalarT xpiq   = y[XPIQ];
        const ScalarT xpiv   = y[XPIV];
        const ScalarT qv     = y[QV];
        const ScalarT pord   = y[PORD];
        const ScalarT vcomp  = y[VCOMP];
        const ScalarT xpip   = y[XPIP];
        const ScalarT prl    = y[PRL];
        const ScalarT iqinj  = y[IQINJ];
        const ScalarT qsel   = y[QSEL];
        const ScalarT vpiq   = y[VPIQ];
        const ScalarT iqtab  = y[IQTAB];
        const ScalarT iptab  = y[IPTAB];
        const ScalarT icirc  = y[ICIRC];
        const ScalarT iqmax  = y[IQMAX];
        const ScalarT ipmax  = y[IPMAX];
        const ScalarT iqbase = y[IQBASE];
        const ScalarT iqraw  = y[IQRAW];
        const ScalarT iqcmd  = y[IQCMD];
        const ScalarT ipcmd  = y[IPCMD];

        const ScalarT vm_dot    = yp[VM];
        const ScalarT pm_dot    = yp[PM];
        const ScalarT xpiq_dot  = yp[XPIQ];
        const ScalarT xpiv_dot  = yp[XPIV];
        const ScalarT qv_dot    = yp[QV];
        const ScalarT pord_dot  = yp[PORD];
        const ScalarT vcomp_dot = yp[VCOMP];
        const ScalarT xpip_dot  = yp[XPIP];
        const ScalarT prl_dot   = yp[PRL];

        const ScalarT omega = ws[OMEGA];
        const ScalarT pe    = this->toComponentBase(ws[PE]);
        const ScalarT qgen  = this->toComponentBase(ws[QGEN]);
        const ScalarT ir    = this->toComponentBase(ws[IR]);
        const ScalarT ii    = this->toComponentBase(ws[II]);
        const ScalarT paux  = this->toComponentBase(ws[PAUX]);
        const ScalarT qext  = ws[QEXT];
        const ScalarT pref  = this->toComponentBase(ws[PREF]);

        const ScalarT ec  = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);
        const ScalarT vtr = wb[0];
        const ScalarT vti = wb[1];

        const ScalarT sdip   = Math::outside(vm, Vdip_, Vup_);
        const ScalarT active = ONE<RealT> - sdip;
        const ScalarT awake  = Math::inside(vm, Vlow_, Vblkh_);
        const ScalarT vsafe  = Math::max(vm, Vdiv_);
        const ScalarT vcr    = vtr - Rc_ * ir + Xc_ * ii;
        const ScalarT vci    = vti - Rc_ * ii - Xc_ * ir;
        const ScalarT vldc   = std::sqrt(vcr * vcr + vci * vci);
        const ScalarT pq     = pq_on_ + sdip * (frt_on_ - pq_on_);
        const ScalarT iqmin  = -std::sqrt(iqmax * iqmax + Ieps_ * Ieps_);
        const ScalarT qlo    = Vmin_ + q2_on_ * (iqmin - Vmin_);
        const ScalarT qhi    = Vmax_ + q2_on_ * (iqmax - Vmax_);
        const ScalarT eq     = pi_on_ * (qsel - qgen);
        const ScalarT uq     = Kqp_ * eq + xpiq;
        const ScalarT ev     = q_on_ * pi_on_ * vpiq + direct_on_ * Math::clamp(qsel + Vref1_, Vmin_, Vmax_) - q_on_ * vcomp;
        const ScalarT uv     = Kvp_ * ev + xpiv;
        const ScalarT ih     = this->toComponentBase(pq * ipcmd + (ONE<RealT> - pq) * iqcmd);
        const ScalarT porder = prl + speed_on_ * omega * prl;
        const ScalarT ep     = pe_on_ * (porder - pm);
        const ScalarT up     = Kpp_ * ep + xpip;
        const ScalarT pin    = pe_on_ * Math::clamp(up, Pmin_, Pmax_) + (ONE<RealT> - pe_on_) * porder;

        f[VM]     = -vm_dot + (ec - vm) / Trv_;
        f[PM]     = -pm_dot + (pe - pm) / Tp_;
        f[XPIQ]   = -xpiq_dot + active * awmoving(uq, Kqi_ * eq, qlo, qhi);
        f[XPIV]   = -xpiv_dot + active * awmoving(uv, Kvi_ * ev, iqmin, iqmax);
        f[QV]     = -qv_dot + lag_on_ * active * (qsel / vsafe - qv) / Tiq_;
        f[PORD]   = -pord_dot + active * Math::antiwindup(pord, (pin - pord) / Tpord_, Pmin_, Pmax_);
        f[VCOMP]  = -vcomp_dot + (vcmp_on_ * vldc + (ONE<RealT> - vcmp_on_) * (ec + Kc_ * qgen) - vcomp) / Tr1_;
        f[XPIP]   = -xpip_dot + Kpi_ * Math::antiwindup(up, ep, Pmin_, Pmax_);
        f[PRL]    = -prl_dot + Math::clamp((pref - prl) / Trl_, dPmin_, dPmax_);
        f[IQINJ]  = -iqinj + Math::clamp(kqv_ * Math::deadband2(Vref_ - vm, dbd1_, dbd2_), Iql1_, Iqh1_);
        f[QSEL]   = -qsel + Math::clamp((pf_on_ * pm + (ONE<RealT> - pf_on_) * direct_on_) * qext + (ONE<RealT> - pf_on_) * (ONE<RealT> - direct_on_) * this->toComponentBase(qext), QVmin_, QVmax_);
        f[VPIQ]   = -vpiq + clampMoving(uq, qlo, qhi);
        f[IQTAB]  = -iqtab + Iq1_ + Math::linseg(vm, Vq1_, Vq2_, Iq2_ - Iq1_) + Math::linseg(vm, Vq2_, Vq3_, Iq3_ - Iq2_) + Math::linseg(vm, Vq3_, Vq4_, Iq4_ - Iq3_) + Math::linseg(vm, Vq4_, Vq5_, Iq5_ - Iq4_) + Math::linseg(vm, Vq5_, Vq6_, Iq6_ - Iq5_) + Math::linseg(vm, Vq6_, Vq7_, Iq7_ - Iq6_) + Math::linseg(vm, Vq7_, Vq8_, Iq8_ - Iq7_) + Math::linseg(vm, Vq8_, Vq9_, Iq9_ - Iq8_) + Math::linseg(vm, Vq9_, Vq10_, Iq10_ - Iq9_);
        f[IPTAB]  = -iptab + Ip1_ + Math::linseg(vm, Vp1_, Vp2_, Ip2_ - Ip1_) + Math::linseg(vm, Vp2_, Vp3_, Ip3_ - Ip2_) + Math::linseg(vm, Vp3_, Vp4_, Ip4_ - Ip3_) + Math::linseg(vm, Vp4_, Vp5_, Ip5_ - Ip4_) + Math::linseg(vm, Vp5_, Vp6_, Ip6_ - Ip5_) + Math::linseg(vm, Vp6_, Vp7_, Ip7_ - Ip6_) + Math::linseg(vm, Vp7_, Vp8_, Ip8_ - Ip7_) + Math::linseg(vm, Vp8_, Vp9_, Ip9_ - Ip8_) + Math::linseg(vm, Vp9_, Vp10_, Ip10_ - Ip9_);
        f[ICIRC]  = -icirc + sqrtramp((Imax_ - ih) * (Imax_ + ih));
        f[IQMAX]  = -iqmax + awake * Math::min(pq * icirc + (ONE<RealT> - pq) * Imax_, iqtab);
        f[IPMAX]  = -ipmax + awake * Math::min(pq * Imax_ + (ONE<RealT> - pq) * icirc, iptab);
        f[IQBASE] = -iqbase + clampMoving(uv, iqmin, iqmax);
        f[IQRAW]  = -iqraw + q_on_ * iqbase + q2_on_ * vpiq + lag_on_ * qv + iqinj;
        f[IQCMD]  = -this->toComponentBase(iqcmd) + clampMoving(iqraw, iqmin, iqmax);
        f[IPCMD]  = -this->toComponentBase(ipcmd) + clampMoving((pord + paux) / vsafe, -Ke_ * ipmax, ipmax);

        return 0;
      }

      //
      //  Private methods
      //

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
      typename Reece<scalar_type, index_type>::RealT Reece<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
      {
        const RealT mu = Math::MU<RealT>;
        return value + (std::log(-std::expm1(-mu * (value - lower))) - std::log(-std::expm1(-mu * (upper - value)))) / mu;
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
      __attribute__((always_inline)) inline scalar_type Reece<scalar_type, index_type>::awmoving(ScalarT x, ScalarT f, ScalarT lower, ScalarT upper)
      {
        const ScalarT above = Math::above(x - lower, ZERO<RealT>);
        const ScalarT below = Math::below(x - upper, ZERO<RealT>);
        return (above * below + (ONE<RealT> - below) * Math::sigmoid(-f) + (ONE<RealT> - above) * Math::sigmoid(f)) * f;
      }

      /**
       * @brief Smooth clamp between moving limits
       *
       * Math::clamp asserts the order of the limits, which solver iterates can violate at zero current.
       *
       * @param[in] x Argument.
       * @param[in] lower Lower limit.
       * @param[in] upper Upper limit.
       * @return Limited argument.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Reece<scalar_type, index_type>::clampMoving(ScalarT x, ScalarT lower, ScalarT upper)
      {
        return lower + Math::ramp(x - lower) - Math::ramp(x - upper);
      }

      /**
       * @brief Smooth nonnegative square root
       *
       * Differentiable where the current circle closes.
       *
       * @param[in] x Argument.
       * @return Square root of the positive part of @p x.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Reece<scalar_type, index_type>::sqrtramp(ScalarT x)
      {
        const RealT   width  = ONE<RealT> / Math::MU<RealT>;
        const RealT   knee   = static_cast<RealT>(1.0e-6);
        const ScalarT hinged = HALF<RealT> * (x + std::sqrt(x * x + knee * knee));
        return hinged / std::sqrt(hinged + width * width);
      }

      /**
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Reece<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Reece");

        Vcmpflag_  = reader.readBool(Params::Vcmpflag).value_or(Vcmpflag_);
        PfFlag_    = reader.readBool(Params::PfFlag).value_or(PfFlag_);
        VFlag_     = reader.readBool(Params::VFlag).value_or(VFlag_);
        QFlag_     = reader.readInteger(Params::QFlag).value_or(QFlag_);
        PEflag_    = reader.readBool(Params::PEflag).value_or(PEflag_);
        Pflag_     = reader.readBool(Params::Pflag).value_or(Pflag_);
        Pqflag_    = reader.readBool(Params::Pqflag).value_or(Pqflag_);
        PqflagFRT_ = reader.readBool(Params::PqflagFRT).value_or(PqflagFRT_);
        MVABase_   = reader.readReal(Params::MVABase).value_or(MVABase_);
        Vdip_      = reader.readNonNegative(Params::Vdip).value_or(Vdip_);
        Vup_       = reader.readReal(Params::Vup).value_or(Vup_);
        Trv_       = reader.readNonNegative(Params::Trv).value_or(Trv_);
        dbd1_      = reader.readReal(Params::dbd1).value_or(dbd1_);
        dbd2_      = reader.readReal(Params::dbd2).value_or(dbd2_);
        kqv_       = reader.readNonNegative(Params::kqv).value_or(kqv_);
        Iqh1_      = reader.readReal(Params::Iqh1).value_or(Iqh1_);
        Iql1_      = reader.readReal(Params::Iql1).value_or(Iql1_);
        Vref0_     = reader.readNonNegative(Params::Vref0).value_or(Vref0_);
        Iqfrz_     = reader.readReal(Params::Iqfrz).value_or(Iqfrz_);
        Thld_      = reader.readReal(Params::Thld).value_or(Thld_);
        Thld2_     = reader.readReal(Params::Thld2).value_or(Thld2_);
        Tp_        = reader.readNonNegative(Params::Tp).value_or(Tp_);
        QVmax_     = reader.readReal(Params::QVmax).value_or(QVmax_);
        QVmin_     = reader.readReal(Params::QVmin).value_or(QVmin_);
        Vmax_      = reader.readReal(Params::Vmax).value_or(Vmax_);
        Vmin_      = reader.readReal(Params::Vmin).value_or(Vmin_);
        Kqp_       = reader.readNonNegative(Params::Kqp).value_or(Kqp_);
        Kqi_       = reader.readNonNegative(Params::Kqi).value_or(Kqi_);
        Kpp_       = reader.readNonNegative(Params::Kpp).value_or(Kpp_);
        Kpi_       = reader.readNonNegative(Params::Kpi).value_or(Kpi_);
        Kvp_       = reader.readNonNegative(Params::Kvp).value_or(Kvp_);
        Kvi_       = reader.readNonNegative(Params::Kvi).value_or(Kvi_);
        Vref1_     = reader.readReal(Params::Vref1).value_or(Vref1_);
        Tiq_       = reader.readNonNegative(Params::Tiq).value_or(Tiq_);
        dPmax_     = reader.readReal(Params::dPmax).value_or(dPmax_);
        dPmin_     = reader.readReal(Params::dPmin).value_or(dPmin_);
        Pmax_      = reader.readReal(Params::Pmax).value_or(Pmax_);
        Pmin_      = reader.readReal(Params::Pmin).value_or(Pmin_);
        Imax_      = reader.readReal(Params::Imax).value_or(Imax_);
        Tpord_     = reader.readNonNegative(Params::Tpord).value_or(Tpord_);
        Rc_        = reader.readReal(Params::Rc).value_or(Rc_);
        Xc_        = reader.readReal(Params::Xc).value_or(Xc_);
        Tr1_       = reader.readNonNegative(Params::Tr1).value_or(Tr1_);
        Kc_        = reader.readReal(Params::Kc).value_or(Kc_);
        Ke_        = reader.readNonNegative(Params::Ke).value_or(Ke_);
        Vblkh_     = reader.readReal(Params::Vblkh).value_or(Vblkh_);
        Vblkl_     = reader.readNonNegative(Params::Vblkl).value_or(Vblkl_);
        Tblkdelay_ = reader.readReal(Params::Tblkdelay).value_or(Tblkdelay_);
        Vq1_       = reader.readReal(Params::Vq1).value_or(Vq1_);
        Iq1_       = reader.readReal(Params::Iq1).value_or(Iq1_);
        Vq2_       = reader.readReal(Params::Vq2).value_or(Vq2_);
        Iq2_       = reader.readReal(Params::Iq2).value_or(Iq2_);
        Vq3_       = reader.readReal(Params::Vq3).value_or(Vq3_);
        Iq3_       = reader.readReal(Params::Iq3).value_or(Iq3_);
        Vq4_       = reader.readReal(Params::Vq4).value_or(Vq4_);
        Iq4_       = reader.readReal(Params::Iq4).value_or(Iq4_);
        Vq5_       = reader.readReal(Params::Vq5).value_or(Vq5_);
        Iq5_       = reader.readReal(Params::Iq5).value_or(Iq5_);
        Vq6_       = reader.readReal(Params::Vq6).value_or(Vq6_);
        Iq6_       = reader.readReal(Params::Iq6).value_or(Iq6_);
        Vq7_       = reader.readReal(Params::Vq7).value_or(Vq7_);
        Iq7_       = reader.readReal(Params::Iq7).value_or(Iq7_);
        Vq8_       = reader.readReal(Params::Vq8).value_or(Vq8_);
        Iq8_       = reader.readReal(Params::Iq8).value_or(Iq8_);
        Vq9_       = reader.readReal(Params::Vq9).value_or(Vq9_);
        Iq9_       = reader.readReal(Params::Iq9).value_or(Iq9_);
        Vq10_      = reader.readReal(Params::Vq10).value_or(Vq10_);
        Iq10_      = reader.readReal(Params::Iq10).value_or(Iq10_);
        Vp1_       = reader.readReal(Params::Vp1).value_or(Vp1_);
        Ip1_       = reader.readReal(Params::Ip1).value_or(Ip1_);
        Vp2_       = reader.readReal(Params::Vp2).value_or(Vp2_);
        Ip2_       = reader.readReal(Params::Ip2).value_or(Ip2_);
        Vp3_       = reader.readReal(Params::Vp3).value_or(Vp3_);
        Ip3_       = reader.readReal(Params::Ip3).value_or(Ip3_);
        Vp4_       = reader.readReal(Params::Vp4).value_or(Vp4_);
        Ip4_       = reader.readReal(Params::Ip4).value_or(Ip4_);
        Vp5_       = reader.readReal(Params::Vp5).value_or(Vp5_);
        Ip5_       = reader.readReal(Params::Ip5).value_or(Ip5_);
        Vp6_       = reader.readReal(Params::Vp6).value_or(Vp6_);
        Ip6_       = reader.readReal(Params::Ip6).value_or(Ip6_);
        Vp7_       = reader.readReal(Params::Vp7).value_or(Vp7_);
        Ip7_       = reader.readReal(Params::Ip7).value_or(Ip7_);
        Vp8_       = reader.readReal(Params::Vp8).value_or(Vp8_);
        Ip8_       = reader.readReal(Params::Ip8).value_or(Ip8_);
        Vp9_       = reader.readReal(Params::Vp9).value_or(Vp9_);
        Ip9_       = reader.readReal(Params::Ip9).value_or(Ip9_);
        Vp10_      = reader.readReal(Params::Vp10).value_or(Vp10_);
        Ip10_      = reader.readReal(Params::Ip10).value_or(Ip10_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Reece<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::iqcmd, [this]
                      { return y_.getData()[static_cast<size_t>(ReeceInternalVariables::IQCMD)]; });
        monitor_->set(Variable::ipcmd, [this]
                      { return y_.getData()[static_cast<size_t>(ReeceInternalVariables::IPCMD)]; });
        monitor_->set(Variable::vmeas, [this]
                      { return y_.getData()[static_cast<size_t>(ReeceInternalVariables::VM)]; });
        monitor_->set(Variable::pmeas, [this]
                      { return y_.getData()[static_cast<size_t>(ReeceInternalVariables::PM)]; });
        monitor_->set(Variable::vcomp, [this]
                      { return y_.getData()[static_cast<size_t>(ReeceInternalVariables::VCOMP)]; });
        monitor_->set(Variable::pord, [this]
                      { return y_.getData()[static_cast<size_t>(ReeceInternalVariables::PORD)]; });
        monitor_->set(Variable::qref, [this]
                      { return y_.getData()[static_cast<size_t>(ReeceInternalVariables::QSEL)]; });
        monitor_->set(Variable::sdip, [this]
                      { return Math::outside(y_.getData()[static_cast<size_t>(ReeceInternalVariables::VM)], Vdip_, Vup_); });
        monitor_->set(Variable::iqmax, [this]
                      { return y_.getData()[static_cast<size_t>(ReeceInternalVariables::IQMAX)]; });
        monitor_->set(Variable::ipmax, [this]
                      { return y_.getData()[static_cast<size_t>(ReeceInternalVariables::IPMAX)]; });
        monitor_->set(Variable::iqv, [this]
                      { return y_.getData()[static_cast<size_t>(ReeceInternalVariables::IQINJ)]; });
        monitor_->set(Variable::vqctrl, [this]
                      { return y_.getData()[static_cast<size_t>(ReeceInternalVariables::VPIQ)]; });
        monitor_->set(Variable::iqbase, [this]
                      { return y_.getData()[static_cast<size_t>(ReeceInternalVariables::IQBASE)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Reece<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Reece: Trv, Tp, Tiq, Tpord, and Tr1 below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Reece<scalar_type, index_type>::setDerivedParameters()
      {
        if (Trv_ < TIME_CONSTANT_MINIMUM || Tp_ < TIME_CONSTANT_MINIMUM || Tiq_ < TIME_CONSTANT_MINIMUM || Tpord_ < TIME_CONSTANT_MINIMUM || Tr1_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Trv_   = std::max(Trv_, TIME_CONSTANT_MINIMUM);
        Tp_    = std::max(Tp_, TIME_CONSTANT_MINIMUM);
        Tiq_   = std::max(Tiq_, TIME_CONSTANT_MINIMUM);
        Tpord_ = std::max(Tpord_, TIME_CONSTANT_MINIMUM);
        Tr1_   = std::max(Tr1_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(MVABase_ * static_cast<RealT>(1.0e6));

        if (Vcmpflag_)
        {
          vcmp_on_ = ONE<RealT>;
        }
        if (QFlag_ == 1)
        {
          q_on_ = ONE<RealT>;
        }
        if (QFlag_ == 2)
        {
          q2_on_ = ONE<RealT>;
        }
        lag_on_ = ONE<RealT> - q_on_ - q2_on_;
        if (QFlag_ == 2 || (QFlag_ == 1 && VFlag_))
        {
          pi_on_ = ONE<RealT>;
        }
        if (QFlag_ == 1 && !VFlag_)
        {
          direct_on_ = ONE<RealT>;
        }
        if (PEflag_)
        {
          pe_on_ = ONE<RealT>;
        }
        if (PqflagFRT_)
        {
          frt_on_ = ONE<RealT>;
        }
        if (PfFlag_)
        {
          pf_on_ = ONE<RealT>;
        }
        if (Pqflag_)
        {
          pq_on_ = ONE<RealT>;
        }
        if (Pflag_)
        {
          speed_on_ = ONE<RealT>;
        }
        Vlow_ = Vblkl_;
        if (Vblkl_ == ZERO<RealT>)
        {
          Vlow_ = -ONE<RealT>;
        }
        Ieps_ = static_cast<RealT>(1.0e-6);
        Vdiv_ = static_cast<RealT>(0.01);
        // Unused points continue the table at its last current
        {
          RealT* const voltage[] = {&Vq1_, &Vq2_, &Vq3_, &Vq4_, &Vq5_, &Vq6_, &Vq7_, &Vq8_, &Vq9_, &Vq10_};
          RealT* const current[] = {&Iq1_, &Iq2_, &Iq3_, &Iq4_, &Iq5_, &Iq6_, &Iq7_, &Iq8_, &Iq9_, &Iq10_};
          if (Vq1_ == ZERO<RealT> && Iq1_ == ZERO<RealT> && Vq2_ == ZERO<RealT> && Iq2_ == ZERO<RealT>)
          {
            Iq1_ = Imax_ + ONE<RealT>;
          }
          for (size_t k = 1; k < 10; ++k)
          {
            if (*voltage[k] == ZERO<RealT> && *current[k] == ZERO<RealT>)
            {
              *voltage[k] = *voltage[k - 1] + static_cast<RealT>(100.0);
              *current[k] = *current[k - 1];
            }
          }
        }
        {
          RealT* const voltage[] = {&Vp1_, &Vp2_, &Vp3_, &Vp4_, &Vp5_, &Vp6_, &Vp7_, &Vp8_, &Vp9_, &Vp10_};
          RealT* const current[] = {&Ip1_, &Ip2_, &Ip3_, &Ip4_, &Ip5_, &Ip6_, &Ip7_, &Ip8_, &Ip9_, &Ip10_};
          if (Vp1_ == ZERO<RealT> && Ip1_ == ZERO<RealT> && Vp2_ == ZERO<RealT> && Ip2_ == ZERO<RealT>)
          {
            Ip1_ = Imax_ + ONE<RealT>;
          }
          for (size_t k = 1; k < 10; ++k)
          {
            if (*voltage[k] == ZERO<RealT> && *current[k] == ZERO<RealT>)
            {
              *voltage[k] = *voltage[k - 1] + static_cast<RealT>(100.0);
              *current[k] = *current[k - 1];
            }
          }
        }
        Trl_ = static_cast<RealT>(0.01);
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Reece<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Reece<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
