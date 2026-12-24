/**
 * @file ReecaImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the REECA electrical control model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REECA/Reeca.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REECA/ReecaData.hpp>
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
       * @brief Construct a REECA electrical control from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Reeca<scalar_type, index_type>::Reeca(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<ReecaInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Reeca<scalar_type, index_type>::~Reeca()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Reeca<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Reeca<scalar_type, index_type>::allocate()
      {
        const auto IQCMD = static_cast<size_t>(ReecaInternalVariables::IQCMD);
        const auto IPCMD = static_cast<size_t>(ReecaInternalVariables::IPCMD);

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

        const auto signal_size = Utilities::enum_size<ReecaExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<ReecaSignalOutputs::iqcmd>())
        {
          port.link(&y[IQCMD], &(this->getVariableIndex(static_cast<IdxT>(IQCMD))));
        }
        if (auto port = ports_.out.template get<ReecaSignalOutputs::ipcmd>())
        {
          port.link(&y[IPCMD], &(this->getVariableIndex(static_cast<IdxT>(IPCMD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the REECA configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Reeca<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Reeca");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "MVABase must be positive");
        checks.check(Vdip_ < Vup_, "Vdip must be less than Vup");
        checks.check(dbd1_ <= ZERO<RealT> && dbd2_ >= ZERO<RealT>, "dbd1 must be nonpositive and dbd2 nonnegative");
        checks.check(Iql1_ <= Iqh1_, "Iql1 must not exceed Iqh1");
        checks.check(Thld_ == ZERO<RealT> && Thld2_ == ZERO<RealT>, "Thld and Thld2 must be 0; timed actions after a voltage dip are not modeled");
        checks.check(Qmin_ < Qmax_, "Qmin must be less than Qmax");
        checks.check(Vmin_ < Vmax_, "Vmin must be less than Vmax");
        checks.check(dPmin_ < ZERO<RealT> && dPmax_ > ZERO<RealT>, "dPmin must be negative and dPmax positive");
        checks.check(Pmin_ < Pmax_, "Pmin must be less than Pmax");
        checks.check(Imax_ > ZERO<RealT>, "Imax must be positive");
        checks.check(vq1_ < vq2_ && vq2_ < vq3_ && vq3_ < vq4_, "vq1 to vq4 must be strictly increasing");
        checks.check(vp1_ < vp2_ && vp2_ < vp3_ && vp3_ < vp4_, "vp1 to vp4 must be strictly increasing");
        checks.check(lq1_ >= ZERO<RealT> && lq2_ >= ZERO<RealT> && lq3_ >= ZERO<RealT> && lq4_ >= ZERO<RealT>, "lq1 to lq4 must be nonnegative");
        checks.check(lp1_ >= ZERO<RealT> && lp2_ >= ZERO<RealT> && lp3_ >= ZERO<RealT> && lp4_ >= ZERO<RealT>, "lp1 to lp4 must be nonnegative");
        checks.check(!Pflag_ || ports_.in.template get<ReecaSignalInputs::speed>().connected(), "Pflag needs the speed input signal");
        checks.check(ports_.out.template get<ReecaSignalOutputs::iqcmd>().connected(), "iqcmd output signal must be assigned");
        checks.check(ports_.out.template get<ReecaSignalOutputs::ipcmd>().connected(), "ipcmd output signal must be assigned");
        checks.check(ports_.in.template get<ReecaSignalInputs::pe>().connected(), "pe input signal must be assigned");
        checks.check(ports_.in.template get<ReecaSignalInputs::qgen>().connected(), "qgen input signal must be assigned");

        auto check_attached_signal = [&]<ReecaSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<ReecaSignalInputs::speed>("speed");
        check_attached_signal.template operator()<ReecaSignalInputs::pe>("pe");
        check_attached_signal.template operator()<ReecaSignalInputs::qgen>("qgen");
        check_attached_signal.template operator()<ReecaSignalInputs::qext>("qext");
        check_attached_signal.template operator()<ReecaSignalInputs::pfaref>("pfaref");
        check_attached_signal.template operator()<ReecaSignalInputs::pref>("pref");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Reeca<scalar_type, index_type>::initialize()
      {
        const auto VM     = static_cast<size_t>(ReecaInternalVariables::VM);
        const auto PM     = static_cast<size_t>(ReecaInternalVariables::PM);
        const auto XPIQ   = static_cast<size_t>(ReecaInternalVariables::XPIQ);
        const auto XPIV   = static_cast<size_t>(ReecaInternalVariables::XPIV);
        const auto QV     = static_cast<size_t>(ReecaInternalVariables::QV);
        const auto PORD   = static_cast<size_t>(ReecaInternalVariables::PORD);
        const auto IQINJ  = static_cast<size_t>(ReecaInternalVariables::IQINJ);
        const auto IQV    = static_cast<size_t>(ReecaInternalVariables::IQV);
        const auto QSEL   = static_cast<size_t>(ReecaInternalVariables::QSEL);
        const auto VPIQ   = static_cast<size_t>(ReecaInternalVariables::VPIQ);
        const auto IQTAB  = static_cast<size_t>(ReecaInternalVariables::IQTAB);
        const auto IPTAB  = static_cast<size_t>(ReecaInternalVariables::IPTAB);
        const auto ICIRC  = static_cast<size_t>(ReecaInternalVariables::ICIRC);
        const auto IQMAX  = static_cast<size_t>(ReecaInternalVariables::IQMAX);
        const auto IPMAX  = static_cast<size_t>(ReecaInternalVariables::IPMAX);
        const auto IQBASE = static_cast<size_t>(ReecaInternalVariables::IQBASE);
        const auto IQRAW  = static_cast<size_t>(ReecaInternalVariables::IQRAW);
        const auto IQCMD  = static_cast<size_t>(ReecaInternalVariables::IQCMD);
        const auto IPCMD  = static_cast<size_t>(ReecaInternalVariables::IPCMD);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Reeca: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT iqcmd = static_cast<RealT>(y[IQCMD]);
        const RealT ipcmd = static_cast<RealT>(y[IPCMD]);
        const RealT ec    = static_cast<RealT>(std::sqrt(Vr() * Vr() + Vi() * Vi()));

        if (auto port = ports_.in.template get<ReecaSignalInputs::speed>())
        {
          omega_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<ReecaSignalInputs::pe>())
        {
          pe_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<ReecaSignalInputs::qgen>())
        {
          qgen_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT omega = static_cast<RealT>(omega_set_);
        const RealT pe    = this->toComponentBase(static_cast<RealT>(pe_set_));
        const RealT qgen  = this->toComponentBase(static_cast<RealT>(qgen_set_));

        ret = std::isfinite(iqcmd) && std::isfinite(ipcmd) && std::isfinite(ec) && std::isfinite(omega) && std::isfinite(pe) && std::isfinite(qgen);
        if (!ret)
        {
          Log::error() << "Reeca: initial values must be finite\n";
          return 1;
        }

        ret = ec > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Reeca: initial bus voltage must be nonzero\n";
          return 1;
        }

        const RealT vm = ec;
        const RealT pm = pe;
        Vref_          = Vref0_;
        if (Vref0_ == ZERO<RealT>)
        {
          Vref_ = ec;
        }
        const RealT iqv   = Math::clamp(kqv_ * Math::deadband2(Vref_ - vm, dbd1_, dbd2_), Iql1_, Iqh1_);
        const RealT iqinj = Math::outside(ec, Vdip_, Vup_) * iqv;
        const RealT iq    = this->toComponentBase(iqcmd);
        const RealT ip    = this->toComponentBase(ipcmd);
        const RealT ih    = pq_on_ * ip + (ONE<RealT> - pq_on_) * iq;
        const RealT icirc = static_cast<RealT>(sqrtramp(static_cast<ScalarT>((Imax_ - ih) * (Imax_ + ih))));
        const RealT iqtab = lq1_ + Math::linseg(vm, vq1_, vq2_, lq2_ - lq1_) + Math::linseg(vm, vq2_, vq3_, lq3_ - lq2_) + Math::linseg(vm, vq3_, vq4_, lq4_ - lq3_);
        const RealT iptab = lp1_ + Math::linseg(vm, vp1_, vp2_, lp2_ - lp1_) + Math::linseg(vm, vp2_, vp3_, lp3_ - lp2_) + Math::linseg(vm, vp3_, vp4_, lp4_ - lp3_);
        const RealT iqmax = Math::min(pq_on_ * icirc + (ONE<RealT> - pq_on_) * Imax_, iqtab);
        const RealT ipmax = Math::min(pq_on_ * Imax_ + (ONE<RealT> - pq_on_) * icirc, iptab);

        ret = std::abs(iq) < iqmax && ip > ZERO<RealT> && ip < ipmax;
        if (!ret)
        {
          Log::error() << "Reeca: initial current commands exceed the current limits\n";
          return 1;
        }

        const RealT iqraw = inverseClamp(iq, -iqmax, iqmax);
        const RealT vsafe = Math::max(vm, Vdiv_);
        const RealT pord  = vsafe * inverseClamp(ip, ZERO<RealT>, ipmax);

        ret = pord >= Pmin_ && pord <= Pmax_;
        if (!ret)
        {
          Log::error() << "Reeca: initial active-power order is outside Pmin and Pmax\n";
          return 1;
        }

        const RealT iqctl = iqraw - iqinj;

        ret = q_on_ == ZERO<RealT> || std::abs(iqctl) < iqmax;
        if (!ret)
        {
          Log::error() << "Reeca: initial voltage-control output exceeds the reactive-current limit\n";
          return 1;
        }

        ret = q_on_ == ZERO<RealT> || (vm > Vmin_ && vm < Vmax_);
        if (!ret)
        {
          Log::error() << "Reeca: initial terminal voltage is outside Vmin and Vmax\n";
          return 1;
        }

        ret = pi_on_ == ZERO<RealT> || (qgen > Qmin_ && qgen < Qmax_);
        if (!ret)
        {
          Log::error() << "Reeca: initial reactive power is outside Qmin and Qmax\n";
          return 1;
        }

        RealT selected  = vsafe * iqctl;
        RealT integralq = Math::clamp(vm, Vmin_, Vmax_);
        RealT integralv = ZERO<RealT>;
        if (direct_on_ > ZERO<RealT>)
        {
          selected = inverseClamp(vm, Vmin_, Vmax_) - Vref1_;
        }
        if (pi_on_ > ZERO<RealT>)
        {
          selected  = inverseClamp(qgen, Qmin_, Qmax_);
          integralq = inverseClamp(vm, Vmin_, Vmax_);
        }
        if (q_on_ > ZERO<RealT>)
        {
          integralv = inverseClamp(iqctl, -iqmax, iqmax);
        }
        const RealT qsel   = selected;
        const RealT qv     = (ONE<RealT> - q_on_) * iqctl;
        const RealT xpiq   = integralq;
        const RealT xpiv   = integralv;
        const RealT vpiq   = Math::clamp(xpiq, Vmin_, Vmax_);
        const RealT iqbase = Math::clamp(xpiv, -iqmax, iqmax);

        ret = pf_on_ == ZERO<RealT> || pm != ZERO<RealT> || qsel == ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Reeca: power-factor control needs nonzero initial active power\n";
          return 1;
        }

        RealT angle = ZERO<RealT>;
        if (pm != ZERO<RealT>)
        {
          angle = std::atan(qsel / pm);
        }
        RealT reference = this->toSystemBase(qsel);
        if (direct_on_ > ZERO<RealT>)
        {
          reference = qsel;
        }
        const RealT gain = ONE<RealT> + speed_on_ * omega;

        ret = gain > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Reeca: initial generator speed must be positive\n";
          return 1;
        }

        y[VM]     = vm;
        y[PM]     = pm;
        y[XPIQ]   = xpiq;
        y[XPIV]   = xpiv;
        y[QV]     = qv;
        y[PORD]   = pord;
        y[IQINJ]  = iqinj;
        y[IQV]    = iqv;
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
        if (auto port = ports_.in.template get<ReecaSignalInputs::qext>())
        {
          port.writeValue(qext_set_);
        }
        pfaref_set_ = angle;
        if (auto port = ports_.in.template get<ReecaSignalInputs::pfaref>())
        {
          port.writeValue(pfaref_set_);
        }
        pref_set_ = this->toSystemBase((pord + Tpord_ * inverseClamp(ZERO<RealT>, dPmin_, dPmax_)) / gain);
        if (auto port = ports_.in.template get<ReecaSignalInputs::pref>())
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
      int Reeca<scalar_type, index_type>::tagDifferentiable()
      {
        const auto VM    = static_cast<size_t>(ReecaInternalVariables::VM);
        const auto PM    = static_cast<size_t>(ReecaInternalVariables::PM);
        const auto XPIQ  = static_cast<size_t>(ReecaInternalVariables::XPIQ);
        const auto XPIV  = static_cast<size_t>(ReecaInternalVariables::XPIV);
        const auto QV    = static_cast<size_t>(ReecaInternalVariables::QV);
        const auto PORD  = static_cast<size_t>(ReecaInternalVariables::PORD);
        const auto IQINJ = static_cast<size_t>(ReecaInternalVariables::IQINJ);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VM]    = true;
        tag_[PM]    = true;
        tag_[XPIQ]  = true;
        tag_[XPIV]  = true;
        tag_[QV]    = true;
        tag_[PORD]  = true;
        tag_[IQINJ] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Reeca<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Reeca<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA  = static_cast<size_t>(ReecaExternalVariables::OMEGA);
        const auto PE     = static_cast<size_t>(ReecaExternalVariables::PE);
        const auto QGEN   = static_cast<size_t>(ReecaExternalVariables::QGEN);
        const auto QEXT   = static_cast<size_t>(ReecaExternalVariables::QEXT);
        const auto PFAREF = static_cast<size_t>(ReecaExternalVariables::PFAREF);
        const auto PREF   = static_cast<size_t>(ReecaExternalVariables::PREF);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<ReecaSignalInputs::speed>())
        {
          ws_indices_[OMEGA] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<ReecaSignalInputs::pe>())
        {
          ws_indices_[PE] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<ReecaSignalInputs::qgen>())
        {
          ws_indices_[QGEN] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<ReecaSignalInputs::qext>())
        {
          ws_indices_[QEXT] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<ReecaSignalInputs::pfaref>())
        {
          ws_indices_[PFAREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<ReecaSignalInputs::pref>())
        {
          ws_indices_[PREF] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Reeca<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA  = static_cast<size_t>(ReecaExternalVariables::OMEGA);
        const auto PE     = static_cast<size_t>(ReecaExternalVariables::PE);
        const auto QGEN   = static_cast<size_t>(ReecaExternalVariables::QGEN);
        const auto QEXT   = static_cast<size_t>(ReecaExternalVariables::QEXT);
        const auto PFAREF = static_cast<size_t>(ReecaExternalVariables::PFAREF);
        const auto PREF   = static_cast<size_t>(ReecaExternalVariables::PREF);

        auto* ws = ws_.getData();

        ws[OMEGA]  = omega_set_;
        ws[PE]     = pe_set_;
        ws[QGEN]   = qgen_set_;
        ws[QEXT]   = qext_set_;
        ws[PFAREF] = pfaref_set_;
        ws[PREF]   = pref_set_;

        if (auto port = ports_.in.template get<ReecaSignalInputs::speed>())
        {
          ws[OMEGA] = port.readSignal();
        }
        if (auto port = ports_.in.template get<ReecaSignalInputs::pe>())
        {
          ws[PE] = port.readSignal();
        }
        if (auto port = ports_.in.template get<ReecaSignalInputs::qgen>())
        {
          ws[QGEN] = port.readSignal();
        }
        if (auto port = ports_.in.template get<ReecaSignalInputs::qext>())
        {
          ws[QEXT] = port.readSignal();
        }
        if (auto port = ports_.in.template get<ReecaSignalInputs::pfaref>())
        {
          ws[PFAREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<ReecaSignalInputs::pref>())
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
      const Model::VariableMonitorBase* Reeca<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Reeca<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto VM     = static_cast<size_t>(ReecaInternalVariables::VM);
        const auto PM     = static_cast<size_t>(ReecaInternalVariables::PM);
        const auto XPIQ   = static_cast<size_t>(ReecaInternalVariables::XPIQ);
        const auto XPIV   = static_cast<size_t>(ReecaInternalVariables::XPIV);
        const auto QV     = static_cast<size_t>(ReecaInternalVariables::QV);
        const auto PORD   = static_cast<size_t>(ReecaInternalVariables::PORD);
        const auto IQINJ  = static_cast<size_t>(ReecaInternalVariables::IQINJ);
        const auto IQV    = static_cast<size_t>(ReecaInternalVariables::IQV);
        const auto QSEL   = static_cast<size_t>(ReecaInternalVariables::QSEL);
        const auto VPIQ   = static_cast<size_t>(ReecaInternalVariables::VPIQ);
        const auto IQTAB  = static_cast<size_t>(ReecaInternalVariables::IQTAB);
        const auto IPTAB  = static_cast<size_t>(ReecaInternalVariables::IPTAB);
        const auto ICIRC  = static_cast<size_t>(ReecaInternalVariables::ICIRC);
        const auto IQMAX  = static_cast<size_t>(ReecaInternalVariables::IQMAX);
        const auto IPMAX  = static_cast<size_t>(ReecaInternalVariables::IPMAX);
        const auto IQBASE = static_cast<size_t>(ReecaInternalVariables::IQBASE);
        const auto IQRAW  = static_cast<size_t>(ReecaInternalVariables::IQRAW);
        const auto IQCMD  = static_cast<size_t>(ReecaInternalVariables::IQCMD);
        const auto IPCMD  = static_cast<size_t>(ReecaInternalVariables::IPCMD);

        const auto OMEGA  = static_cast<size_t>(ReecaExternalVariables::OMEGA);
        const auto PE     = static_cast<size_t>(ReecaExternalVariables::PE);
        const auto QGEN   = static_cast<size_t>(ReecaExternalVariables::QGEN);
        const auto QEXT   = static_cast<size_t>(ReecaExternalVariables::QEXT);
        const auto PFAREF = static_cast<size_t>(ReecaExternalVariables::PFAREF);
        const auto PREF   = static_cast<size_t>(ReecaExternalVariables::PREF);

        const ScalarT vm     = y[VM];
        const ScalarT pm     = y[PM];
        const ScalarT xpiq   = y[XPIQ];
        const ScalarT xpiv   = y[XPIV];
        const ScalarT qv     = y[QV];
        const ScalarT pord   = y[PORD];
        const ScalarT iqinj  = y[IQINJ];
        const ScalarT iqv    = y[IQV];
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
        const ScalarT iqinj_dot = yp[IQINJ];

        const ScalarT omega  = ws[OMEGA];
        const ScalarT pe     = this->toComponentBase(ws[PE]);
        const ScalarT qgen   = this->toComponentBase(ws[QGEN]);
        const ScalarT qext   = ws[QEXT];
        const ScalarT pfaref = ws[PFAREF];
        const ScalarT pref   = this->toComponentBase(ws[PREF]);

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);

        const ScalarT sdip   = Math::outside(ec, Vdip_, Vup_);
        const ScalarT active = ONE<RealT> - sdip;
        const ScalarT vsafe  = Math::max(vm, Vdiv_);
        const ScalarT eq     = pi_on_ * (Math::clamp(qsel, Qmin_, Qmax_) - qgen);
        const ScalarT uq     = Kqp_ * eq + xpiq;
        const ScalarT ev     = pi_on_ * vpiq + direct_on_ * Math::clamp(qsel + Vref1_, Vmin_, Vmax_) - q_on_ * vm;
        const ScalarT uv     = Kvp_ * ev + xpiv;
        const ScalarT ih     = this->toComponentBase(pq_on_ * ipcmd + (ONE<RealT> - pq_on_) * iqcmd);
        const ScalarT porder = pref + speed_on_ * omega * pref;

        f[VM]     = -vm_dot + (ec - vm) / Trv_;
        f[PM]     = -pm_dot + (pe - pm) / Tp_;
        f[XPIQ]   = -xpiq_dot + Kqi_ * active * Math::antiwindup(uq, eq, Vmin_, Vmax_);
        f[XPIV]   = -xpiv_dot + active * awmoving(uv, Kvi_ * ev, -iqmax, iqmax);
        f[QV]     = -qv_dot + (ONE<RealT> - q_on_) * active * (qsel / vsafe - qv) / Tiq_;
        f[PORD]   = -pord_dot + active * Math::antiwindup(pord, Math::clamp((porder - pord) / Tpord_, dPmin_, dPmax_), Pmin_, Pmax_);
        f[IQINJ]  = -iqinj_dot + (sdip * iqv - iqinj) / TIME_CONSTANT_MINIMUM;
        f[IQV]    = -iqv + Math::clamp(kqv_ * Math::deadband2(Vref_ - vm, dbd1_, dbd2_), Iql1_, Iqh1_);
        f[QSEL]   = -qsel + pf_on_ * pm * std::tan(pfaref) + (ONE<RealT> - pf_on_) * (direct_on_ * qext + (ONE<RealT> - direct_on_) * this->toComponentBase(qext));
        f[VPIQ]   = -vpiq + Math::clamp(uq, Vmin_, Vmax_);
        f[IQTAB]  = -iqtab + lq1_ + Math::linseg(vm, vq1_, vq2_, lq2_ - lq1_) + Math::linseg(vm, vq2_, vq3_, lq3_ - lq2_) + Math::linseg(vm, vq3_, vq4_, lq4_ - lq3_);
        f[IPTAB]  = -iptab + lp1_ + Math::linseg(vm, vp1_, vp2_, lp2_ - lp1_) + Math::linseg(vm, vp2_, vp3_, lp3_ - lp2_) + Math::linseg(vm, vp3_, vp4_, lp4_ - lp3_);
        f[ICIRC]  = -icirc + sqrtramp((Imax_ - ih) * (Imax_ + ih));
        f[IQMAX]  = -iqmax + Math::min(pq_on_ * icirc + (ONE<RealT> - pq_on_) * Imax_, iqtab);
        f[IPMAX]  = -ipmax + Math::min(pq_on_ * Imax_ + (ONE<RealT> - pq_on_) * icirc, iptab);
        f[IQBASE] = -iqbase + clampMoving(uv, -iqmax, iqmax);
        f[IQRAW]  = -iqraw + q_on_ * iqbase + (ONE<RealT> - q_on_) * qv + iqinj;
        f[IQCMD]  = -this->toComponentBase(iqcmd) + clampMoving(iqraw, -iqmax, iqmax);
        f[IPCMD]  = -this->toComponentBase(ipcmd) + clampMoving(pord / vsafe, static_cast<ScalarT>(ZERO<RealT>), ipmax);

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
      typename Reeca<scalar_type, index_type>::RealT Reeca<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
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
      __attribute__((always_inline)) inline scalar_type Reeca<scalar_type, index_type>::awmoving(ScalarT x, ScalarT f, ScalarT lower, ScalarT upper)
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
      __attribute__((always_inline)) inline scalar_type Reeca<scalar_type, index_type>::clampMoving(ScalarT x, ScalarT lower, ScalarT upper)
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
      __attribute__((always_inline)) inline scalar_type Reeca<scalar_type, index_type>::sqrtramp(ScalarT x)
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
      void Reeca<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Reeca");

        PfFlag_  = reader.readBool(Params::PfFlag).value_or(PfFlag_);
        VFlag_   = reader.readBool(Params::VFlag).value_or(VFlag_);
        QFlag_   = reader.readBool(Params::QFlag).value_or(QFlag_);
        Pqflag_  = reader.readBool(Params::Pqflag).value_or(Pqflag_);
        Pflag_   = reader.readBool(Params::Pflag).value_or(Pflag_);
        Vdip_    = reader.readNonNegative(Params::Vdip).value_or(Vdip_);
        Vup_     = reader.readReal(Params::Vup).value_or(Vup_);
        Trv_     = reader.readNonNegative(Params::Trv).value_or(Trv_);
        dbd1_    = reader.readReal(Params::dbd1).value_or(dbd1_);
        dbd2_    = reader.readReal(Params::dbd2).value_or(dbd2_);
        kqv_     = reader.readNonNegative(Params::kqv).value_or(kqv_);
        Iqh1_    = reader.readReal(Params::Iqh1).value_or(Iqh1_);
        Iql1_    = reader.readReal(Params::Iql1).value_or(Iql1_);
        Vref0_   = reader.readNonNegative(Params::Vref0).value_or(Vref0_);
        Iqfrz_   = reader.readReal(Params::Iqfrz).value_or(Iqfrz_);
        Thld_    = reader.readReal(Params::Thld).value_or(Thld_);
        Thld2_   = reader.readReal(Params::Thld2).value_or(Thld2_);
        Tp_      = reader.readNonNegative(Params::Tp).value_or(Tp_);
        Qmax_    = reader.readReal(Params::Qmax).value_or(Qmax_);
        Qmin_    = reader.readReal(Params::Qmin).value_or(Qmin_);
        Vmax_    = reader.readReal(Params::Vmax).value_or(Vmax_);
        Vmin_    = reader.readReal(Params::Vmin).value_or(Vmin_);
        Kqp_     = reader.readNonNegative(Params::Kqp).value_or(Kqp_);
        Kqi_     = reader.readNonNegative(Params::Kqi).value_or(Kqi_);
        Kvp_     = reader.readNonNegative(Params::Kvp).value_or(Kvp_);
        Kvi_     = reader.readNonNegative(Params::Kvi).value_or(Kvi_);
        Vref1_   = reader.readReal(Params::Vref1).value_or(Vref1_);
        Tiq_     = reader.readNonNegative(Params::Tiq).value_or(Tiq_);
        dPmax_   = reader.readReal(Params::dPmax).value_or(dPmax_);
        dPmin_   = reader.readReal(Params::dPmin).value_or(dPmin_);
        Pmax_    = reader.readReal(Params::Pmax).value_or(Pmax_);
        Pmin_    = reader.readReal(Params::Pmin).value_or(Pmin_);
        Tpord_   = reader.readNonNegative(Params::Tpord).value_or(Tpord_);
        Imax_    = reader.readReal(Params::Imax).value_or(Imax_);
        vq1_     = reader.readReal(Params::vq1).value_or(vq1_);
        lq1_     = reader.readReal(Params::lq1).value_or(lq1_);
        vq2_     = reader.readReal(Params::vq2).value_or(vq2_);
        lq2_     = reader.readReal(Params::lq2).value_or(lq2_);
        vq3_     = reader.readReal(Params::vq3).value_or(vq3_);
        lq3_     = reader.readReal(Params::lq3).value_or(lq3_);
        vq4_     = reader.readReal(Params::vq4).value_or(vq4_);
        lq4_     = reader.readReal(Params::lq4).value_or(lq4_);
        vp1_     = reader.readReal(Params::vp1).value_or(vp1_);
        lp1_     = reader.readReal(Params::lp1).value_or(lp1_);
        vp2_     = reader.readReal(Params::vp2).value_or(vp2_);
        lp2_     = reader.readReal(Params::lp2).value_or(lp2_);
        vp3_     = reader.readReal(Params::vp3).value_or(vp3_);
        lp3_     = reader.readReal(Params::lp3).value_or(lp3_);
        vp4_     = reader.readReal(Params::vp4).value_or(vp4_);
        lp4_     = reader.readReal(Params::lp4).value_or(lp4_);
        MVABase_ = reader.readReal(Params::MVABase).value_or(MVABase_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Reeca<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::iqcmd, [this]
                      { return y_.getData()[static_cast<size_t>(ReecaInternalVariables::IQCMD)]; });
        monitor_->set(Variable::ipcmd, [this]
                      { return y_.getData()[static_cast<size_t>(ReecaInternalVariables::IPCMD)]; });
        monitor_->set(Variable::vmeas, [this]
                      { return y_.getData()[static_cast<size_t>(ReecaInternalVariables::VM)]; });
        monitor_->set(Variable::pmeas, [this]
                      { return y_.getData()[static_cast<size_t>(ReecaInternalVariables::PM)]; });
        monitor_->set(Variable::piq, [this]
                      { return y_.getData()[static_cast<size_t>(ReecaInternalVariables::XPIQ)]; });
        monitor_->set(Variable::piv, [this]
                      { return y_.getData()[static_cast<size_t>(ReecaInternalVariables::XPIV)]; });
        monitor_->set(Variable::qv, [this]
                      { return y_.getData()[static_cast<size_t>(ReecaInternalVariables::QV)]; });
        monitor_->set(Variable::pord, [this]
                      { return y_.getData()[static_cast<size_t>(ReecaInternalVariables::PORD)]; });
        monitor_->set(Variable::qref, [this]
                      { return y_.getData()[static_cast<size_t>(ReecaInternalVariables::QSEL)]; });
        monitor_->set(Variable::sdip, [this]
                      { return Math::outside(std::sqrt(Vr() * Vr() + Vi() * Vi()), Vdip_, Vup_); });
        monitor_->set(Variable::iqmax, [this]
                      { return y_.getData()[static_cast<size_t>(ReecaInternalVariables::IQMAX)]; });
        monitor_->set(Variable::ipmax, [this]
                      { return y_.getData()[static_cast<size_t>(ReecaInternalVariables::IPMAX)]; });
        monitor_->set(Variable::iqv, [this]
                      { return y_.getData()[static_cast<size_t>(ReecaInternalVariables::IQV)]; });
        monitor_->set(Variable::vqctrl, [this]
                      { return y_.getData()[static_cast<size_t>(ReecaInternalVariables::VPIQ)]; });
        monitor_->set(Variable::iqbase, [this]
                      { return y_.getData()[static_cast<size_t>(ReecaInternalVariables::IQBASE)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Reeca<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Reeca: Trv, Tp, Tiq, and Tpord below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Reeca<scalar_type, index_type>::setDerivedParameters()
      {
        if (Trv_ < TIME_CONSTANT_MINIMUM || Tp_ < TIME_CONSTANT_MINIMUM || Tiq_ < TIME_CONSTANT_MINIMUM || Tpord_ < TIME_CONSTANT_MINIMUM)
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

        this->setComponentBase(MVABase_ * static_cast<RealT>(1.0e6));

        if (PfFlag_)
        {
          pf_on_ = ONE<RealT>;
        }
        if (QFlag_)
        {
          q_on_ = ONE<RealT>;
        }
        if (QFlag_ && VFlag_)
        {
          pi_on_ = ONE<RealT>;
        }
        if (QFlag_ && !VFlag_)
        {
          direct_on_ = ONE<RealT>;
        }
        if (Pqflag_)
        {
          pq_on_ = ONE<RealT>;
        }
        if (Pflag_)
        {
          speed_on_ = ONE<RealT>;
        }
        Vdiv_ = static_cast<RealT>(0.01);
        // Unused points continue the table at its last current
        {
          RealT* const voltage[] = {&vq1_, &vq2_, &vq3_, &vq4_};
          RealT* const current[] = {&lq1_, &lq2_, &lq3_, &lq4_};
          if (vq1_ == ZERO<RealT> && lq1_ == ZERO<RealT> && vq2_ == ZERO<RealT> && lq2_ == ZERO<RealT>)
          {
            lq1_ = Imax_ + ONE<RealT>;
          }
          for (size_t k = 1; k < 4; ++k)
          {
            if (*voltage[k] == ZERO<RealT> && *current[k] == ZERO<RealT>)
            {
              *voltage[k] = *voltage[k - 1] + static_cast<RealT>(100.0);
              *current[k] = *current[k - 1];
            }
          }
        }
        {
          RealT* const voltage[] = {&vp1_, &vp2_, &vp3_, &vp4_};
          RealT* const current[] = {&lp1_, &lp2_, &lp3_, &lp4_};
          if (vp1_ == ZERO<RealT> && lp1_ == ZERO<RealT> && vp2_ == ZERO<RealT> && lp2_ == ZERO<RealT>)
          {
            lp1_ = Imax_ + ONE<RealT>;
          }
          for (size_t k = 1; k < 4; ++k)
          {
            if (*voltage[k] == ZERO<RealT> && *current[k] == ZERO<RealT>)
            {
              *voltage[k] = *voltage[k - 1] + static_cast<RealT>(100.0);
              *current[k] = *current[k - 1];
            }
          }
        }
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Reeca<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Reeca<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
