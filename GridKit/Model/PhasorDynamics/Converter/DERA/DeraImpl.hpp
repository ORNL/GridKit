/**
 * @file DeraImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the DERA converter model.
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
#include <GridKit/Model/PhasorDynamics/Converter/DERA/Dera.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/DERA/DeraData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Construct a DERA converter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Dera<scalar_type, index_type>::Dera(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<DeraInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Dera<scalar_type, index_type>::~Dera()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Dera<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Dera<scalar_type, index_type>::allocate()
      {
        const auto IR  = static_cast<size_t>(DeraInternalVariables::IR);
        const auto II  = static_cast<size_t>(DeraInternalVariables::II);
        const auto PBR = static_cast<size_t>(DeraInternalVariables::PBR);
        const auto QBR = static_cast<size_t>(DeraInternalVariables::QBR);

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
        h_.resize(2);
        h_.setToZero();

        const auto signal_size = Utilities::enum_size<DeraExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<DeraSignalOutputs::ir>())
        {
          port.link(&y[IR], &(this->getVariableIndex(static_cast<IdxT>(IR))));
        }
        if (auto port = ports_.out.template get<DeraSignalOutputs::ii>())
        {
          port.link(&y[II], &(this->getVariableIndex(static_cast<IdxT>(II))));
        }
        if (auto port = ports_.out.template get<DeraSignalOutputs::pbranch>())
        {
          port.link(&y[PBR], &(this->getVariableIndex(static_cast<IdxT>(PBR))));
        }
        if (auto port = ports_.out.template get<DeraSignalOutputs::qbranch>())
        {
          port.link(&y[QBR], &(this->getVariableIndex(static_cast<IdxT>(QBR))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the DERA configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Dera<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Dera");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(!FtripFlag_, "FtripFlag must be 0; the timed frequency trip is not modeled");
        checks.check(Vrfrac_ == ONE<RealT>, "Vrfrac must be 1; permanent voltage cut-out is not modeled");
        checks.check(dbd1_ <= ZERO<RealT>, "dbd1 must not be positive");
        checks.check(fdbd1_ <= ZERO<RealT>, "fdbd1 must not be positive");
        checks.check(femin_ < ZERO<RealT> && femax_ > ZERO<RealT>, "femin must be negative and femax positive");
        checks.check(Pmin_ < Pmax_, "Pmin must be less than Pmax");
        checks.check(dPmin_ < ZERO<RealT> && dPmax_ > ZERO<RealT>, "dPmin must be negative and dPmax positive");
        checks.check(Imax_ > ZERO<RealT>, "Imax must be positive");
        checks.check(Vl0_ < Vl1_ && Vl1_ < Vh1_ && Vh1_ < Vh0_, "Vl0, Vl1, Vh1 and Vh0 must be increasing");
        checks.check(rrpwr_ > ZERO<RealT>, "rrpwr must be positive");
        checks.check(Iql1_ < ZERO<RealT> && Iqh1_ > ZERO<RealT>, "Iql1 must be negative and Iqh1 positive");

        auto check_attached_signal = [&]<DeraSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<DeraSignalInputs::freq>("freq");
        check_attached_signal.template operator()<DeraSignalInputs::freqref>("freqref");
        check_attached_signal.template operator()<DeraSignalInputs::pref>("pref");
        check_attached_signal.template operator()<DeraSignalInputs::qref>("qref");
        check_attached_signal.template operator()<DeraSignalInputs::pfaref>("pfaref");

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Dera<scalar_type, index_type>::initialize()
      {
        const auto VMEAS = static_cast<size_t>(DeraInternalVariables::VMEAS);
        const auto PMEAS = static_cast<size_t>(DeraInternalVariables::PMEAS);
        const auto QV    = static_cast<size_t>(DeraInternalVariables::QV);
        const auto IQ    = static_cast<size_t>(DeraInternalVariables::IQ);
        const auto MULT  = static_cast<size_t>(DeraInternalVariables::MULT);
        const auto FMEAS = static_cast<size_t>(DeraInternalVariables::FMEAS);
        const auto XPI   = static_cast<size_t>(DeraInternalVariables::XPI);
        const auto DPORD = static_cast<size_t>(DeraInternalVariables::DPORD);
        const auto PORD  = static_cast<size_t>(DeraInternalVariables::PORD);
        const auto IP    = static_cast<size_t>(DeraInternalVariables::IP);
        const auto PPI   = static_cast<size_t>(DeraInternalVariables::PPI);
        const auto IPCMD = static_cast<size_t>(DeraInternalVariables::IPCMD);
        const auto IQCMD = static_cast<size_t>(DeraInternalVariables::IQCMD);
        const auto IR    = static_cast<size_t>(DeraInternalVariables::IR);
        const auto II    = static_cast<size_t>(DeraInternalVariables::II);
        const auto PBR   = static_cast<size_t>(DeraInternalVariables::PBR);
        const auto QBR   = static_cast<size_t>(DeraInternalVariables::QBR);

        if (!this->verifyAndLog())
        {
          Log::error() << "Dera: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const ScalarT ec = std::sqrt(Vr() * Vr() + Vi() * Vi());
        const ScalarT pbr{pbranch_};
        const ScalarT qbr{qbranch_};
        const ScalarT freq{freq_};
        const ScalarT freqref{freqref_};
        const ScalarT pref{this->toComponentBase(pref_)};
        const ScalarT qref{this->toComponentBase(qref_)};
        const ScalarT pfaref{pfaref_};

        const ScalarT ftrip = Math::linseg(ec, Vl0_, Vl1_, ONE<RealT>) * (ONE<RealT> - Math::linseg(ec, Vh1_, Vh0_, ONE<RealT>));
        const ScalarT mult  = ONE<RealT> + trip_on_ * (ftrip - ONE<RealT>);
        W0_                 = TWO<RealT> * std::numbers::pi_v<RealT> * static_cast<RealT>(freq_system_base_);
        const ScalarT ipt   = this->toComponentBase(pbr / ec);
        const ScalarT iqt   = this->toComponentBase(qbr / ec);
        const ScalarT ipcmd = ipt / mult;
        const ScalarT vdiv  = Math::max(ec, Vdmin_);
        const ScalarT pord  = vdiv * ipcmd;
        const ScalarT pdrp  = droop(Math::deadband2(W0_ * (freqref - freq), W0_ * fdbd1_, W0_ * fdbd2_), Ddn_, Dup_) / W0_;
        const ScalarT epl   = Math::clamp(pref - pord + pdrp, femin_, femax_);

        y[VMEAS] = ec;
        y[PMEAS] = pord;
        y[QV]    = (pf_on_ * pord * std::tan(pfaref) + (ONE<RealT> - pf_on_) * qref) / vdiv;
        y[IQ]    = iqt;
        y[MULT]  = mult;
        y[FMEAS] = freq;
        y[XPI]   = pord;
        y[DPORD] = pord;
        y[PORD]  = pord;
        y[IP]    = ipt;
        y[PPI]   = Math::clamp(Kpg_ * epl + pord, Pmin_, Pmax_);
        y[IPCMD] = ipcmd;
        y[IQCMD] = iqt / mult;
        y[IR]    = ir_;
        y[II]    = ii_;
        y[PBR]   = pbranch_;
        y[QBR]   = qbranch_;

        ports_.in.template get<DeraSignalInputs::freq>().writeValue(ScalarT{freq_});
        ports_.in.template get<DeraSignalInputs::freqref>().writeValue(ScalarT{freqref_});
        ports_.in.template get<DeraSignalInputs::pref>().writeValue(ScalarT{pref_});
        ports_.in.template get<DeraSignalInputs::qref>().writeValue(ScalarT{qref_});
        ports_.in.template get<DeraSignalInputs::pfaref>().writeValue(ScalarT{pfaref_});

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
      int Dera<scalar_type, index_type>::tagDifferentiable()
      {
        const auto VMEAS = static_cast<size_t>(DeraInternalVariables::VMEAS);
        const auto PMEAS = static_cast<size_t>(DeraInternalVariables::PMEAS);
        const auto QV    = static_cast<size_t>(DeraInternalVariables::QV);
        const auto IQ    = static_cast<size_t>(DeraInternalVariables::IQ);
        const auto MULT  = static_cast<size_t>(DeraInternalVariables::MULT);
        const auto FMEAS = static_cast<size_t>(DeraInternalVariables::FMEAS);
        const auto XPI   = static_cast<size_t>(DeraInternalVariables::XPI);
        const auto DPORD = static_cast<size_t>(DeraInternalVariables::DPORD);
        const auto PORD  = static_cast<size_t>(DeraInternalVariables::PORD);
        const auto IP    = static_cast<size_t>(DeraInternalVariables::IP);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VMEAS] = true;
        tag_[PMEAS] = true;
        tag_[QV]    = true;
        tag_[IQ]    = true;
        tag_[MULT]  = true;
        tag_[FMEAS] = true;
        tag_[XPI]   = true;
        tag_[DPORD] = true;
        tag_[PORD]  = true;
        tag_[IP]    = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Dera<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Dera<scalar_type, index_type>::setSignalIndices()
      {
        const auto FREQ    = static_cast<size_t>(DeraExternalVariables::FREQ);
        const auto FREQREF = static_cast<size_t>(DeraExternalVariables::FREQREF);
        const auto PREF    = static_cast<size_t>(DeraExternalVariables::PREF);
        const auto QREF    = static_cast<size_t>(DeraExternalVariables::QREF);
        const auto PFAREF  = static_cast<size_t>(DeraExternalVariables::PFAREF);

        ws_indices_[FREQ]    = ports_.in.template get<DeraSignalInputs::freq>().signalVariableIndex();
        ws_indices_[FREQREF] = ports_.in.template get<DeraSignalInputs::freqref>().signalVariableIndex();
        ws_indices_[PREF]    = ports_.in.template get<DeraSignalInputs::pref>().signalVariableIndex();
        ws_indices_[QREF]    = ports_.in.template get<DeraSignalInputs::qref>().signalVariableIndex();
        ws_indices_[PFAREF]  = ports_.in.template get<DeraSignalInputs::pfaref>().signalVariableIndex();

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Dera<scalar_type, index_type>::evaluateResidual()
      {
        const auto FREQ    = static_cast<size_t>(DeraExternalVariables::FREQ);
        const auto FREQREF = static_cast<size_t>(DeraExternalVariables::FREQREF);
        const auto PREF    = static_cast<size_t>(DeraExternalVariables::PREF);
        const auto QREF    = static_cast<size_t>(DeraExternalVariables::QREF);
        const auto PFAREF  = static_cast<size_t>(DeraExternalVariables::PFAREF);

        auto* ws = ws_.getData();

        ws[FREQ]    = ports_.in.template get<DeraSignalInputs::freq>().readSignal();
        ws[FREQREF] = ports_.in.template get<DeraSignalInputs::freqref>().readSignal();
        ws[PREF]    = ports_.in.template get<DeraSignalInputs::pref>().readSignal();
        ws[QREF]    = ports_.in.template get<DeraSignalInputs::qref>().readSignal();
        ws[PFAREF]  = ports_.in.template get<DeraSignalInputs::pfaref>().readSignal();

        auto* wb = wb_.getData();
        wb[0]    = Vr();
        wb[1]    = Vi();

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();

        evaluateInternalResidual(y, yp, wb, ws, f);
        f_.setDataUpdated();

        auto* h = h_.getData();
        evaluateBusResidual(y, yp, wb, h);
        Ir() += h[0];
        Ii() += h[1];
        if (auto bus = bus_ports_.template get<ModelDataT::Buses::bus>(); bus->size() > 0)
        {
          bus->getResidual().setDataUpdated();
        }

        return 0;
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Dera<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Dera<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto VMEAS = static_cast<size_t>(DeraInternalVariables::VMEAS);
        const auto PMEAS = static_cast<size_t>(DeraInternalVariables::PMEAS);
        const auto QV    = static_cast<size_t>(DeraInternalVariables::QV);
        const auto IQ    = static_cast<size_t>(DeraInternalVariables::IQ);
        const auto MULT  = static_cast<size_t>(DeraInternalVariables::MULT);
        const auto FMEAS = static_cast<size_t>(DeraInternalVariables::FMEAS);
        const auto XPI   = static_cast<size_t>(DeraInternalVariables::XPI);
        const auto DPORD = static_cast<size_t>(DeraInternalVariables::DPORD);
        const auto PORD  = static_cast<size_t>(DeraInternalVariables::PORD);
        const auto IP    = static_cast<size_t>(DeraInternalVariables::IP);
        const auto PPI   = static_cast<size_t>(DeraInternalVariables::PPI);
        const auto IPCMD = static_cast<size_t>(DeraInternalVariables::IPCMD);
        const auto IQCMD = static_cast<size_t>(DeraInternalVariables::IQCMD);
        const auto IR    = static_cast<size_t>(DeraInternalVariables::IR);
        const auto II    = static_cast<size_t>(DeraInternalVariables::II);
        const auto PBR   = static_cast<size_t>(DeraInternalVariables::PBR);
        const auto QBR   = static_cast<size_t>(DeraInternalVariables::QBR);

        const auto FREQ    = static_cast<size_t>(DeraExternalVariables::FREQ);
        const auto FREQREF = static_cast<size_t>(DeraExternalVariables::FREQREF);
        const auto PREF    = static_cast<size_t>(DeraExternalVariables::PREF);
        const auto QREF    = static_cast<size_t>(DeraExternalVariables::QREF);
        const auto PFAREF  = static_cast<size_t>(DeraExternalVariables::PFAREF);

        const ScalarT vmeas = y[VMEAS];
        const ScalarT pmeas = y[PMEAS];
        const ScalarT qv    = y[QV];
        const ScalarT iq    = y[IQ];
        const ScalarT mult  = y[MULT];
        const ScalarT fmeas = y[FMEAS];
        const ScalarT xpi   = y[XPI];
        const ScalarT dpord = y[DPORD];
        const ScalarT pord  = y[PORD];
        const ScalarT ip    = y[IP];
        const ScalarT ppi   = y[PPI];
        const ScalarT ipcmd = y[IPCMD];
        const ScalarT iqcmd = y[IQCMD];
        const ScalarT ir    = y[IR];
        const ScalarT ii    = y[II];
        const ScalarT pbr   = y[PBR];
        const ScalarT qbr   = y[QBR];

        const ScalarT vmeas_dot = yp[VMEAS];
        const ScalarT pmeas_dot = yp[PMEAS];
        const ScalarT qv_dot    = yp[QV];
        const ScalarT iq_dot    = yp[IQ];
        const ScalarT mult_dot  = yp[MULT];
        const ScalarT fmeas_dot = yp[FMEAS];
        const ScalarT xpi_dot   = yp[XPI];
        const ScalarT dpord_dot = yp[DPORD];
        const ScalarT pord_dot  = yp[PORD];
        const ScalarT ip_dot    = yp[IP];

        const ScalarT freq    = ws[FREQ];
        const ScalarT freqref = ws[FREQREF];
        const ScalarT pref    = this->toComponentBase(ws[PREF]);
        const ScalarT qref    = this->toComponentBase(ws[QREF]);
        const ScalarT pfaref  = ws[PFAREF];

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);
        const ScalarT vr = wb[0];
        const ScalarT vi = wb[1];

        const ScalarT vdiv   = Math::max(vmeas, Vdmin_);
        const ScalarT iqv    = Math::clamp(Kqv_ * Math::deadband2(Vref0_ - vmeas, dbd1_, dbd2_), Iql1_, Iqh1_);
        const ScalarT ftrip  = Math::linseg(vmeas, Vl0_, Vl1_, ONE<RealT>) * (ONE<RealT> - Math::linseg(vmeas, Vh1_, Vh0_, ONE<RealT>));
        const ScalarT pdrp   = droop(Math::deadband2(W0_ * (freqref - fmeas), W0_ * fdbd1_, W0_ * fdbd2_), Ddn_, Dup_) / W0_;
        const ScalarT epl    = Math::clamp(pref - pmeas + pdrp, femin_, femax_);
        const ScalarT ih     = pprio_ * ipcmd + (ONE<RealT> - pprio_) * iqcmd;
        const ScalarT circle = sqrtramp((Imax_ - ih) * (Imax_ + ih));
        const ScalarT ipmax  = pprio_ * Imax_ + (ONE<RealT> - pprio_) * circle;
        const ScalarT iqmax  = (ONE<RealT> - pprio_) * Imax_ + pprio_ * circle;
        const ScalarT ipc    = Math::clamp(ip, -Imax_, Imax_);
        const ScalarT iqc    = Math::clamp(iq, -Imax_, Imax_);
        const ScalarT iptm   = pprio_ * Imax_ + (ONE<RealT> - pprio_) * sqrtramp((Imax_ - iqc) * (Imax_ + iqc));
        const ScalarT iqtm   = (ONE<RealT> - pprio_) * Imax_ + pprio_ * sqrtramp((Imax_ - ipc) * (Imax_ + ipc));
        const ScalarT ipt    = clampMoving(ip, -iptm, iptm);
        const ScalarT iqt    = clampMoving(iq, -iqtm, iqtm);

        f[VMEAS] = -vmeas_dot + (ec - vmeas) / Trv_;
        f[PMEAS] = -pmeas_dot + (pord - pmeas) / Tp_;
        f[QV]    = -qv_dot + ((pf_on_ * pmeas * std::tan(pfaref) + (ONE<RealT> - pf_on_) * qref) / vdiv - qv) / Tiq_;
        f[IQ]    = -iq_dot + (mult * iqcmd - iq) / Tg_;
        f[MULT]  = -mult_dot + (ONE<RealT> + trip_on_ * (ftrip - ONE<RealT>) -mult) / Tv_;
        f[FMEAS] = -fmeas_dot + (freq - fmeas) / Trf_;
        f[XPI]   = -xpi_dot + freq_on_ * (ratep_ * (ppi - Math::clamp(xpi, Pmin_, Pmax_)) + intp_ * Math::antiwindup(xpi, epl, Pmin_, Pmax_));
        f[DPORD] = -dpord_dot + Math::clamp((freq_on_ * ppi + (ONE<RealT> - freq_on_) * pref - dpord) / Trl_, dPmin_, dPmax_);
        f[PORD]  = -pord_dot + Math::antiwindup(pord, (dpord - pord) / Tpord_, Pmin_, Pmax_);
        f[IP]    = -ip_dot + rrpwr(ip, (mult * ipcmd - ip) / Tg_, rrpwr_);
        f[PPI]   = -ppi + Math::clamp(Kpg_ * epl + xpi, Pmin_, Pmax_);
        f[IPCMD] = -ipcmd + clampMoving(pord / vdiv, -store_on_ * ipmax, ipmax);
        f[IQCMD] = -iqcmd + clampMoving(qv + iqv, -iqmax, iqmax);
        f[IR]    = -this->toComponentBase(ec * ir) + vr * ipt + vi * iqt;
        f[II]    = -this->toComponentBase(ec * ii) + vi * ipt - vr * iqt;
        f[PBR]   = -pbr + vr * ir + vi * ii;
        f[QBR]   = -qbr + vi * ir - vr * ii;

        return 0;
      }

      /**
       * @brief Evaluate the terminal-current contribution to the bus
       *
       * @param[in] y Internal variables.
       * @param[in] yp Internal derivatives.
       * @param[in] wb Terminal-bus voltage components.
       * @param[out] h Bus-current contributions on system base.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Dera<scalar_type, index_type>::evaluateBusResidual(
          const ScalarT*                  y,
          [[maybe_unused]] const ScalarT* yp,
          [[maybe_unused]] const ScalarT* wb,
          ScalarT*                        h)
      {
        const auto IR = static_cast<size_t>(DeraInternalVariables::IR);
        const auto II = static_cast<size_t>(DeraInternalVariables::II);

        h[0] = y[IR];
        h[1] = y[II];

        return 0;
      }

      //
      //  Private methods
      //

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
      __attribute__((always_inline)) inline scalar_type Dera<scalar_type, index_type>::clampMoving(ScalarT x, ScalarT lower, ScalarT upper)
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
      __attribute__((always_inline)) inline scalar_type Dera<scalar_type, index_type>::sqrtramp(ScalarT x)
      {
        const RealT   width  = ONE<RealT> / Math::MU<RealT>;
        const RealT   knee   = static_cast<RealT>(1.0e-6);
        const ScalarT hinged = HALF<RealT> * (x + std::sqrt(x * x + knee * knee));
        return hinged / std::sqrt(hinged + width * width);
      }

      /**
       * @brief Smooth rate limit in the direction that increases the magnitude
       *
       * @param[in] x State whose sign selects the limited direction.
       * @param[in] f Unconstrained derivative of @p x.
       * @param[in] rate Positive rate limit.
       * @return Rate-limited derivative.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Dera<scalar_type, index_type>::rrpwr(ScalarT x, ScalarT f, RealT rate)
      {
        const ScalarT t     = std::tanh(HALF<RealT> * Math::MU<RealT> * x);
        const ScalarT abs_t = std::abs(t);
        const ScalarT w_pos = HALF<RealT> * t * (t + abs_t);
        const ScalarT w_neg = HALF<RealT> * t * (t - abs_t);
        return f + (ONE<RealT> - w_pos) * Math::ramp(-f - rate) - (ONE<RealT> - w_neg) * Math::ramp(f - rate);
      }

      /**
       * @brief Smooth asymmetric frequency-droop response
       *
       * @param[in] error Frequency error after the deadband.
       * @param[in] down Gain of a negative error.
       * @param[in] up Gain of a positive error.
       * @return Active-power correction.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Dera<scalar_type, index_type>::droop(ScalarT error, RealT down, RealT up)
      {
        return error * (down + (up - down) * Math::sigmoid(error));
      }

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Dera<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Dera");
        const Model::ParameterReader    reader(data, "Dera");

        ir_      = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_      = initial_values.readReal(InitialValue::ii).value_or(ii_);
        pbranch_ = initial_values.readReal(InitialValue::pbranch).value_or(pbranch_);
        qbranch_ = initial_values.readReal(InitialValue::qbranch).value_or(qbranch_);
        freq_    = initial_values.readReal(InitialValue::freq).value_or(freq_);
        freqref_ = initial_values.readReal(InitialValue::freqref).value_or(freqref_);
        pref_    = initial_values.readReal(InitialValue::pref).value_or(pref_);
        qref_    = initial_values.readReal(InitialValue::qref).value_or(qref_);
        pfaref_  = initial_values.readReal(InitialValue::pfaref).value_or(pfaref_);

        mva_       = reader.readReal(Params::mva).value_or(mva_);
        PfFlag_    = reader.readBool(Params::PfFlag).value_or(PfFlag_);
        FreqFlag_  = reader.readBool(Params::FreqFlag).value_or(FreqFlag_);
        PQFlag_    = reader.readBool(Params::PQFlag).value_or(PQFlag_);
        TypeFlag_  = reader.readBool(Params::TypeFlag).value_or(TypeFlag_);
        VtripFlag_ = reader.readBool(Params::VtripFlag).value_or(VtripFlag_);
        FtripFlag_ = reader.readBool(Params::FtripFlag).value_or(FtripFlag_);
        Trv_       = reader.readNonNegative(Params::Trv).value_or(Trv_);
        Trf_       = reader.readNonNegative(Params::Trf).value_or(Trf_);
        dbd1_      = reader.readReal(Params::dbd1).value_or(dbd1_);
        dbd2_      = reader.readNonNegative(Params::dbd2).value_or(dbd2_);
        Kqv_       = reader.readNonNegative(Params::Kqv).value_or(Kqv_);
        Vref0_     = reader.readReal(Params::Vref0).value_or(Vref0_);
        Tp_        = reader.readNonNegative(Params::Tp).value_or(Tp_);
        Tiq_       = reader.readNonNegative(Params::Tiq).value_or(Tiq_);
        Ddn_       = reader.readNonNegative(Params::Ddn).value_or(Ddn_);
        Dup_       = reader.readNonNegative(Params::Dup).value_or(Dup_);
        fdbd1_     = reader.readReal(Params::fdbd1).value_or(fdbd1_);
        fdbd2_     = reader.readNonNegative(Params::fdbd2).value_or(fdbd2_);
        femax_     = reader.readReal(Params::femax).value_or(femax_);
        femin_     = reader.readReal(Params::femin).value_or(femin_);
        Pmax_      = reader.readReal(Params::Pmax).value_or(Pmax_);
        Pmin_      = reader.readReal(Params::Pmin).value_or(Pmin_);
        dPmax_     = reader.readReal(Params::dPmax).value_or(dPmax_);
        dPmin_     = reader.readReal(Params::dPmin).value_or(dPmin_);
        Tpord_     = reader.readNonNegative(Params::Tpord).value_or(Tpord_);
        Kpg_       = reader.readNonNegative(Params::Kpg).value_or(Kpg_);
        Kig_       = reader.readNonNegative(Params::Kig).value_or(Kig_);
        Imax_      = reader.readReal(Params::Imax).value_or(Imax_);
        Vl0_       = reader.readNonNegative(Params::Vl0).value_or(Vl0_);
        Vl1_       = reader.readReal(Params::Vl1).value_or(Vl1_);
        Vh0_       = reader.readReal(Params::Vh0).value_or(Vh0_);
        Vh1_       = reader.readReal(Params::Vh1).value_or(Vh1_);
        Vrfrac_    = reader.readReal(Params::Vrfrac).value_or(Vrfrac_);
        Tv_        = reader.readNonNegative(Params::Tv).value_or(Tv_);
        Tg_        = reader.readNonNegative(Params::Tg).value_or(Tg_);
        rrpwr_     = reader.readReal(Params::rrpwr).value_or(rrpwr_);
        Iqh1_      = reader.readReal(Params::Iqh1).value_or(Iqh1_);
        Iql1_      = reader.readReal(Params::Iql1).value_or(Iql1_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Dera<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::ir, [this]
                      { return y_.getData()[static_cast<size_t>(DeraInternalVariables::IR)]; });
        monitor_->set(Variable::ii, [this]
                      { return y_.getData()[static_cast<size_t>(DeraInternalVariables::II)]; });
        monitor_->set(Variable::p, [this]
                      { return y_.getData()[static_cast<size_t>(DeraInternalVariables::PBR)]; });
        monitor_->set(Variable::q, [this]
                      { return y_.getData()[static_cast<size_t>(DeraInternalVariables::QBR)]; });
        monitor_->set(Variable::ip, [this]
                      { return y_.getData()[static_cast<size_t>(DeraInternalVariables::IP)]; });
        monitor_->set(Variable::iq, [this]
                      { return y_.getData()[static_cast<size_t>(DeraInternalVariables::IQ)]; });
        monitor_->set(Variable::mult, [this]
                      { return y_.getData()[static_cast<size_t>(DeraInternalVariables::MULT)]; });
        monitor_->set(Variable::pord, [this]
                      { return y_.getData()[static_cast<size_t>(DeraInternalVariables::PORD)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Dera<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Dera: Trv, Trf, Tp, Tiq, Tpord, Tv, and Tg below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Dera<scalar_type, index_type>::setDerivedParameters()
      {
        if (Trv_ < TIME_CONSTANT_MINIMUM || Trf_ < TIME_CONSTANT_MINIMUM || Tp_ < TIME_CONSTANT_MINIMUM || Tiq_ < TIME_CONSTANT_MINIMUM || Tpord_ < TIME_CONSTANT_MINIMUM || Tv_ < TIME_CONSTANT_MINIMUM || Tg_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Trv_   = std::max(Trv_, TIME_CONSTANT_MINIMUM);
        Trf_   = std::max(Trf_, TIME_CONSTANT_MINIMUM);
        Tp_    = std::max(Tp_, TIME_CONSTANT_MINIMUM);
        Tiq_   = std::max(Tiq_, TIME_CONSTANT_MINIMUM);
        Tpord_ = std::max(Tpord_, TIME_CONSTANT_MINIMUM);
        Tv_    = std::max(Tv_, TIME_CONSTANT_MINIMUM);
        Tg_    = std::max(Tg_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        if (PfFlag_)
        {
          pf_on_ = ONE<RealT>;
        }
        if (FreqFlag_)
        {
          freq_on_ = ONE<RealT>;
        }
        if (PQFlag_)
        {
          pprio_ = ONE<RealT>;
        }
        if (!TypeFlag_)
        {
          store_on_ = ONE<RealT>;
        }
        if (VtripFlag_)
        {
          trip_on_ = ONE<RealT>;
        }
        if (Kpg_ > ZERO<RealT>)
        {
          ratep_ = Kig_ / Kpg_;
        }
        else
        {
          intp_ = Kig_;
        }
        Vdmin_ = static_cast<RealT>(0.01);
        Trl_   = static_cast<RealT>(0.01);
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Dera<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Dera<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Dera<scalar_type, index_type>::Ir()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Ir();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Dera<scalar_type, index_type>::Ii()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Ii();
      }
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
