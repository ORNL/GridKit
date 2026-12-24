/**
 * @file Indmot1pptrImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the INDMOT1PPTR load model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>
#include <limits>
#include <numbers>
#include <numeric>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Load/INDMOT1PPTR/Indmot1pptr.hpp>
#include <GridKit/Model/PhasorDynamics/Load/INDMOT1PPTR/Indmot1pptrData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    using Log = ::GridKit::Utilities::Logger;

    /**
     * @brief Construct a INDMOT1PPTR load from model data
     *
     * @param[in] data Parameters and monitored-variable selections.
     */
    template <typename scalar_type, typename index_type>
    Indmot1pptr<scalar_type, index_type>::Indmot1pptr(const ModelDataT& data)
      : monitor_(std::make_unique<MonitorT>(data))
    {
      initializeParameters(data);
      initializeMonitor();
      size_ = static_cast<IdxT>(Utilities::enum_size<Indmot1pptrInternalVariables>());
    }

    template <typename scalar_type, typename index_type>
    Indmot1pptr<scalar_type, index_type>::~Indmot1pptr()
    {
    }

    /**
     * @brief Set the component ID
     */
    template <typename scalar_type, typename index_type>
    int Indmot1pptr<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
    {
      gridkit_component_id_ = component_id;
      return 0;
    }

    /**
     * @brief Allocate the model vectors
     */
    template <typename scalar_type, typename index_type>
    int Indmot1pptr<scalar_type, index_type>::allocate()
    {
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

      const auto signal_size = Utilities::enum_size<Indmot1pptrExternalVariables>();
      ws_.resize(static_cast<IdxT>(signal_size));
      ws_.setToZero();
      ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

      for (IdxT j = 0; j < size_; ++j)
      {
        this->setVariableIndex(j, j);
        this->setResidualIndex(j, j);
      }

      allocated_ = true;
      return 0;
    }

    /**
     * @brief Validate the INDMOT1PPTR configuration
     *
     * Operating-point feasibility is checked by initialize().
     *
     * @return The configuration checks; passed() when valid.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Indmot1pptr<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Indmot1pptr");

      bus_ports_.verify(checks);

      checks.check(Xds_ > ZERO<RealT> && Xqs_ > ZERO<RealT> && Xm_ > ZERO<RealT> && Xr_ > ZERO<RealT>, "Xds, Xqs, Xm, and Xr must be positive");
      checks.check(Rr_ > ZERO<RealT>, "Rr must be positive");
      checks.check(Xqs_ + Xc_ < ZERO<RealT>, "Xc must be negative and above Xqs in magnitude");
      checks.check(n_ > ZERO<RealT>, "n must be positive");
      checks.check(H_ > ZERO<RealT>, "H must be positive");
      checks.check(MBase_ > ZERO<RealT> || LF_ > ZERO<RealT>, "LF must be positive when MBase is zero");
      checks.check(V2off_ < V1off_, "V2off must be less than V1off");
      checks.check(V1on_ == V1off_ && V2on_ == V2off_, "V1on must equal V1off and V2on must equal V2off; a separate reconnection curve is not modeled");
      checks.check(Frecon_ == ONE<RealT>, "Frecon must be 1; partial reconnection is not modeled");

      auto check_attached_signal = [&]<Indmot1pptrSignalInputs variable>(const char* name)
      {
        if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
        {
          checks.fail(std::format("{} signal attached with no linked source", name));
        }
      };

      check_attached_signal.template operator()<Indmot1pptrSignalInputs::freq>("freq");

      return checks;
    }

    /**
     * @brief Initialize the steady state from the terminal current
     *
     * @return Zero on success; nonzero when the configuration or operating point is rejected.
     */
    template <typename scalar_type, typename index_type>
    int Indmot1pptr<scalar_type, index_type>::initialize()
    {
      const auto OMEGA = static_cast<size_t>(Indmot1pptrInternalVariables::OMEGA);
      const auto PSIFR = static_cast<size_t>(Indmot1pptrInternalVariables::PSIFR);
      const auto PSIFI = static_cast<size_t>(Indmot1pptrInternalVariables::PSIFI);
      const auto VM    = static_cast<size_t>(Indmot1pptrInternalVariables::VM);
      const auto FRAC  = static_cast<size_t>(Indmot1pptrInternalVariables::FRAC);
      const auto PSIBR = static_cast<size_t>(Indmot1pptrInternalVariables::PSIBR);
      const auto PSIBI = static_cast<size_t>(Indmot1pptrInternalVariables::PSIBI);
      const auto IDR   = static_cast<size_t>(Indmot1pptrInternalVariables::IDR);
      const auto IDI   = static_cast<size_t>(Indmot1pptrInternalVariables::IDI);
      const auto IQR   = static_cast<size_t>(Indmot1pptrInternalVariables::IQR);
      const auto IQI   = static_cast<size_t>(Indmot1pptrInternalVariables::IQI);
      const auto IR    = static_cast<size_t>(Indmot1pptrInternalVariables::IR);
      const auto II    = static_cast<size_t>(Indmot1pptrInternalVariables::II);

      bool ret = this->verifyAndLog();
      if (!ret)
      {
        Log::error() << "Indmot1pptr: cannot initialize with invalid configuration\n";
        return 1;
      }

      auto* y = y_.getData();

      const RealT vr = static_cast<RealT>(Vr());
      const RealT vi = static_cast<RealT>(Vi());
      const RealT ec = std::sqrt(vr * vr + vi * vi);
      const RealT ir = ir_;
      const RealT ii = ii_;

      if (auto port = ports_.in.template get<Indmot1pptrSignalInputs::freq>())
      {
        freq_set_ = static_cast<RealT>(port.readSignal());
      }

      const RealT freq = static_cast<RealT>(freq_set_);

      ret = std::isfinite(vr) && std::isfinite(vi) && std::isfinite(ir) && std::isfinite(ii) && std::isfinite(freq);
      if (!ret)
      {
        Log::error() << "Indmot1pptr: initial values must be finite\n";
        return 1;
      }

      ret = ec > ZERO<RealT>;
      if (!ret)
      {
        Log::error() << "Indmot1pptr: initial bus voltage must be nonzero\n";
        return 1;
      }

      ret = ec > V1off_;
      if (!ret)
      {
        Log::error() << "Indmot1pptr: initial terminal voltage must exceed V1off\n";
        return 1;
      }

      const RealT vm   = ec;
      const RealT frac = Math::linseg(vm, V2off_, V1off_, ONE<RealT>);
      const RealT p    = -(vr * ir + vi * ii);

      ret = p > ZERO<RealT>;
      if (!ret)
      {
        Log::error() << "Indmot1pptr: initial active power must be drawn from the bus\n";
        return 1;
      }

      RealT mbase = MBase_ * static_cast<RealT>(1.0e6);
      if (mbase == ZERO<RealT>)
      {
        mbase = p * va_system_base_ / LF_;
      }
      this->setComponentBase(mbase);

      const RealT load  = this->toComponentBase(p) / frac;
      const RealT ratio = kr_;

      RealT idr{ZERO<RealT>};
      RealT idi{ZERO<RealT>};
      RealT iqr{ZERO<RealT>};
      RealT iqi{ZERO<RealT>};
      RealT psifr{ZERO<RealT>};
      RealT psifi{ZERO<RealT>};
      RealT psibr{ZERO<RealT>};
      RealT psibi{ZERO<RealT>};

      // Solve the steady-state circuit and return the rotor flux magnitude
      auto circuit = [&](RealT speed, RealT value) -> RealT
      {
        const RealT xf = tau_ * (freq - speed);
        const RealT xb = tau_ * (freq + speed);
        const RealT kf = Xm_ / (value * value + xf * xf);
        const RealT kb = Xm_ / (value * value + xb * xb);

        // Sum and difference of the forward and backward rotor impedances
        const RealT half = HALF<RealT> * freq * ratio;
        const RealT ur   = half * (kf + kb) * value;
        const RealT ui   = -half * (kf * xf + kb * xb);
        const RealT wr   = half * (kf - kb) * value;
        const RealT wi   = -half * (kf * xf - kb * xb);

        const RealT dr   = Rds_ - ui;
        const RealT di   = Xds_ + ur;
        const RealT qr   = Rqs_ - n_ * n_ * ui;
        const RealT qi   = Xqc_ + n_ * n_ * ur;
        const RealT detr = dr * qr - di * qi + n_ * n_ * (wr * wr - wi * wi);
        const RealT deti = dr * qi + di * qr + TWO<RealT> * n_ * n_ * wr * wi;
        const RealT det2 = detr * detr + deti * deti;
        const RealT ar   = qr - n_ * wr;
        const RealT ai   = qi - n_ * wi;
        const RealT br   = dr + n_ * wr;
        const RealT bi   = di + n_ * wi;

        idr = ec * (ar * detr + ai * deti) / det2;
        idi = ec * (ai * detr - ar * deti) / det2;
        iqr = ec * (br * detr + bi * deti) / det2;
        iqi = ec * (bi * detr - br * deti) / det2;

        const RealT ifr = HALF<RealT> * (idr + n_ * iqi);
        const RealT ifi = HALF<RealT> * (idi - n_ * iqr);
        const RealT ibr = HALF<RealT> * (idr - n_ * iqi);
        const RealT ibi = HALF<RealT> * (idi + n_ * iqr);
        psifr           = kf * (value * ifr + xf * ifi);
        psifi           = kf * (value * ifi - xf * ifr);
        psibr           = kb * (value * ibr + xb * ibi);
        psibi           = kb * (value * ibi - xb * ibr);
        return std::sqrt(psifr * psifr + psifi * psifi + psibr * psibr + psibi * psibi);
      };

      // Solve the circuit and return the active power
      auto power = [&](RealT slip) -> RealT
      {
        circuit(freq - slip, ONE<RealT>);
        return ec * (idr + iqr);
      };

      constexpr RealT step = static_cast<RealT>(1.0e-3);

      ret = power(ZERO<RealT>) < load;
      if (!ret)
      {
        Log::error() << "Indmot1pptr: initial active power must exceed the no-load loss\n";
        return 1;
      }

      RealT upper = step;
      while (upper < ONE<RealT> && power(upper) < load)
      {
        upper += step;
      }

      ret = upper < ONE<RealT>;
      if (!ret)
      {
        Log::error() << "Indmot1pptr: initial active power must not exceed the pull-out power\n";
        return 1;
      }

      const RealT slip = bisect(upper - step, upper, [&](RealT value)
                                { return power(value) - load; });
      power(slip);

      const RealT speed = freq - slip;
      const RealT te    = ratio * (idi * (psifr - psibr) - idr * (psifi - psibi) - n_ * (iqr * (psifr + psibr) + iqi * (psifi + psibi)));

      ret = te > ZERO<RealT>;
      if (!ret)
      {
        Log::error() << "Indmot1pptr: initial electrical torque must be positive\n";
        return 1;
      }

      Bsh_ = (this->toComponentBase(vi * ir - vr * ii) / frac - ec * (idi + iqi)) / (ec * ec);

      Tload_            = te / std::pow(speed, Etrq_);
      const RealT omega = speed - ONE<RealT>;

      y[OMEGA] = omega;
      y[PSIFR] = psifr;
      y[PSIFI] = psifi;
      y[VM]    = vm;
      y[FRAC]  = frac;
      y[PSIBR] = psibr;
      y[PSIBI] = psibi;
      y[IDR]   = idr;
      y[IDI]   = idi;
      y[IQR]   = iqr;
      y[IQI]   = iqi;
      y[IR]    = ir;
      y[II]    = ii;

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
    int Indmot1pptr<scalar_type, index_type>::tagDifferentiable()
    {
      const auto OMEGA = static_cast<size_t>(Indmot1pptrInternalVariables::OMEGA);
      const auto PSIFR = static_cast<size_t>(Indmot1pptrInternalVariables::PSIFR);
      const auto PSIFI = static_cast<size_t>(Indmot1pptrInternalVariables::PSIFI);
      const auto VM    = static_cast<size_t>(Indmot1pptrInternalVariables::VM);
      const auto FRAC  = static_cast<size_t>(Indmot1pptrInternalVariables::FRAC);

      std::fill(tag_.begin(), tag_.end(), false);
      tag_[OMEGA] = true;
      tag_[PSIFR] = true;
      tag_[PSIFI] = true;
      tag_[VM]    = true;
      tag_[FRAC]  = true;
      return 0;
    }

    /**
     * @brief Set every absolute tolerance to the solver relative tolerance
     */
    template <typename scalar_type, typename index_type>
    int Indmot1pptr<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
      return 0;
    }

    /**
     * @brief Set the system variable indices of the connected signal inputs
     */
    template <typename scalar_type, typename index_type>
    int Indmot1pptr<scalar_type, index_type>::setSignalIndices()
    {
      const auto FREQ = static_cast<size_t>(Indmot1pptrExternalVariables::FREQ);

      std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
      if (auto port = ports_.in.template get<Indmot1pptrSignalInputs::freq>())
      {
        ws_indices_[FREQ] = port.signalVariableIndex();
      }

      return 0;
    }

    /**
     * @brief Refresh the interface values and evaluate the residuals
     */
    template <typename scalar_type, typename index_type>
    int Indmot1pptr<scalar_type, index_type>::evaluateResidual()
    {
      const auto FREQ = static_cast<size_t>(Indmot1pptrExternalVariables::FREQ);

      auto* ws = ws_.getData();

      ws[FREQ] = freq_set_;

      if (auto port = ports_.in.template get<Indmot1pptrSignalInputs::freq>())
      {
        ws[FREQ] = port.readSignal();
      }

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
    const Model::VariableMonitorBase* Indmot1pptr<scalar_type, index_type>::getMonitor() const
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
    __attribute__((always_inline)) inline int Indmot1pptr<scalar_type, index_type>::evaluateInternalResidual(
        const ScalarT* y,
        const ScalarT* yp,
        const ScalarT* wb,
        const ScalarT* ws,
        ScalarT*       f)
    {
      const auto OMEGA = static_cast<size_t>(Indmot1pptrInternalVariables::OMEGA);
      const auto PSIFR = static_cast<size_t>(Indmot1pptrInternalVariables::PSIFR);
      const auto PSIFI = static_cast<size_t>(Indmot1pptrInternalVariables::PSIFI);
      const auto VM    = static_cast<size_t>(Indmot1pptrInternalVariables::VM);
      const auto FRAC  = static_cast<size_t>(Indmot1pptrInternalVariables::FRAC);
      const auto PSIBR = static_cast<size_t>(Indmot1pptrInternalVariables::PSIBR);
      const auto PSIBI = static_cast<size_t>(Indmot1pptrInternalVariables::PSIBI);
      const auto IDR   = static_cast<size_t>(Indmot1pptrInternalVariables::IDR);
      const auto IDI   = static_cast<size_t>(Indmot1pptrInternalVariables::IDI);
      const auto IQR   = static_cast<size_t>(Indmot1pptrInternalVariables::IQR);
      const auto IQI   = static_cast<size_t>(Indmot1pptrInternalVariables::IQI);
      const auto IR    = static_cast<size_t>(Indmot1pptrInternalVariables::IR);
      const auto II    = static_cast<size_t>(Indmot1pptrInternalVariables::II);

      const auto FREQ = static_cast<size_t>(Indmot1pptrExternalVariables::FREQ);

      const ScalarT omega = y[OMEGA];
      const ScalarT psifr = y[PSIFR];
      const ScalarT psifi = y[PSIFI];
      const ScalarT vm    = y[VM];
      const ScalarT frac  = y[FRAC];
      const ScalarT psibr = y[PSIBR];
      const ScalarT psibi = y[PSIBI];
      const ScalarT idr   = y[IDR];
      const ScalarT idi   = y[IDI];
      const ScalarT iqr   = y[IQR];
      const ScalarT iqi   = y[IQI];
      const ScalarT ir    = y[IR];
      const ScalarT ii    = y[II];

      const ScalarT omega_dot = yp[OMEGA];
      const ScalarT psifr_dot = yp[PSIFR];
      const ScalarT psifi_dot = yp[PSIFI];
      const ScalarT vm_dot    = yp[VM];
      const ScalarT frac_dot  = yp[FRAC];

      const ScalarT freq = ws[FREQ];

      const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);
      const ScalarT vr = wb[0];
      const ScalarT vi = wb[1];

      const ScalarT w0    = static_cast<ScalarT>(TWO<RealT> * std::numbers::pi_v<RealT> * freq_system_base_);
      const ScalarT wr    = ONE<RealT> + omega;
      const ScalarT vt    = std::sqrt(vr * vr + vi * vi + std::numeric_limits<RealT>::epsilon());
      const ScalarT ifr   = HALF<RealT> * (idr + n_ * iqi);
      const ScalarT ifi   = HALF<RealT> * (idi - n_ * iqr);
      const ScalarT ibr   = HALF<RealT> * (idr - n_ * iqi);
      const ScalarT ibi   = HALF<RealT> * (idi + n_ * iqr);
      const ScalarT te    = TWO<RealT> * kr_ * (ifi * psifr - ifr * psifi - ibi * psibr + ibr * psibi);
      const ScalarT tm    = Tload_ * (TWO<RealT> * Math::sigmoid(wr) - ONE<RealT>) *std::exp(HALF<RealT> * Etrq_ * std::log(wr * wr + std::numeric_limits<RealT>::epsilon()));
      const ScalarT isr   = idr + iqr;
      const ScalarT isi   = idi + iqi;
      const ScalarT dfrac = Math::linseg(vm, V2off_, V1off_, ONE<RealT>) - frac;
      const ScalarT ttrip = Teps_ + (Tdelay_ - Teps_) * Math::linseg(vm, ZERO<RealT>, Vtw_, ONE<RealT>);
      const ScalarT tused = ttrip + (Trecon_ - ttrip) * Math::sigmoid(dfrac);

      f[OMEGA] = -omega_dot + (te - tm) / (TWO<RealT> * H_);
      f[PSIFR] = -psifr_dot + w0 * ((Xm_ * ifr - psifr) / tau_ + (freq - wr) * psifi);
      f[PSIFI] = -psifi_dot + w0 * ((Xm_ * ifi - psifi) / tau_ - (freq - wr) * psifr);
      f[VM]    = -vm_dot + (ec - vm) / Tv_;
      f[FRAC]  = -frac_dot + dfrac / tused;
      f[PSIBR] = Xm_ * ibr - psibr + tau_ * (freq + wr) * psibi;
      f[PSIBI] = Xm_ * ibi - psibi - tau_ * (freq + wr) * psibr;
      f[IDR]   = -vt + Rds_ * idr - Xds_ * idi - freq * kr_ * (psifi + psibi);
      f[IDI]   = Rds_ * idi + Xds_ * idr + freq * kr_ * (psifr + psibr);
      f[IQR]   = -vt + Rqs_ * iqr - Xqc_ * iqi - freq * n_ * kr_ * (psifr - psibr);
      f[IQI]   = Rqs_ * iqi + Xqc_ * iqr + freq * n_ * kr_ * (psibi - psifi);
      f[IR]    = -this->toComponentBase(ir) - frac * ((isr * vr - isi * vi) / vt - Bsh_ * vi);
      f[II]    = -this->toComponentBase(ii) - frac * ((isr * vi + isi * vr) / vt + Bsh_ * vr);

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
    __attribute__((always_inline)) inline int Indmot1pptr<scalar_type, index_type>::evaluateBusResidual(
        const ScalarT*                  y,
        [[maybe_unused]] const ScalarT* yp,
        [[maybe_unused]] const ScalarT* wb,
        ScalarT*                        h)
    {
      const auto IR = static_cast<size_t>(Indmot1pptrInternalVariables::IR);
      const auto II = static_cast<size_t>(Indmot1pptrInternalVariables::II);

      h[0] = y[IR];
      h[1] = y[II];

      return 0;
    }

    //
    //  Private methods
    //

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
    typename Indmot1pptr<scalar_type, index_type>::RealT Indmot1pptr<scalar_type, index_type>::bisect(RealT a, RealT b, FuncT residual)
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
     * @brief Read the parameters out of the model data
     *
     * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
     *
     * @param[in] data Parameters and monitored-variable selections.
     */
    template <typename scalar_type, typename index_type>
    void Indmot1pptr<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using Params       = typename ModelDataT::Parameters;
      using InitialValue = typename ModelDataT::InitialValues;

      const Model::InitialValueReader initial_values(data, "Indmot1pptr");
      const Model::ParameterReader    reader(data, "Indmot1pptr");

      ir_     = initial_values.readReal(InitialValue::ir).value_or(ir_);
      ii_     = initial_values.readReal(InitialValue::ii).value_or(ii_);
      LF_     = reader.readReal(Params::LF).value_or(LF_);
      MBase_  = reader.readNonNegative(Params::MBase).value_or(MBase_);
      Rds_    = reader.readNonNegative(Params::Rds).value_or(Rds_);
      Xds_    = reader.readReal(Params::Xds).value_or(Xds_);
      Rqs_    = reader.readNonNegative(Params::Rqs).value_or(Rqs_);
      Xqs_    = reader.readReal(Params::Xqs).value_or(Xqs_);
      Xc_     = reader.readReal(Params::Xc).value_or(Xc_);
      Xm_     = reader.readReal(Params::Xm).value_or(Xm_);
      n_      = reader.readReal(Params::n).value_or(n_);
      H_      = reader.readReal(Params::H).value_or(H_);
      Rr_     = reader.readReal(Params::Rr).value_or(Rr_);
      Xr_     = reader.readReal(Params::Xr).value_or(Xr_);
      Etrq_   = reader.readNonNegative(Params::Etrq).value_or(Etrq_);
      Tv_     = reader.readNonNegative(Params::Tv).value_or(Tv_);
      V1off_  = reader.readReal(Params::V1off).value_or(V1off_);
      V2off_  = reader.readNonNegative(Params::V2off).value_or(V2off_);
      V1on_   = reader.readReal(Params::V1on).value_or(V1on_);
      V2on_   = reader.readReal(Params::V2on).value_or(V2on_);
      Frecon_ = reader.readReal(Params::Frecon).value_or(Frecon_);
      Tdelay_ = reader.readNonNegative(Params::Tdelay).value_or(Tdelay_);
      Vtd_    = reader.readNonNegative(Params::Vtd).value_or(Vtd_);
      Trecon_ = reader.readNonNegative(Params::Trecon).value_or(Trecon_);

      setDerivedParameters();
    }

    /**
     * @brief Bind the monitorable variables
     */
    template <typename scalar_type, typename index_type>
    void Indmot1pptr<scalar_type, index_type>::initializeMonitor()
    {
      using Variable = typename ModelDataT::MonitorableVariables;

      monitor_->set(Variable::ir, [this]
                    { return y_.getData()[static_cast<size_t>(Indmot1pptrInternalVariables::IR)]; });
      monitor_->set(Variable::ii, [this]
                    { return y_.getData()[static_cast<size_t>(Indmot1pptrInternalVariables::II)]; });
      monitor_->set(Variable::p, [this]
                    { return Vr() * y_.getData()[static_cast<size_t>(Indmot1pptrInternalVariables::IR)] + Vi() * y_.getData()[static_cast<size_t>(Indmot1pptrInternalVariables::II)]; });
      monitor_->set(Variable::q, [this]
                    { return Vi() * y_.getData()[static_cast<size_t>(Indmot1pptrInternalVariables::IR)] - Vr() * y_.getData()[static_cast<size_t>(Indmot1pptrInternalVariables::II)]; });
      monitor_->set(Variable::omega, [this]
                    { return y_.getData()[static_cast<size_t>(Indmot1pptrInternalVariables::OMEGA)]; });
      monitor_->set(Variable::frac, [this]
                    { return y_.getData()[static_cast<size_t>(Indmot1pptrInternalVariables::FRAC)]; });
    }

    /**
     * @brief Log the time constant warning
     *
     * @note Printed at most once per model type.
     */
    template <typename scalar_type, typename index_type>
    void Indmot1pptr<scalar_type, index_type>::logTimeConstantWarning()
    {
      Log::warning() << "Indmot1pptr: Tv, Tdelay, and Trecon below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
    }

    /**
     * @brief Resolve the parameter-derived constants
     */
    template <typename scalar_type, typename index_type>
    void Indmot1pptr<scalar_type, index_type>::setDerivedParameters()
    {
      if (Tv_ < TIME_CONSTANT_MINIMUM || Tdelay_ < TIME_CONSTANT_MINIMUM || Trecon_ < TIME_CONSTANT_MINIMUM)
      {
        static std::atomic<bool> time_constant_warning_flag_{false};
        if (!time_constant_warning_flag_.exchange(true))
        {
          logTimeConstantWarning();
        }
      }

      Tv_     = std::max(Tv_, TIME_CONSTANT_MINIMUM);
      Tdelay_ = std::max(Tdelay_, TIME_CONSTANT_MINIMUM);
      Trecon_ = std::max(Trecon_, TIME_CONSTANT_MINIMUM);

      tau_  = Xr_ / Rr_;
      Teps_ = TIME_CONSTANT_MINIMUM;
      Vtw_  = std::max(Vtd_, static_cast<RealT>(1.0e-3));
      kr_   = Xm_ / Xr_;
      Xqc_  = Xqs_ + Xc_;
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Indmot1pptr<scalar_type, index_type>::Vr()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Indmot1pptr<scalar_type, index_type>::Vi()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Indmot1pptr<scalar_type, index_type>::Ir()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Ir();
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Indmot1pptr<scalar_type, index_type>::Ii()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Ii();
    }
  } // namespace PhasorDynamics
} // namespace GridKit
