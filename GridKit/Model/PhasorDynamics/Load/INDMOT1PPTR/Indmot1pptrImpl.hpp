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
     * @brief Initialize from the values of the state file
     *
     * @return Zero on success; nonzero when the configuration is invalid.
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

      if (!this->verifyAndLog())
      {
        Log::error() << "Indmot1pptr: cannot initialize with invalid configuration\n";
        return 1;
      }

      auto* y = y_.getData();

      const ScalarT vr = Vr();
      const ScalarT vi = Vi();
      const ScalarT ec = std::sqrt(vr * vr + vi * vi);
      const ScalarT ir{ir_};
      const ScalarT ii{ii_};
      const ScalarT omega{speed_};
      const ScalarT freq{freq_};

      const ScalarT p = -(vr * ir + vi * ii);
      ScalarT       mbase{MBase_ * static_cast<RealT>(1.0e6)};
      if (mbase == ZERO<RealT>)
      {
        mbase = p * va_system_base_ / LF_;
      }
      if (mbase <= ZERO<RealT>)
      {
        Log::error() << "Indmot1pptr: the motor base needs active power drawn from the bus\n";
        return 1;
      }
      this->setComponentBase(static_cast<RealT>(mbase));

      const ScalarT wr = ONE<RealT> + omega;

      // Forward and backward rotor circuits at the initial speed
      const ScalarT xf = tau_ * (freq - wr);
      const ScalarT xb = tau_ * (freq + wr);
      const ScalarT kf = Xm_ / (ONE<RealT> + xf * xf);
      const ScalarT kb = Xm_ / (ONE<RealT> + xb * xb);

      // Sum and difference of the forward and backward rotor impedances
      const ScalarT half = HALF<RealT> * freq * kr_;
      const ScalarT ur   = half * (kf + kb);
      const ScalarT ui   = -half * (kf * xf + kb * xb);
      const ScalarT dr   = half * (kf - kb);
      const ScalarT di   = -half * (kf * xf - kb * xb);

      // Impedances of the main and the auxiliary winding
      const ScalarT zdr  = Rds_ - ui;
      const ScalarT zdi  = Xds_ + ur;
      const ScalarT zqr  = Rqs_ - n_ * n_ * ui;
      const ScalarT zqi  = Xqc_ + n_ * n_ * ur;
      const ScalarT detr = zdr * zqr - zdi * zqi + n_ * n_ * (dr * dr - di * di);
      const ScalarT deti = zdr * zqi + zdi * zqr + TWO<RealT> * n_ * n_ * dr * di;
      const ScalarT det2 = detr * detr + deti * deti;
      const ScalarT idr  = ec * ((zqr - n_ * dr) * detr + (zqi - n_ * di) * deti) / det2;
      const ScalarT idi  = ec * ((zqi - n_ * di) * detr - (zqr - n_ * dr) * deti) / det2;
      const ScalarT iqr  = ec * ((zdr + n_ * dr) * detr + (zdi + n_ * di) * deti) / det2;
      const ScalarT iqi  = ec * ((zdi + n_ * di) * detr - (zdr + n_ * dr) * deti) / det2;

      const ScalarT ibi   = HALF<RealT> * (idi + n_ * iqr);
      const ScalarT ibr   = HALF<RealT> * (idr - n_ * iqi);
      const ScalarT psibi = kb * (ibi - xb * ibr);
      const ScalarT psibr = kb * (ibr + xb * ibi);
      const ScalarT ifi   = HALF<RealT> * (idi - n_ * iqr);
      const ScalarT ifr   = HALF<RealT> * (idr + n_ * iqi);
      const ScalarT psifi = kf * (ifi - xf * ifr);
      const ScalarT psifr = kf * (ifr + xf * ifi);
      const ScalarT te    = TWO<RealT> * kr_ * (ifi * psifr - ifr * psifi - ibi * psibr + ibr * psibi);
      Tload_              = static_cast<RealT>(te / std::pow(static_cast<RealT>(wr), Etrq_));
      const ScalarT frac  = Math::linseg(ec, V2off_, V1off_, ONE<RealT>);
      const ScalarT isi   = idi + iqi;
      Bsh_                = static_cast<RealT>((this->toComponentBase(vi * ir - vr * ii) / frac - ec * isi) / (ec * ec));

      y[OMEGA] = speed_;
      y[PSIFR] = psifr;
      y[PSIFI] = psifi;
      y[VM]    = ec;
      y[FRAC]  = frac;
      y[PSIBR] = psibr;
      y[PSIBI] = psibi;
      y[IDR]   = idr;
      y[IDI]   = idi;
      y[IQR]   = iqr;
      y[IQI]   = iqi;
      y[IR]    = ir_;
      y[II]    = ii_;

      ports_.in.template get<Indmot1pptrSignalInputs::freq>().writeValue(ScalarT{freq_});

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
     * @brief Set the system variable indices of the signal inputs
     */
    template <typename scalar_type, typename index_type>
    int Indmot1pptr<scalar_type, index_type>::setSignalIndices()
    {
      const auto FREQ = static_cast<size_t>(Indmot1pptrExternalVariables::FREQ);

      ws_indices_[FREQ] = ports_.in.template get<Indmot1pptrSignalInputs::freq>().signalVariableIndex();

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

      ws[FREQ] = ports_.in.template get<Indmot1pptrSignalInputs::freq>().readSignal();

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
     * @brief Read the parameters and initial values out of the model data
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

      ir_    = initial_values.readReal(InitialValue::ir).value_or(ir_);
      ii_    = initial_values.readReal(InitialValue::ii).value_or(ii_);
      speed_ = initial_values.readReal(InitialValue::speed).value_or(speed_);
      freq_  = initial_values.readReal(InitialValue::freq).value_or(freq_);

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
