/**
 * @file Indmot1pImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the INDMOT1P load model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Load/INDMOT1P/Indmot1p.hpp>
#include <GridKit/Model/PhasorDynamics/Load/INDMOT1P/Indmot1pData.hpp>
#include <GridKit/Model/PhasorDynamics/TimeConstants.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    using Log = ::GridKit::Utilities::Logger;

    /**
     * @brief Construct a INDMOT1P load from model data
     *
     * @param[in] data Parameters and monitored-variable selections.
     */
    template <typename scalar_type, typename index_type>
    Indmot1p<scalar_type, index_type>::Indmot1p(const ModelDataT& data)
      : monitor_(std::make_unique<MonitorT>(data))
    {
      size_   = static_cast<IdxT>(Utilities::enum_size<Indmot1pInternalVariables>());
      w_size_ = static_cast<IdxT>(Utilities::enum_size<Indmot1pExternalVariables>());
      h_size_ = static_cast<IdxT>(Utilities::enum_size<Indmot1pCouplingTerms>());

      initializeParameters(data);
      initializeMonitor();
    }

    template <typename scalar_type, typename index_type>
    Indmot1p<scalar_type, index_type>::~Indmot1p() = default;

    /**
     * @brief Validate the INDMOT1P configuration
     *
     * @return The configuration checks; passed() when valid.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Indmot1p<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Indmot1p");

      bus_ports_.verify(checks, this->parent_);

      checks.check(Xds_ > ZERO<RealT> && Xqs_ > ZERO<RealT> && Xm_ > ZERO<RealT> && Xr_ > ZERO<RealT>, "Xds, Xqs, Xm, and Xr must be positive");
      checks.check(Rr_ > ZERO<RealT>, "Rr must be positive");
      checks.check(Xqs_ + Xc_ < ZERO<RealT>, "Xc must be negative and above Xqs in magnitude");
      checks.check(n_ > ZERO<RealT>, "n must be positive");
      checks.check(H_ > ZERO<RealT>, "H must be positive");
      checks.check(MBase_ > ZERO<RealT> || LF_ > ZERO<RealT>, "LF must be positive when MBase is zero");
      checks.check((SE1_ == ZERO<RealT> && SE2_ == ZERO<RealT>) || (SE1_ < SE2_ && E1_ < E2_ && E1_ > ZERO<RealT>), "E1 and SE1 must be less than E2 and SE2 when saturation is enabled");

      this->verifySignalInputs(ports_, checks);

      return checks;
    }

    /**
     * @brief Initialize from the values of the state file
     *
     * @return Zero on success; nonzero when the configuration is invalid.
     */
    template <typename scalar_type, typename index_type>
    int Indmot1p<scalar_type, index_type>::initialize()
    {
      if (!this->verifyAndLog())
      {
        Log::error() << "Indmot1p: cannot initialize with invalid configuration\n";
        return 1;
      }
      if (!in_service_)
      {
        return this->initializeOutOfService();
      }

      auto*       y   = y_.getData();
      auto*       w   = w_.getData();
      const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
      w[VR]           = bus->Vr();
      w[VI]           = bus->Vi();

      const ScalarT vr = w[VR];
      const ScalarT vi = w[VI];
      const ScalarT ec = std::sqrt(vr * vr + vi * vi);
      const ScalarT ir{ir_};
      const ScalarT ii{ii_};
      const ScalarT omega{speed_};
      const ScalarT psi{psi_};
      const ScalarT freq{freq_};

      const ScalarT p = -(vr * ir + vi * ii);
      ScalarT       mbase{MBase_ * static_cast<RealT>(1.0e6)};
      if (mbase == ZERO<RealT>)
      {
        mbase = p * va_system_base_ / LF_;
      }
      if (mbase <= ZERO<RealT>)
      {
        Log::error() << "Indmot1p: the motor base needs active power drawn from the bus\n";
        return 1;
      }
      this->setComponentBase(static_cast<RealT>(mbase));

      const ScalarT ksat = ONE<RealT> + Asat_ * Math::qramp(psi - Bsat_);
      const ScalarT wr   = ONE<RealT> + omega;

      // Forward and backward rotor circuits at the initial speed
      const ScalarT xf = tau_ * (freq - wr);
      const ScalarT xb = tau_ * (freq + wr);
      const ScalarT kf = Xm_ / (ksat * ksat + xf * xf);
      const ScalarT kb = Xm_ / (ksat * ksat + xb * xb);

      // Sum and difference of the forward and backward rotor impedances
      const ScalarT half = HALF<RealT> * freq * kr_;
      const ScalarT ur   = half * (kf + kb) * ksat;
      const ScalarT ui   = -half * (kf * xf + kb * xb);
      const ScalarT dr   = half * (kf - kb) * ksat;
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
      const ScalarT psibi = kb * (ksat * ibi - xb * ibr);
      const ScalarT psibr = kb * (ksat * ibr + xb * ibi);
      const ScalarT ifi   = HALF<RealT> * (idi - n_ * iqr);
      const ScalarT ifr   = HALF<RealT> * (idr + n_ * iqi);
      const ScalarT psifi = kf * (ksat * ifi - xf * ifr);
      const ScalarT psifr = kf * (ksat * ifr + xf * ifi);
      const ScalarT isi   = idi + iqi;
      Bsh_                = static_cast<RealT>((this->toComponentBase(vi * ir - vr * ii) - ec * isi) / (ec * ec));
      const ScalarT te    = TWO<RealT> * kr_ * (ifi * psifr - ifr * psifi - ibi * psibr + ibr * psibi);
      Tload_              = static_cast<RealT>(te / (A_ * wr * wr + B_ * wr + C0_ + D_ * std::pow(static_cast<RealT>(wr), E_) + Bpgas_ * wr));

      y[OMEGA]  = speed_;
      y[PSIFR]  = psifr;
      y[PSIFI]  = psifi;
      y[OMEGAD] = omega;
      y[PSIBR]  = psibr;
      y[PSIBI]  = psibi;
      y[IDR]    = idr;
      y[IDI]    = idi;
      y[IQR]    = iqr;
      y[IQI]    = iqi;
      y[Y_IR]   = ir_;
      y[Y_II]   = ii_;

      w[FREQ] = ScalarT{freq_};

      w_.setDataUpdated();
      auto* h = h_.getData();
      h[H_IR] = y[Y_IR];
      h[H_II] = y[Y_II];
      h_.setDataUpdated();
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
    int Indmot1p<scalar_type, index_type>::tagDifferentiable()
    {
      std::fill(tag_.begin(), tag_.end(), false);
      tag_[OMEGA]  = in_service_;
      tag_[PSIFR]  = in_service_;
      tag_[PSIFI]  = in_service_;
      tag_[OMEGAD] = in_service_;
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int Indmot1p<scalar_type, index_type>::setIndices()
    {
      this->setInputIndices(ports_);
      auto*       w_indices = w_indices_.getData();
      auto*       h_indices = h_indices_.getData();
      const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
      bus.setVoltageIndices(&w_indices[VR]);
      bus.setCurrentIndices(&h_indices[H_IR], &h_.getData()[H_IR]);
      h_indices_.setDataUpdated();
      return w_indices_.setDataUpdated();
    }

    template <typename scalar_type, typename index_type>
    void Indmot1p<scalar_type, index_type>::gather()
    {
      this->gatherInputs(ports_);
      auto*       w   = w_.getData();
      const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
      w[VR]           = bus->Vr();
      w[VI]           = bus->Vi();
      w_.setDataUpdated();
    }

    template <typename scalar_type, typename index_type>
    void Indmot1p<scalar_type, index_type>::scatter()
    {
      const auto* h   = h_.getData();
      const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
      if (bus.canScatter())
      {
        bus->Ir() += h[H_IR];
        bus->Ii() += h[H_II];
      }
    }

    template <typename scalar_type, typename index_type>
    int Indmot1p<scalar_type, index_type>::evaluateResidual()
    {
      return this->evaluateResiduals(*this);
    }

    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* Indmot1p<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Indmot1p<scalar_type, index_type>::evaluateInternalResidual(
        const ScalarT* y,
        const ScalarT* yp,
        const ScalarT* w,
        ScalarT*       f)
    {
      if (!in_service_)
      {
        return this->evaluateOutOfService(y, f);
      }

      const ScalarT omega  = y[OMEGA];
      const ScalarT psifr  = y[PSIFR];
      const ScalarT psifi  = y[PSIFI];
      const ScalarT omegad = y[OMEGAD];
      const ScalarT psibr  = y[PSIBR];
      const ScalarT psibi  = y[PSIBI];
      const ScalarT idr    = y[IDR];
      const ScalarT idi    = y[IDI];
      const ScalarT iqr    = y[IQR];
      const ScalarT iqi    = y[IQI];
      const ScalarT ir     = y[Y_IR];
      const ScalarT ii     = y[Y_II];

      const ScalarT omega_dot  = yp[OMEGA];
      const ScalarT psifr_dot  = yp[PSIFR];
      const ScalarT psifi_dot  = yp[PSIFI];
      const ScalarT omegad_dot = yp[OMEGAD];

      const ScalarT freq = w[FREQ];

      const ScalarT vr = w[VR];
      const ScalarT vi = w[VI];

      const ScalarT w0   = static_cast<ScalarT>(TWO<RealT> * std::numbers::pi_v<RealT> * freq_system_base_);
      const ScalarT wr   = ONE<RealT> + omega;
      const ScalarT vt   = std::sqrt(vr * vr + vi * vi + std::numeric_limits<RealT>::epsilon());
      const ScalarT ifr  = HALF<RealT> * (idr + n_ * iqi);
      const ScalarT ifi  = HALF<RealT> * (idi - n_ * iqr);
      const ScalarT ibr  = HALF<RealT> * (idr - n_ * iqi);
      const ScalarT ibi  = HALF<RealT> * (idi + n_ * iqr);
      const ScalarT psi  = std::sqrt(psifr * psifr + psifi * psifi + psibr * psibr + psibi * psibi + std::numeric_limits<RealT>::epsilon());
      const ScalarT ksat = ONE<RealT> + Asat_ * Math::qramp(psi - Bsat_);
      const ScalarT te   = TWO<RealT> * kr_ * (ifi * psifr - ifr * psifi - ibi * psibr + ibr * psibi);
      const ScalarT wexp = std::exp(HALF<RealT> * E_ * std::log(wr * wr + std::numeric_limits<RealT>::epsilon()));
      const ScalarT tm   = Tload_ * (TWO<RealT> * Math::sigmoid(wr) - ONE<RealT>) *(A_ * wr * wr + B_ * wr + C0_ + D_ * wexp + Bpgas_ * (ONE<RealT> + omegad));
      const ScalarT isr  = idr + iqr;
      const ScalarT isi  = idi + iqi;

      f[OMEGA]  = -omega_dot + (te - tm) / (TWO<RealT> * H_);
      f[PSIFR]  = -psifr_dot + w0 * ((Xm_ * ifr - ksat * psifr) / tau_ + (freq - wr) * psifi);
      f[PSIFI]  = -psifi_dot + w0 * ((Xm_ * ifi - ksat * psifi) / tau_ - (freq - wr) * psifr);
      f[OMEGAD] = -omegad_dot + (omega - omegad) / Tpgas_;
      f[PSIBR]  = Xm_ * ibr - ksat * psibr + tau_ * (freq + wr) * psibi;
      f[PSIBI]  = Xm_ * ibi - ksat * psibi - tau_ * (freq + wr) * psibr;
      f[IDR]    = -vt + Rds_ * idr - Xds_ * idi - freq * kr_ * (psifi + psibi);
      f[IDI]    = Rds_ * idi + Xds_ * idr + freq * kr_ * (psifr + psibr);
      f[IQR]    = -vt + Rqs_ * iqr - Xqc_ * iqi - freq * n_ * kr_ * (psifr - psibr);
      f[IQI]    = Rqs_ * iqi + Xqc_ * iqr + freq * n_ * kr_ * (psibi - psifi);
      f[Y_IR]   = -this->toComponentBase(ir) - ((isr * vr - isi * vi) / vt - Bsh_ * vi);
      f[Y_II]   = -this->toComponentBase(ii) - ((isr * vi + isi * vr) / vt + Bsh_ * vr);
      return 0;
    }

    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Indmot1p<scalar_type, index_type>::evaluateCouplingResidual(
        const ScalarT* y,
        const ScalarT*,
        const ScalarT*,
        ScalarT* h)
    {
      h[H_IR] = in_service_ ? y[Y_IR] : ScalarT{0};
      h[H_II] = in_service_ ? y[Y_II] : ScalarT{0};
      return 0;
    }

    //
    //  Private methods
    //

    /**
     * @brief Read the parameters and initial values out of the model data
     *
     * Omitted parameters keep their defaults. The operating point supplies the required values.
     *
     * @param[in] data Parameters and monitored-variable selections.
     */
    template <typename scalar_type, typename index_type>
    void Indmot1p<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using Params       = typename ModelDataT::Parameters;
      using InitialValue = typename ModelDataT::InitialValues;

      const Model::InitialValueReader initial_values(data, "Indmot1p");
      in_service_ = initial_values.readBool(InitialValue::in_service).value_or(true);
      const Model::ParameterReader reader(data, "Indmot1p");

      ir_    = in_service_ ? initial_values.requireReal(InitialValue::ir) : ZERO<RealT>;
      ii_    = in_service_ ? initial_values.requireReal(InitialValue::ii) : ZERO<RealT>;
      speed_ = initial_values.requireReal(InitialValue::speed);
      psi_   = initial_values.requireReal(InitialValue::psi);
      freq_  = initial_values.readReal(InitialValue::freq).value_or(freq_);

      LF_    = reader.readReal(Params::LF).value_or(LF_);
      MBase_ = reader.readNonNegative(Params::MBase).value_or(MBase_);
      Rds_   = reader.readNonNegative(Params::Rds).value_or(Rds_);
      Xds_   = reader.readReal(Params::Xds).value_or(Xds_);
      Rqs_   = reader.readNonNegative(Params::Rqs).value_or(Rqs_);
      Xqs_   = reader.readReal(Params::Xqs).value_or(Xqs_);
      Xc_    = reader.readReal(Params::Xc).value_or(Xc_);
      Xm_    = reader.readReal(Params::Xm).value_or(Xm_);
      n_     = reader.readReal(Params::n).value_or(n_);
      H_     = reader.readReal(Params::H).value_or(H_);
      Rr_    = reader.readReal(Params::Rr).value_or(Rr_);
      Xr_    = reader.readReal(Params::Xr).value_or(Xr_);
      E1_    = reader.readReal(Params::E1).value_or(E1_);
      E2_    = reader.readReal(Params::E2).value_or(E2_);
      SE1_   = reader.readNonNegative(Params::SE1).value_or(SE1_);
      SE2_   = reader.readNonNegative(Params::SE2).value_or(SE2_);
      A_     = reader.readReal(Params::A).value_or(A_);
      B_     = reader.readReal(Params::B).value_or(B_);
      C0_    = reader.readReal(Params::C0).value_or(C0_);
      D_     = reader.readReal(Params::D).value_or(D_);
      E_     = reader.readNonNegative(Params::E).value_or(E_);
      Bpgas_ = reader.readReal(Params::Bpgas).value_or(Bpgas_);
      Tpgas_ = reader.readNonNegative(Params::Tpgas).value_or(Tpgas_);

      setDerivedParameters();
    }

    /**
     * @brief Bind the monitorable variables
     */
    template <typename scalar_type, typename index_type>
    void Indmot1p<scalar_type, index_type>::initializeMonitor()
    {
      using Variable = typename ModelDataT::MonitorableVariables;

      monitor_->set(Variable::ir, [this]
                    { return y_.getData()[Y_IR]; });
      monitor_->set(Variable::ii, [this]
                    { return y_.getData()[Y_II]; });
      monitor_->set(Variable::p, [this]
                    { return w_.getData()[VR] * y_.getData()[Y_IR] + w_.getData()[VI] * y_.getData()[Y_II]; });
      monitor_->set(Variable::q, [this]
                    { return w_.getData()[VI] * y_.getData()[Y_IR] - w_.getData()[VR] * y_.getData()[Y_II]; });
      monitor_->set(Variable::omega, [this]
                    { return y_.getData()[OMEGA]; });
    }

    /**
     * @brief Resolve the parameter-derived constants
     */
    template <typename scalar_type, typename index_type>
    void Indmot1p<scalar_type, index_type>::setDerivedParameters()
    {
      floorTimeConstants<INDMOT1P_MANIFEST>({&Tpgas_});

      if (SE1_ == ZERO<RealT> && E2_ != E1_)
      {
        Bsat_ = E1_;
        Asat_ = SE2_ / ((E2_ - E1_) * (E2_ - E1_));
      }
      else if (SE1_ > ZERO<RealT> && SE2_ > SE1_)
      {
        const RealT root = std::sqrt(SE2_ / SE1_);
        Bsat_            = (root * E1_ - E2_) / (root - ONE<RealT>);
        Asat_            = SE1_ / ((E1_ - Bsat_) * (E1_ - Bsat_));
      }
      tau_ = Xr_ / Rr_;
      kr_  = Xm_ / Xr_;
      Xqc_ = Xqs_ + Xc_;
    }

  } // namespace PhasorDynamics
} // namespace GridKit
