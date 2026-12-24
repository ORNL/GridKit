/**
 * @file GentpjImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the GENTPJ machine model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENTPJ/Gentpj.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENTPJ/GentpjData.hpp>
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
     * @brief Construct a GENTPJ machine from model data
     *
     * @param[in] data Parameters and monitored-variable selections.
     */
    template <typename scalar_type, typename index_type>
    Gentpj<scalar_type, index_type>::Gentpj(const ModelDataT& data)
      : monitor_(std::make_unique<MonitorT>(data))
    {
      size_   = static_cast<IdxT>(Utilities::enum_size<GentpjInternalVariables>());
      w_size_ = static_cast<IdxT>(Utilities::enum_size<GentpjExternalVariables>());
      h_size_ = static_cast<IdxT>(Utilities::enum_size<GentpjCouplingTerms>());

      initializeParameters(data);
      initializeMonitor();
    }

    template <typename scalar_type, typename index_type>
    Gentpj<scalar_type, index_type>::~Gentpj() = default;

    /**
     * @brief Allocate the model vectors and link the output signals
     */
    template <typename scalar_type, typename index_type>
    int Gentpj<scalar_type, index_type>::allocate()
    {
      this->allocateVectors();
      auto* y       = y_.getData();
      auto* indices = y_indices_.getData();

      if (auto port = ports_.out.template get<GentpjSignalOutputs::speed>())
      {
        port.link(&y[OMEGA], &indices[OMEGA]);
      }
      if (auto port = ports_.out.template get<GentpjSignalOutputs::ifd>())
      {
        port.link(&y[IFD], &indices[IFD]);
      }
      if (auto port = ports_.out.template get<GentpjSignalOutputs::pelec>())
      {
        port.link(&y[PE], &indices[PE]);
      }
      if (auto port = ports_.out.template get<GentpjSignalOutputs::ir>())
      {
        port.link(&y[Y_IR], &indices[Y_IR]);
      }
      if (auto port = ports_.out.template get<GentpjSignalOutputs::ii>())
      {
        port.link(&y[Y_II], &indices[Y_II]);
      }
      return 0;
    }

    /**
     * @brief Validate the GENTPJ configuration
     *
     * @return The configuration checks; passed() when valid.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Gentpj<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Gentpj");

      bus_ports_.verify(checks, this->parent_);

      checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
      checks.check(H_ > ZERO<RealT>, "H must be positive");
      checks.check(ZERO<RealT> <= Xl_ && Xl_ <= Xdpp_ && Xl_ <= Xqpp_, "Xl must be non-negative and at most Xdpp and Xqpp");
      checks.check(Xdpp_ < Xdp_ && Xdp_ <= Xd_, "Xdpp, Xdp, and Xd must satisfy Xdpp < Xdp <= Xd");
      checks.check(Xqpp_ < Xqp_ && Xqp_ <= Xq_, "Xqpp, Xqp, and Xq must satisfy Xqpp < Xqp <= Xq");
      checks.check((S10_ == ZERO<RealT> && S12_ == ZERO<RealT>) || S10_ < S12_, "S10 must be less than S12 when saturation is enabled");

      this->verifySignalInputs(ports_, checks);

      return checks;
    }

    /**
     * @brief Initialize from the values of the state file
     *
     * @return Zero on success; nonzero when the configuration is invalid.
     */
    template <typename scalar_type, typename index_type>
    int Gentpj<scalar_type, index_type>::initialize()
    {
      if (!this->verifyAndLog())
      {
        Log::error() << "Gentpj: cannot initialize with invalid configuration\n";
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
      const ScalarT ir{ir_};
      const ScalarT ii{ii_};

      const ScalarT iim   = this->toComponentBase(ii);
      const ScalarT irm   = this->toComponentBase(ir);
      const ScalarT vagi  = vi + Ra_ * iim + Xl_ * irm;
      const ScalarT vagr  = vr + Ra_ * irm - Xl_ * iim;
      const ScalarT psiag = std::sqrt(vagr * vagr + vagi * vagi);
      const ScalarT ksat  = SB_ * Math::qramp(psiag + Kis_ * std::sqrt(irm * irm + iim * iim + std::numeric_limits<RealT>::epsilon()) - SA_);
      const ScalarT satq  = ONE<RealT> + Xq_ / Xd_ * ksat;
      const ScalarT xqss  = Xl_ + (Xq_ - Xl_) / satq;
      const ScalarT delta = std::atan2(vi + Ra_ * iim + xqss * irm, vr + Ra_ * irm - xqss * iim);
      const ScalarT cosd  = std::cos(delta);
      const ScalarT sind  = std::sin(delta);
      const ScalarT id    = this->toComponentBase(ir * sind - ii * cosd);
      const ScalarT iq    = this->toComponentBase(ir * cosd + ii * sind);
      const ScalarT edpp  = (Xq_ - Xqpp_) * iq / satq;
      const ScalarT vqt   = vr * cosd + vi * sind;
      const ScalarT satd  = ONE<RealT> + ksat;
      const ScalarT xds   = Xl_ + (Xdpp_ - Xl_) / satd;
      const ScalarT eqpp  = vqt + Ra_ * iq + xds * id;
      const ScalarT xqs   = Xl_ + (Xqpp_ - Xl_) / satq;

      y[DELTA] = delta;
      y[OMEGA] = speed_;
      y[EQP]   = eqpp + (Xdp_ - Xdpp_) * id / satd;
      y[EQPP]  = eqpp;
      y[EDP]   = (Xq_ - Xqp_) * iq / satq;
      y[EDPP]  = edpp;
      y[KSAT]  = ksat;
      y[TE]    = (eqpp - xds * id) * iq + (edpp + xqs * iq) * id;
      y[ID]    = id;
      y[IQ]    = iq;
      y[Y_IR]  = ir_;
      y[Y_II]  = ii_;
      y[IFD]   = ifd_;
      y[PE]    = pelec_;

      w[PMECH] = ScalarT{pmech_};
      w[EFD]   = ScalarT{efd_};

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
    int Gentpj<scalar_type, index_type>::tagDifferentiable()
    {
      std::fill(tag_.begin(), tag_.end(), false);
      tag_[DELTA] = in_service_;
      tag_[OMEGA] = in_service_;
      tag_[EQP]   = in_service_;
      tag_[EQPP]  = in_service_;
      tag_[EDP]   = in_service_;
      tag_[EDPP]  = in_service_;
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int Gentpj<scalar_type, index_type>::setIndices()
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
    void Gentpj<scalar_type, index_type>::gather()
    {
      this->gatherInputs(ports_);
      auto*       w   = w_.getData();
      const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
      w[VR]           = bus->Vr();
      w[VI]           = bus->Vi();
      w_.setDataUpdated();
    }

    template <typename scalar_type, typename index_type>
    void Gentpj<scalar_type, index_type>::scatter()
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
    int Gentpj<scalar_type, index_type>::evaluateResidual()
    {
      return this->evaluateResiduals(*this);
    }

    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* Gentpj<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Gentpj<scalar_type, index_type>::evaluateInternalResidual(
        const ScalarT* y,
        const ScalarT* yp,
        const ScalarT* w,
        ScalarT*       f)
    {
      if (!in_service_)
      {
        return this->evaluateOutOfService(y, f);
      }

      const ScalarT delta = y[DELTA];
      const ScalarT omega = y[OMEGA];
      const ScalarT eqp   = y[EQP];
      const ScalarT eqpp  = y[EQPP];
      const ScalarT edp   = y[EDP];
      const ScalarT edpp  = y[EDPP];
      const ScalarT ksat  = y[KSAT];
      const ScalarT te    = y[TE];
      const ScalarT id    = y[ID];
      const ScalarT iq    = y[IQ];
      const ScalarT ir    = y[Y_IR];
      const ScalarT ii    = y[Y_II];
      const ScalarT ifd   = y[IFD];
      const ScalarT pe    = y[PE];

      const ScalarT delta_dot = yp[DELTA];
      const ScalarT omega_dot = yp[OMEGA];
      const ScalarT eqp_dot   = yp[EQP];
      const ScalarT eqpp_dot  = yp[EQPP];
      const ScalarT edp_dot   = yp[EDP];
      const ScalarT edpp_dot  = yp[EDPP];

      const ScalarT pmech = this->toComponentBase(w[PMECH]);
      const ScalarT efd   = w[EFD];

      const ScalarT vr = w[VR];
      const ScalarT vi = w[VI];

      const ScalarT sind  = std::sin(delta);
      const ScalarT cosd  = std::cos(delta);
      const ScalarT vdt   = vr * sind - vi * cosd;
      const ScalarT vqt   = vr * cosd + vi * sind;
      const ScalarT vqag  = vqt + Ra_ * iq + Xl_ * id;
      const ScalarT vdag  = vdt + Ra_ * id - Xl_ * iq;
      const ScalarT psiag = std::sqrt(vqag * vqag + vdag * vdag);
      const ScalarT satd  = ONE<RealT> + ksat;
      const ScalarT satq  = ONE<RealT> + Xq_ / Xd_ * ksat;
      const ScalarT xds   = Xl_ + (Xdpp_ - Xl_) / satd;
      const ScalarT xqs   = Xl_ + (Xqpp_ - Xl_) / satq;
      const ScalarT isq   = id * id + iq * iq;

      f[DELTA] = -delta_dot + TWO<RealT> * std::numbers::pi_v<RealT> * freq_system_base_ * omega;
      f[OMEGA] = -omega_dot + ((pmech - D_ * omega) / (ONE<RealT> + omega) - te) / (TWO<RealT> * H_);
      f[EQP]   = -eqp_dot + (efd - ifd) / Tdop_;
      f[EQPP]  = -eqpp_dot + (satd * (eqp - eqpp) - (Xdp_ - Xdpp_) * id) / Tdopp_;
      f[EDP]   = -edp_dot - satq * ((ONE<RealT> + Xq1_) * edp - Xq1_ * edpp) / Tqop_;
      f[EDPP]  = -edpp_dot + (satq * (edp - edpp) + (Xqp_ - Xqpp_) * iq) / Tqopp_;
      f[KSAT]  = -ksat + SB_ * Math::qramp(psiag + Kis_ * std::sqrt(isq + std::numeric_limits<RealT>::epsilon()) - SA_);
      f[TE]    = -te + (eqpp - xds * id) * iq + (edpp + xqs * iq) * id;
      f[ID]    = -id + this->toComponentBase(ir * sind - ii * cosd);
      f[IQ]    = -iq + this->toComponentBase(ir * cosd + ii * sind);
      f[Y_IR]  = -vdt + (ONE<RealT> + omega) * edpp - Ra_ * id + xqs * iq;
      f[Y_II]  = -vqt + (ONE<RealT> + omega) * eqpp - Ra_ * iq - xds * id;
      f[IFD]   = -ifd + satd * ((ONE<RealT> + Xd1_) * eqp - Xd1_ * eqpp);
      f[PE]    = -pe + vr * ir + vi * ii;
      return 0;
    }

    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Gentpj<scalar_type, index_type>::evaluateCouplingResidual(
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
    void Gentpj<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using Params       = typename ModelDataT::Parameters;
      using InitialValue = typename ModelDataT::InitialValues;

      const Model::InitialValueReader initial_values(data, "Gentpj");
      in_service_ = initial_values.readBool(InitialValue::in_service).value_or(true);
      const Model::ParameterReader reader(data, "Gentpj");

      ir_    = in_service_ ? initial_values.requireReal(InitialValue::ir) : ZERO<RealT>;
      ii_    = in_service_ ? initial_values.requireReal(InitialValue::ii) : ZERO<RealT>;
      speed_ = initial_values.requireReal(InitialValue::speed);
      ifd_   = initial_values.requireReal(InitialValue::ifd);
      pelec_ = initial_values.requireReal(InitialValue::pelec);
      pmech_ = initial_values.readReal(InitialValue::pmech).value_or(pmech_);
      efd_   = initial_values.readReal(InitialValue::efd).value_or(efd_);

      H_     = reader.readReal(Params::H).value_or(H_);
      D_     = reader.readReal(Params::D).value_or(D_);
      Ra_    = reader.readNonNegative(Params::Ra).value_or(Ra_);
      Tdop_  = reader.readNonNegative(Params::Tdop).value_or(Tdop_);
      Tdopp_ = reader.readNonNegative(Params::Tdopp).value_or(Tdopp_);
      Tqop_  = reader.readNonNegative(Params::Tqop).value_or(Tqop_);
      Tqopp_ = reader.readNonNegative(Params::Tqopp).value_or(Tqopp_);
      Xd_    = reader.readReal(Params::Xd).value_or(Xd_);
      Xdp_   = reader.readReal(Params::Xdp).value_or(Xdp_);
      Xdpp_  = reader.readReal(Params::Xdpp).value_or(Xdpp_);
      Xq_    = reader.readReal(Params::Xq).value_or(Xq_);
      Xqp_   = reader.readReal(Params::Xqp).value_or(Xqp_);
      Xqpp_  = reader.readReal(Params::Xqpp).value_or(Xqpp_);
      Xl_    = reader.readReal(Params::Xl).value_or(Xl_);
      S10_   = reader.readNonNegative(Params::S10).value_or(S10_);
      S12_   = reader.readNonNegative(Params::S12).value_or(S12_);
      Kis_   = reader.readNonNegative(Params::Kis).value_or(Kis_);
      mva_   = reader.readReal(Params::mva).value_or(mva_);

      setDerivedParameters();
    }

    /**
     * @brief Bind the monitorable variables
     */
    template <typename scalar_type, typename index_type>
    void Gentpj<scalar_type, index_type>::initializeMonitor()
    {
      using Variable = typename ModelDataT::MonitorableVariables;

      monitor_->set(Variable::ir, [this]
                    { return y_.getData()[Y_IR]; });
      monitor_->set(Variable::ii, [this]
                    { return y_.getData()[Y_II]; });
      monitor_->set(Variable::p, [this]
                    { return y_.getData()[PE]; });
      monitor_->set(Variable::q, [this]
                    { return w_.getData()[VI] * y_.getData()[Y_IR] - w_.getData()[VR] * y_.getData()[Y_II]; });
      monitor_->set(Variable::delta, [this]
                    { return y_.getData()[DELTA]; });
      monitor_->set(Variable::omega, [this]
                    { return y_.getData()[OMEGA]; });
      monitor_->set(Variable::ifd, [this]
                    { return y_.getData()[IFD]; });
    }

    /**
     * @brief Resolve the parameter-derived constants
     */
    template <typename scalar_type, typename index_type>
    void Gentpj<scalar_type, index_type>::setDerivedParameters()
    {
      floorTimeConstants<GENTPJ_MANIFEST>({&Tdop_, &Tdopp_, &Tqop_, &Tqopp_});

      this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

      Xd1_ = (Xd_ - Xdp_) / (Xdp_ - Xdpp_);
      Xq1_ = (Xq_ - Xqp_) / (Xqp_ - Xqpp_);
      if (S12_ > S10_)
      {
        const RealT ratio = std::sqrt(S10_ / S12_);
        SA_               = (static_cast<RealT>(1.2) * ratio - ONE<RealT>) / (ratio - ONE<RealT>);
        SB_               = S12_ / ((static_cast<RealT>(1.2) - SA_) * (static_cast<RealT>(1.2) - SA_));
      }
    }

  } // namespace PhasorDynamics
} // namespace GridKit
