/**
 * @file GensaeImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the GENSAE machine model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <numbers>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENSAE/Gensae.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENSAE/GensaeData.hpp>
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
     * @brief Construct a GENSAE machine from model data
     *
     * @param[in] data Parameters and monitored-variable selections.
     */
    template <typename scalar_type, typename index_type>
    Gensae<scalar_type, index_type>::Gensae(const ModelDataT& data)
      : monitor_(std::make_unique<MonitorT>(data))
    {
      size_   = static_cast<IdxT>(Utilities::enum_size<GensaeInternalVariables>());
      w_size_ = static_cast<IdxT>(Utilities::enum_size<GensaeExternalVariables>());
      h_size_ = static_cast<IdxT>(Utilities::enum_size<GensaeCouplingTerms>());

      initializeParameters(data);
      initializeMonitor();
    }

    template <typename scalar_type, typename index_type>
    Gensae<scalar_type, index_type>::~Gensae() = default;

    /**
     * @brief Allocate the model vectors and link the output signals
     */
    template <typename scalar_type, typename index_type>
    int Gensae<scalar_type, index_type>::allocate()
    {
      this->allocateVectors();
      auto* y       = y_.getData();
      auto* indices = y_indices_.getData();

      if (auto port = ports_.out.template get<GensaeSignalOutputs::speed>())
      {
        port.link(&y[OMEGA], &indices[OMEGA]);
      }
      if (auto port = ports_.out.template get<GensaeSignalOutputs::ifd>())
      {
        port.link(&y[IFD], &indices[IFD]);
      }
      if (auto port = ports_.out.template get<GensaeSignalOutputs::pelec>())
      {
        port.link(&y[PE], &indices[PE]);
      }
      if (auto port = ports_.out.template get<GensaeSignalOutputs::ir>())
      {
        port.link(&y[Y_IR], &indices[Y_IR]);
      }
      if (auto port = ports_.out.template get<GensaeSignalOutputs::ii>())
      {
        port.link(&y[Y_II], &indices[Y_II]);
      }
      return 0;
    }

    /**
     * @brief Validate the GENSAE configuration
     *
     * @return The configuration checks; passed() when valid.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Gensae<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Gensae");

      bus_ports_.verify(checks, this->parent_);

      checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
      checks.check(H_ > ZERO<RealT>, "H must be positive");
      checks.check(ZERO<RealT> < Xdpp_, "Xdpp must be positive");
      checks.check(Xl_ < Xdp_, "Xl must be less than Xdp");
      checks.check((S10_ == ZERO<RealT> && S12_ == ZERO<RealT>) || (S10_ > ZERO<RealT> && S10_ < S12_), "S10 must be positive and less than S12 when saturation is enabled");

      this->verifySignalInputs(ports_, checks);

      return checks;
    }

    /**
     * @brief Initialize from the values of the state file
     *
     * @return Zero on success; nonzero when the configuration is invalid.
     */
    template <typename scalar_type, typename index_type>
    int Gensae<scalar_type, index_type>::initialize()
    {
      if (!this->verifyAndLog())
      {
        Log::error() << "Gensae: cannot initialize with invalid configuration\n";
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

      const ScalarT iim    = this->toComponentBase(ii);
      const ScalarT irm    = this->toComponentBase(ir);
      const ScalarT delta  = std::atan2(vi + Ra_ * iim + Xq_ * irm, vr + Ra_ * irm - Xq_ * iim);
      const ScalarT cosd   = std::cos(delta);
      const ScalarT sind   = std::sin(delta);
      const ScalarT id     = this->toComponentBase(ir * sind - ii * cosd);
      const ScalarT iq     = this->toComponentBase(ir * cosd + ii * sind);
      const ScalarT vqt    = vr * cosd + vi * sind;
      const ScalarT psidpp = vqt + Ra_ * iq + Xdpp_ * id;
      const ScalarT psiqpp = -(Xq_ - Xdpp_) * iq;
      const ScalarT psidp  = psidpp - (Xdpp_ - Xl_) * id;
      const ScalarT eqp    = psidp + Xd2_ * id;

      y[DELTA]  = delta;
      y[OMEGA]  = speed_;
      y[EQP]    = eqp;
      y[PSIDP]  = psidp;
      y[PSIQPP] = psiqpp;
      y[PSIDPP] = psidpp;
      y[KSAT]   = S10_ * std::exp(HALF<RealT> * nsat_ * std::log(eqp * eqp));
      y[TE]     = psidpp * iq - psiqpp * id;
      y[ID]     = id;
      y[IQ]     = iq;
      y[Y_IR]   = ir_;
      y[Y_II]   = ii_;
      y[IFD]    = ifd_;
      y[PE]     = pelec_;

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
    int Gensae<scalar_type, index_type>::tagDifferentiable()
    {
      std::fill(tag_.begin(), tag_.end(), false);
      tag_[DELTA]  = in_service_;
      tag_[OMEGA]  = in_service_;
      tag_[EQP]    = in_service_;
      tag_[PSIDP]  = in_service_;
      tag_[PSIQPP] = in_service_;
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int Gensae<scalar_type, index_type>::setIndices()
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
    void Gensae<scalar_type, index_type>::gather()
    {
      this->gatherInputs(ports_);
      auto*       w   = w_.getData();
      const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
      w[VR]           = bus->Vr();
      w[VI]           = bus->Vi();
      w_.setDataUpdated();
    }

    template <typename scalar_type, typename index_type>
    void Gensae<scalar_type, index_type>::scatter()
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
    int Gensae<scalar_type, index_type>::evaluateResidual()
    {
      return this->evaluateResiduals(*this);
    }

    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* Gensae<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Gensae<scalar_type, index_type>::evaluateInternalResidual(
        const ScalarT* y,
        const ScalarT* yp,
        const ScalarT* w,
        ScalarT*       f)
    {
      if (!in_service_)
      {
        return this->evaluateOutOfService(y, f);
      }

      const ScalarT delta  = y[DELTA];
      const ScalarT omega  = y[OMEGA];
      const ScalarT eqp    = y[EQP];
      const ScalarT psidp  = y[PSIDP];
      const ScalarT psiqpp = y[PSIQPP];
      const ScalarT psidpp = y[PSIDPP];
      const ScalarT ksat   = y[KSAT];
      const ScalarT te     = y[TE];
      const ScalarT id     = y[ID];
      const ScalarT iq     = y[IQ];
      const ScalarT ir     = y[Y_IR];
      const ScalarT ii     = y[Y_II];
      const ScalarT ifd    = y[IFD];
      const ScalarT pe     = y[PE];

      const ScalarT delta_dot  = yp[DELTA];
      const ScalarT omega_dot  = yp[OMEGA];
      const ScalarT eqp_dot    = yp[EQP];
      const ScalarT psidp_dot  = yp[PSIDP];
      const ScalarT psiqpp_dot = yp[PSIQPP];

      const ScalarT pmech = this->toComponentBase(w[PMECH]);
      const ScalarT efd   = w[EFD];

      const ScalarT vr = w[VR];
      const ScalarT vi = w[VI];

      const ScalarT sind = std::sin(delta);
      const ScalarT cosd = std::cos(delta);
      const ScalarT vdt  = vr * sind - vi * cosd;
      const ScalarT vqt  = vr * cosd + vi * sind;

      f[DELTA]  = -delta_dot + TWO<RealT> * std::numbers::pi_v<RealT> * freq_system_base_ * omega;
      f[OMEGA]  = -omega_dot + ((pmech - D_ * omega) / (ONE<RealT> + omega) - te) / (TWO<RealT> * H_);
      f[EQP]    = -eqp_dot + (efd - ifd) / Tdop_;
      f[PSIDP]  = -psidp_dot + (eqp - psidp - Xd2_ * id) / Tdopp_;
      f[PSIQPP] = -psiqpp_dot + (-psiqpp - (Xq_ - Xdpp_) * iq) / Tqopp_;
      f[PSIDPP] = -psidpp + Xd5_ * eqp + Xd4_ * psidp;
      f[KSAT]   = -ksat + S10_ * std::exp(HALF<RealT> * nsat_ * std::log(eqp * eqp));
      f[TE]     = -te + psidpp * iq - psiqpp * id;
      f[ID]     = -id + this->toComponentBase(ir * sind - ii * cosd);
      f[IQ]     = -iq + this->toComponentBase(ir * cosd + ii * sind);
      f[Y_IR]   = -vdt + (ONE<RealT> + omega) * -psiqpp - Ra_ * id + Xdpp_ * iq;
      f[Y_II]   = -vqt + (ONE<RealT> + omega) * psidpp - Ra_ * iq - Xdpp_ * id;
      f[IFD]    = -ifd + eqp * (ONE<RealT> + ksat) + Xd1_ * (id + Xd3_ * (eqp - psidp - Xd2_ * id));
      f[PE]     = -pe + vr * ir + vi * ii;
      return 0;
    }

    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Gensae<scalar_type, index_type>::evaluateCouplingResidual(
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
    void Gensae<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using Params       = typename ModelDataT::Parameters;
      using InitialValue = typename ModelDataT::InitialValues;

      const Model::InitialValueReader initial_values(data, "Gensae");
      in_service_ = initial_values.readBool(InitialValue::in_service).value_or(true);
      const Model::ParameterReader reader(data, "Gensae");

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
      Tqopp_ = reader.readNonNegative(Params::Tqopp).value_or(Tqopp_);
      Xd_    = reader.readReal(Params::Xd).value_or(Xd_);
      Xdp_   = reader.readReal(Params::Xdp).value_or(Xdp_);
      Xdpp_  = reader.readReal(Params::Xdpp).value_or(Xdpp_);
      Xq_    = reader.readReal(Params::Xq).value_or(Xq_);
      Xl_    = reader.readReal(Params::Xl).value_or(Xl_);
      S10_   = reader.readNonNegative(Params::S10).value_or(S10_);
      S12_   = reader.readNonNegative(Params::S12).value_or(S12_);
      mva_   = reader.readReal(Params::mva).value_or(mva_);

      setDerivedParameters();
    }

    /**
     * @brief Bind the monitorable variables
     */
    template <typename scalar_type, typename index_type>
    void Gensae<scalar_type, index_type>::initializeMonitor()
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
    void Gensae<scalar_type, index_type>::setDerivedParameters()
    {
      floorTimeConstants<GENSAE_MANIFEST>({&Tdop_, &Tdopp_, &Tqopp_});

      this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

      Xd1_ = Xd_ - Xdp_;
      Xd2_ = Xdp_ - Xl_;
      Xd3_ = (Xdp_ - Xdpp_) / (Xd2_ * Xd2_);
      Xd4_ = (Xdp_ - Xdpp_) / Xd2_;
      Xd5_ = (Xdpp_ - Xl_) / Xd2_;
      if (S10_ > ZERO<RealT> && S12_ > ZERO<RealT>)
      {
        nsat_ = std::log(S12_ / S10_) / std::log(static_cast<RealT>(1.2));
      }
    }

  } // namespace PhasorDynamics
} // namespace GridKit
