/**
 * @file GenindImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the GENIND induction generator model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/GENIND/Genind.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/GENIND/GenindData.hpp>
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
       * @brief Construct a GENIND induction generator from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Genind<scalar_type, index_type>::Genind(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<GenindInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<GenindExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<GenindCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Genind<scalar_type, index_type>::~Genind() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Genind<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<GenindSignalOutputs::speed>())
        {
          port.link(&y[OMEGA], &indices[OMEGA]);
        }
        if (auto port = ports_.out.template get<GenindSignalOutputs::ir>())
        {
          port.link(&y[Y_IR], &indices[Y_IR]);
        }
        if (auto port = ports_.out.template get<GenindSignalOutputs::ii>())
        {
          port.link(&y[Y_II], &indices[Y_II]);
        }
        if (auto port = ports_.out.template get<GenindSignalOutputs::pbranch>())
        {
          port.link(&y[PBR], &indices[PBR]);
        }
        if (auto port = ports_.out.template get<GenindSignalOutputs::qbranch>())
        {
          port.link(&y[QBR], &indices[QBR]);
        }
        return 0;
      }

      /**
       * @brief Validate the GENIND configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Genind<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Genind");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Ll_ > ZERO<RealT> && Ll_ < Lp_ && Lp_ < Ls_, "Ll, Lp, and Ls must be positive and in increasing order");
        checks.check(Tppo_ == ZERO<RealT> || (Ll_ < Lpp_ && Lpp_ <= Lp_), "Lpp must exceed Ll and must not exceed Lp with a double cage");
        checks.check(Tpo_ > ZERO<RealT>, "Tpo must be positive");
        checks.check(H_ > ZERO<RealT>, "H must be positive");
        checks.check((SE1_ == ZERO<RealT> && SE2_ == ZERO<RealT>) || SE1_ < SE2_, "SE1 must be less than SE2 when saturation is enabled");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Genind<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Genind: cannot initialize with invalid configuration\n";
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
        const ScalarT omega{speed_};

        const ScalarT igi = this->toComponentBase(ii) + bsh_ * vr;
        const ScalarT igr = this->toComponentBase(ir) - bsh_ * vi;
        const ScalarT emi = vi + Ra_ * igi + Ll_ * igr;
        const ScalarT emr = vr + Ra_ * igr - Ll_ * igi;
        const ScalarT w0{static_cast<ScalarT>(TWO<RealT> * std::numbers::pi_v<RealT> * freq_system_base_)};
        const ScalarT slip_frequency = w0 * omega;

        y[E1R]   = a1_ * (a1_ * emr - slip_frequency * emi) / (a1_ * a1_ + slip_frequency * slip_frequency);
        y[E1I]   = a1_ * (a1_ * emi + slip_frequency * emr) / (a1_ * a1_ + slip_frequency * slip_frequency);
        y[E2R]   = a2_ * (a2_ * emr - slip_frequency * emi) / (a2_ * a2_ + slip_frequency * slip_frequency);
        y[E2I]   = a2_ * (a2_ * emi + slip_frequency * emr) / (a2_ * a2_ + slip_frequency * slip_frequency);
        y[OMEGA] = speed_;
        y[EMR]   = emr;
        y[EMI]   = emi;
        y[Y_IR]  = ir_;
        y[Y_II]  = ii_;
        y[PBR]   = pbranch_;
        y[QBR]   = qbranch_;

        w[PMECH] = ScalarT{pmech_};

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
      int Genind<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[E1R]   = in_service_;
        tag_[E1I]   = in_service_;
        tag_[E2R]   = in_service_;
        tag_[E2I]   = in_service_;
        tag_[OMEGA] = in_service_;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Genind<scalar_type, index_type>::setIndices()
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
      void Genind<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Genind<scalar_type, index_type>::scatter()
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
      int Genind<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Genind<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Genind<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        if (!in_service_)
        {
          return this->evaluateOutOfService(y, f);
        }

        const ScalarT e1r   = y[E1R];
        const ScalarT e1i   = y[E1I];
        const ScalarT e2r   = y[E2R];
        const ScalarT e2i   = y[E2I];
        const ScalarT omega = y[OMEGA];
        const ScalarT emr   = y[EMR];
        const ScalarT emi   = y[EMI];
        const ScalarT ir    = y[Y_IR];
        const ScalarT ii    = y[Y_II];
        const ScalarT pbr   = y[PBR];
        const ScalarT qbr   = y[QBR];

        const ScalarT e1r_dot   = yp[E1R];
        const ScalarT e1i_dot   = yp[E1I];
        const ScalarT e2r_dot   = yp[E2R];
        const ScalarT e2i_dot   = yp[E2I];
        const ScalarT omega_dot = yp[OMEGA];

        const ScalarT pmech = this->toComponentBase(w[PMECH]);

        const ScalarT vr = w[VR];
        const ScalarT vi = w[VI];

        const ScalarT w0   = static_cast<ScalarT>(TWO<RealT> * std::numbers::pi_v<RealT> * freq_system_base_);
        const ScalarT igr  = G_ * (emr - vr) - B_ * (emi - vi);
        const ScalarT igi  = B_ * (emr - vr) + G_ * (emi - vi);
        const ScalarT em   = std::sqrt(emr * emr + emi * emi + std::numeric_limits<RealT>::epsilon());
        const ScalarT ksat = ONE<RealT> + SB_ * Math::qramp(em - SA_) / em;
        const ScalarT lsat = ONE<RealT> / (ksat / Lm_ + b1_ + b2_);
        const ScalarT te   = emr * igr + emi * igi;

        f[E1R]   = -e1r_dot + a1_ * (emr - e1r) - w0 * omega * e1i;
        f[E1I]   = -e1i_dot + a1_ * (emi - e1i) + w0 * omega * e1r;
        f[E2R]   = -e2r_dot + a2_ * (emr - e2r) - w0 * omega * e2i;
        f[E2I]   = -e2i_dot + a2_ * (emi - e2i) + w0 * omega * e2r;
        f[OMEGA] = -omega_dot + ((pmech - D_ * omega) / (ONE<RealT> + omega) - te) / (TWO<RealT> * H_);
        f[EMR]   = -emr + lsat * (b1_ * e1r + b2_ * e2r + igi);
        f[EMI]   = -emi + lsat * (b1_ * e1i + b2_ * e2i - igr);
        f[Y_IR]  = -this->toComponentBase(ir) + igr + bsh_ * vi;
        f[Y_II]  = -this->toComponentBase(ii) + igi - bsh_ * vr;
        f[PBR]   = -pbr + vr * ir + vi * ii;
        f[QBR]   = -qbr + vi * ir - vr * ii;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Genind<scalar_type, index_type>::evaluateCouplingResidual(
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
      void Genind<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Genind");
        in_service_ = initial_values.readBool(InitialValue::in_service).value_or(true);
        const Model::ParameterReader reader(data, "Genind");

        ir_      = in_service_ ? initial_values.requireReal(InitialValue::ir) : ZERO<RealT>;
        ii_      = in_service_ ? initial_values.requireReal(InitialValue::ii) : ZERO<RealT>;
        speed_   = initial_values.requireReal(InitialValue::speed);
        pbranch_ = initial_values.requireReal(InitialValue::pbranch);
        qbranch_ = initial_values.requireReal(InitialValue::qbranch);
        bsh_     = initial_values.requireReal(InitialValue::bsh);
        pmech_   = initial_values.readReal(InitialValue::pmech).value_or(pmech_);

        mva_  = reader.readReal(Params::mva).value_or(mva_);
        Ls_   = reader.readReal(Params::Ls).value_or(Ls_);
        Lp_   = reader.readReal(Params::Lp).value_or(Lp_);
        Ra_   = reader.readNonNegative(Params::Ra).value_or(Ra_);
        Tpo_  = reader.readReal(Params::Tpo).value_or(Tpo_);
        H_    = reader.readReal(Params::H).value_or(H_);
        D_    = reader.readNonNegative(Params::D).value_or(D_);
        SE1_  = reader.readNonNegative(Params::SE1).value_or(SE1_);
        SE2_  = reader.readNonNegative(Params::SE2).value_or(SE2_);
        Lpp_  = reader.readReal(Params::Lpp).value_or(Lpp_);
        Ll_   = reader.readReal(Params::Ll).value_or(Ll_);
        Tppo_ = reader.readNonNegative(Params::Tppo).value_or(Tppo_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Genind<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::ir, [this]
                      { return y_.getData()[Y_IR]; });
        monitor_->set(Variable::ii, [this]
                      { return y_.getData()[Y_II]; });
        monitor_->set(Variable::p, [this]
                      { return y_.getData()[PBR]; });
        monitor_->set(Variable::q, [this]
                      { return y_.getData()[QBR]; });
        monitor_->set(Variable::speed, [this]
                      { return y_.getData()[OMEGA]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Genind<scalar_type, index_type>::setDerivedParameters()
      {
        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        // E S(E) = S_B qramp(E - S_A) through both points; zero when disabled or rejected by verify()
        const RealT E2 = static_cast<RealT>(1.2);
        if (SE1_ == ZERO<RealT>)
        {
          SA_ = ONE<RealT>;
          SB_ = SE2_ * E2 / ((E2 - ONE<RealT>) *(E2 - ONE<RealT>) );
        }
        else if (SE2_ > SE1_)
        {
          const RealT ratio = std::sqrt(SE2_ * E2 / SE1_);
          SA_               = (ratio - E2) / (ratio - ONE<RealT>);
          SB_               = SE1_ / ((ONE<RealT> - SA_) * (ONE<RealT> - SA_));
        }
        Lm_ = Ls_ - Ll_;
        b1_ = ONE<RealT> / (Lp_ - Ll_) - ONE<RealT> / Lm_;
        if (Tppo_ > ZERO<RealT>)
        {
          b2_ = ONE<RealT> / (Lpp_ - Ll_) - ONE<RealT> / (Lp_ - Ll_);
        }
        a1_ = (ONE<RealT> + Lm_ * b1_) / Tpo_;
        a2_ = (ONE<RealT> + (Lp_ - Ll_) * b2_) / std::max(Tppo_, static_cast<RealT>(1.0e-3));
        G_  = Ra_ / (Ra_ * Ra_ + Ll_ * Ll_);
        B_  = -Ll_ / (Ra_ * Ra_ + Ll_ * Ll_);
      }

    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
