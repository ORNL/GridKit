/**
 * @file GenwriImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the GENWRI induction generator model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/GENWRI/Genwri.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/GENWRI/GenwriData.hpp>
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
       * @brief Construct a GENWRI induction generator from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Genwri<scalar_type, index_type>::Genwri(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<GenwriInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<GenwriExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<GenwriCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Genwri<scalar_type, index_type>::~Genwri() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Genwri<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<GenwriSignalOutputs::speed>())
        {
          port.link(&y[OMEGA], &indices[OMEGA]);
        }
        if (auto port = ports_.out.template get<GenwriSignalOutputs::ir>())
        {
          port.link(&y[Y_IR], &indices[Y_IR]);
        }
        if (auto port = ports_.out.template get<GenwriSignalOutputs::ii>())
        {
          port.link(&y[Y_II], &indices[Y_II]);
        }
        if (auto port = ports_.out.template get<GenwriSignalOutputs::pbranch>())
        {
          port.link(&y[PBR], &indices[PBR]);
        }
        if (auto port = ports_.out.template get<GenwriSignalOutputs::qbranch>())
        {
          port.link(&y[QBR], &indices[QBR]);
        }
        return 0;
      }

      /**
       * @brief Validate the GENWRI configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Genwri<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Genwri");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Ll_ < Lp_ && Lp_ < Ls_, "Ll must be less than Lp and Lp less than Ls");
        checks.check(Tpo_ > ZERO<RealT>, "Tpo must be positive");
        checks.check(H_ > ZERO<RealT>, "H must be positive");
        checks.check((S1_ == ZERO<RealT> && S12_ == ZERO<RealT>) || S1_ < S12_, "S1 must be less than S12 when saturation is enabled");
        checks.check(spdrot_ > ONE<RealT>, "spdrot must exceed 1");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Genwri<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Genwri: cannot initialize with invalid configuration\n";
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

        const ScalarT igi = this->toComponentBase(ii) + bsh_ * vr;
        const ScalarT igr = this->toComponentBase(ir) - bsh_ * vi;

        y[EPR]   = vr + Ra_ * igr - Lp_ * igi;
        y[EPI]   = vi + Ra_ * igi + Lp_ * igr;
        y[OMEGA] = speed_;
        y[Y_IR]  = ir_;
        y[Y_II]  = ii_;
        y[PBR]   = pbranch_;
        y[QBR]   = qbranch_;

        w[PMECH] = ScalarT{pmech_};
        w[REXT]  = ScalarT{rext_};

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
      int Genwri<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[EPR]   = in_service_;
        tag_[EPI]   = in_service_;
        tag_[OMEGA] = in_service_;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Genwri<scalar_type, index_type>::setIndices()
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
      void Genwri<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Genwri<scalar_type, index_type>::scatter()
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
      int Genwri<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Genwri<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Genwri<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        if (!in_service_)
        {
          return this->evaluateOutOfService(y, f);
        }

        const ScalarT epr   = y[EPR];
        const ScalarT epi   = y[EPI];
        const ScalarT omega = y[OMEGA];
        const ScalarT ir    = y[Y_IR];
        const ScalarT ii    = y[Y_II];
        const ScalarT pbr   = y[PBR];
        const ScalarT qbr   = y[QBR];

        const ScalarT epr_dot   = yp[EPR];
        const ScalarT epi_dot   = yp[EPI];
        const ScalarT omega_dot = yp[OMEGA];

        const ScalarT pmech = this->toComponentBase(w[PMECH]);
        const ScalarT rext  = w[REXT];

        const ScalarT vr = w[VR];
        const ScalarT vi = w[VI];

        const ScalarT w0   = static_cast<ScalarT>(TWO<RealT> * std::numbers::pi_v<RealT> * freq_system_base_);
        const ScalarT igr  = G_ * (epr - vr) - B_ * (epi - vi);
        const ScalarT igi  = B_ * (epr - vr) + G_ * (epi - vi);
        const ScalarT ep   = std::sqrt(epr * epr + epi * epi + std::numeric_limits<RealT>::epsilon());
        const ScalarT ksat = ONE<RealT> + SB_ * Math::qramp(ep - SA_) / ep;
        const ScalarT rho  = ONE<RealT> / Tpo_ + w0 * rext / Xr_;

        f[EPR]   = -epr_dot - rho * (ksat * epr - dX_ * igi) - w0 * omega * epi;
        f[EPI]   = -epi_dot - rho * (ksat * epi + dX_ * igr) + w0 * omega * epr;
        f[OMEGA] = -omega_dot + (pmech - this->toComponentBase(pbr)) / (TWO<RealT> * H_ * (ONE<RealT> + omega));
        f[Y_IR]  = -this->toComponentBase(ir) + igr + bsh_ * vi;
        f[Y_II]  = -this->toComponentBase(ii) + igi - bsh_ * vr;
        f[PBR]   = -pbr + vr * ir + vi * ii;
        f[QBR]   = -qbr + vi * ir - vr * ii;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Genwri<scalar_type, index_type>::evaluateCouplingResidual(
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
      void Genwri<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Genwri");
        in_service_ = initial_values.readBool(InitialValue::in_service).value_or(true);
        const Model::ParameterReader reader(data, "Genwri");

        ir_      = in_service_ ? initial_values.requireReal(InitialValue::ir) : ZERO<RealT>;
        ii_      = in_service_ ? initial_values.requireReal(InitialValue::ii) : ZERO<RealT>;
        speed_   = initial_values.requireReal(InitialValue::speed);
        pbranch_ = initial_values.requireReal(InitialValue::pbranch);
        qbranch_ = initial_values.requireReal(InitialValue::qbranch);
        bsh_     = initial_values.requireReal(InitialValue::bsh);
        pmech_   = initial_values.readReal(InitialValue::pmech).value_or(pmech_);
        rext_    = initial_values.readReal(InitialValue::rext).value_or(rext_);

        mva_    = reader.readReal(Params::mva).value_or(mva_);
        Ls_     = reader.readReal(Params::Ls).value_or(Ls_);
        Lp_     = reader.readReal(Params::Lp).value_or(Lp_);
        Ll_     = reader.readNonNegative(Params::Ll).value_or(Ll_);
        Ra_     = reader.readNonNegative(Params::Ra).value_or(Ra_);
        Tpo_    = reader.readReal(Params::Tpo).value_or(Tpo_);
        H_      = reader.readReal(Params::H).value_or(H_);
        S1_     = reader.readNonNegative(Params::S1).value_or(S1_);
        S12_    = reader.readNonNegative(Params::S12).value_or(S12_);
        spdrot_ = reader.readReal(Params::spdrot).value_or(spdrot_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Genwri<scalar_type, index_type>::initializeMonitor()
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
      void Genwri<scalar_type, index_type>::setDerivedParameters()
      {
        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        // E S(E) = S_B qramp(E - S_A) through both points; zero when disabled or rejected by verify()
        const RealT E2 = static_cast<RealT>(1.2);
        if (S1_ == ZERO<RealT>)
        {
          SA_ = ONE<RealT>;
          SB_ = S12_ * E2 / ((E2 - ONE<RealT>) *(E2 - ONE<RealT>) );
        }
        else if (S12_ > S1_)
        {
          const RealT ratio = std::sqrt(S12_ * E2 / S1_);
          SA_               = (ratio - E2) / (ratio - ONE<RealT>);
          SB_               = S1_ / ((ONE<RealT> - SA_) * (ONE<RealT> - SA_));
        }
        dX_ = Ls_ - Lp_;
        Xr_ = (Ls_ - Ll_) * (Ls_ - Ll_) / dX_;
        G_  = Ra_ / (Ra_ * Ra_ + Lp_ * Lp_);
        B_  = -Lp_ / (Ra_ * Ra_ + Lp_ * Lp_);
      }

    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
