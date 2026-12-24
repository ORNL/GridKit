/**
 * @file Cimtr1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the CIMTR1 induction generator model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/CIMTR1/Cimtr1.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/CIMTR1/Cimtr1Data.hpp>
#include <GridKit/Model/PhasorDynamics/ModelMath.hpp>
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
       * @brief Construct a CIMTR1 induction generator from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Cimtr1<scalar_type, index_type>::Cimtr1(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Cimtr1InternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Cimtr1ExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Cimtr1CouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Cimtr1<scalar_type, index_type>::~Cimtr1() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Cimtr1<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Cimtr1SignalOutputs::speed>())
        {
          port.link(&y[OMEGA], &indices[OMEGA]);
        }
        if (auto port = ports_.out.template get<Cimtr1SignalOutputs::ir>())
        {
          port.link(&y[Y_IR], &indices[Y_IR]);
        }
        if (auto port = ports_.out.template get<Cimtr1SignalOutputs::ii>())
        {
          port.link(&y[Y_II], &indices[Y_II]);
        }
        if (auto port = ports_.out.template get<Cimtr1SignalOutputs::pbranch>())
        {
          port.link(&y[PBR], &indices[PBR]);
        }
        if (auto port = ports_.out.template get<Cimtr1SignalOutputs::qbranch>())
        {
          port.link(&y[QBR], &indices[QBR]);
        }
        return 0;
      }

      /**
       * @brief Validate the CIMTR1 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Cimtr1<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Cimtr1");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Tp_ > ZERO<RealT>, "Tp must be positive");
        checks.check(H_ > ZERO<RealT>, "H must be positive");
        checks.check(Xl_ < Xp_ && Xp_ < X_, "Xl must be less than Xp and Xp less than X");
        checks.check(Tpp_ == ZERO<RealT> || Xpp_ == ZERO<RealT> || (Xl_ < Xpp_ && Xpp_ <= Xp_), "Xpp must exceed Xl and must not exceed Xp with a double cage");
        checks.check(Switch_ == 0, "Switch must be 0");

        const bool sb_disabled = SE1_ == ZERO<RealT> && SE2_ == ZERO<RealT>;
        const bool sb_ordered  = (E2_ > E1_ && SE2_ > SE1_) || (E2_ < E1_ && SE2_ < SE1_);
        checks.check(SE1_ >= ZERO<RealT> && SE2_ >= ZERO<RealT>, "SE1 and SE2 must be non-negative");
        checks.check(sb_disabled || (E1_ > ZERO<RealT> && E2_ > ZERO<RealT> && sb_ordered), "E1/E2 must be positive and ordered consistently with SE1/SE2");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Cimtr1<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Cimtr1: cannot initialize with invalid configuration\n";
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

        const ScalarT w0{static_cast<ScalarT>(TWO<RealT> * std::numbers::pi_v<RealT> * freq_system_base_)};
        const ScalarT a    = w0 * Tk_ * omega;
        const ScalarT igi  = this->toComponentBase(ii) + bsh_ * vr;
        const ScalarT igr  = this->toComponentBase(ir) - bsh_ * vi;
        const ScalarT eppi = vi + Ra_ * igi + Xs_ * igr;
        const ScalarT ni   = eppi - c1_ * dXp_ * igr;
        const ScalarT eppr = vr + Ra_ * igr - Xs_ * igi;
        const ScalarT nr   = eppr + c1_ * dXp_ * igi;
        const ScalarT eki  = (ni + c1_ * a * nr) / (ONE<RealT> + c1_ * c1_ * a * a);
        const ScalarT ekr  = (nr - c1_ * a * ni) / (ONE<RealT> + c1_ * c1_ * a * a);

        y[EPR]   = ekr + a * eki - dXp_ * igi;
        y[EPI]   = eki - a * ekr + dXp_ * igr;
        y[EKR]   = ekr;
        y[EKI]   = eki;
        y[OMEGA] = speed_;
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
      int Cimtr1<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[EPR]   = in_service_;
        tag_[EPI]   = in_service_;
        tag_[EKR]   = in_service_;
        tag_[EKI]   = in_service_;
        tag_[OMEGA] = in_service_;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Cimtr1<scalar_type, index_type>::setIndices()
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
      void Cimtr1<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Cimtr1<scalar_type, index_type>::scatter()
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
      int Cimtr1<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Cimtr1<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Cimtr1<scalar_type, index_type>::evaluateInternalResidual(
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
        const ScalarT ekr   = y[EKR];
        const ScalarT eki   = y[EKI];
        const ScalarT omega = y[OMEGA];
        const ScalarT ir    = y[Y_IR];
        const ScalarT ii    = y[Y_II];
        const ScalarT pbr   = y[PBR];
        const ScalarT qbr   = y[QBR];

        const ScalarT epr_dot   = yp[EPR];
        const ScalarT epi_dot   = yp[EPI];
        const ScalarT ekr_dot   = yp[EKR];
        const ScalarT eki_dot   = yp[EKI];
        const ScalarT omega_dot = yp[OMEGA];

        const ScalarT pmech = this->toComponentBase(w[PMECH]);

        const ScalarT vr = w[VR];
        const ScalarT vi = w[VI];

        const ScalarT w0   = static_cast<ScalarT>(TWO<RealT> * std::numbers::pi_v<RealT> * freq_system_base_);
        const ScalarT eppr = c1_ * epr + c2_ * ekr;
        const ScalarT eppi = c1_ * epi + c2_ * eki;
        const ScalarT igr  = G_ * (eppr - vr) - B_ * (eppi - vi);
        const ScalarT igi  = B_ * (eppr - vr) + G_ * (eppi - vi);
        const ScalarT epp  = std::sqrt(eppr * eppr + eppi * eppi + std::numeric_limits<RealT>::epsilon());
        const ScalarT sat  = SB_ * Math::qramp(epp - SA_) / epp;
        const ScalarT exr  = epr - ekr + dXp_ * igi;
        const ScalarT exi  = epi - eki - dXp_ * igr;
        const ScalarT te   = eppr * igr + eppi * igi;

        f[EPR]   = -epr_dot - (epr - dXs_ * (igi - g_ * exr) + sat * eppr) / Tp_ - w0 * omega * epi;
        f[EPI]   = -epi_dot - (epi + dXs_ * (igr + g_ * exi) + sat * eppi) / Tp_ + w0 * omega * epr;
        f[EKR]   = -ekr_dot + exr / Tk_ - w0 * omega * eki;
        f[EKI]   = -eki_dot + exi / Tk_ + w0 * omega * ekr;
        f[OMEGA] = -omega_dot + (pmech / (ONE<RealT> + omega) - te) / (TWO<RealT> * H_);
        f[Y_IR]  = -this->toComponentBase(ir) + igr + bsh_ * vi;
        f[Y_II]  = -this->toComponentBase(ii) + igi - bsh_ * vr;
        f[PBR]   = -pbr + vr * ir + vi * ii;
        f[QBR]   = -qbr + vi * ir - vr * ii;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Cimtr1<scalar_type, index_type>::evaluateCouplingResidual(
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
      void Cimtr1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Cimtr1");
        in_service_ = initial_values.readBool(InitialValue::in_service).value_or(true);
        const Model::ParameterReader reader(data, "Cimtr1");

        ir_      = in_service_ ? initial_values.requireReal(InitialValue::ir) : ZERO<RealT>;
        ii_      = in_service_ ? initial_values.requireReal(InitialValue::ii) : ZERO<RealT>;
        speed_   = initial_values.requireReal(InitialValue::speed);
        pbranch_ = initial_values.requireReal(InitialValue::pbranch);
        qbranch_ = initial_values.requireReal(InitialValue::qbranch);
        bsh_     = initial_values.requireReal(InitialValue::bsh);
        pmech_   = initial_values.readReal(InitialValue::pmech).value_or(pmech_);

        mva_    = reader.readReal(Params::mva).value_or(mva_);
        Tp_     = reader.readReal(Params::Tp).value_or(Tp_);
        Tpp_    = reader.readNonNegative(Params::Tpp).value_or(Tpp_);
        H_      = reader.readReal(Params::H).value_or(H_);
        X_      = reader.readReal(Params::X).value_or(X_);
        Xp_     = reader.readReal(Params::Xp).value_or(Xp_);
        Xpp_    = reader.readNonNegative(Params::Xpp).value_or(Xpp_);
        Xl_     = reader.readNonNegative(Params::Xl).value_or(Xl_);
        E1_     = reader.readReal(Params::E1).value_or(E1_);
        SE1_    = reader.readNonNegative(Params::SE1).value_or(SE1_);
        E2_     = reader.readReal(Params::E2).value_or(E2_);
        SE2_    = reader.readNonNegative(Params::SE2).value_or(SE2_);
        Switch_ = reader.readInteger(Params::Switch).value_or(Switch_);
        Ra_     = reader.readNonNegative(Params::Ra).value_or(Ra_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Cimtr1<scalar_type, index_type>::initializeMonitor()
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
      void Cimtr1<scalar_type, index_type>::setDerivedParameters()
      {
        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        std::tie(SA_, SB_) = saturationCoefficients(E1_, SE1_, E2_, SE2_);

        dXp_ = Xp_ - Xl_;
        dXs_ = X_ - Xp_;
        Xs_  = Xp_;
        Tk_  = static_cast<RealT>(1.0e-3);
        if (Tpp_ > ZERO<RealT> && Xpp_ > ZERO<RealT>)
        {
          Xs_ = Xpp_;
          Tk_ = Tpp_;
        }
        c1_ = (Xs_ - Xl_) / dXp_;
        c2_ = ONE<RealT> - c1_;
        g_  = c2_ / dXp_;
        G_  = Ra_ / (Ra_ * Ra_ + Xs_ * Xs_);
        B_  = -Xs_ / (Ra_ * Ra_ + Xs_ * Xs_);
      }

    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
