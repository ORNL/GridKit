/**
 * @file W2301Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the W2301 governor model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/W2301/W2301.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/W2301/W2301Data.hpp>
#include <GridKit/Model/PhasorDynamics/TimeConstants.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Construct a W2301 governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      W2301<scalar_type, index_type>::W2301(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<W2301InternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<W2301ExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<W2301CouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      W2301<scalar_type, index_type>::~W2301() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int W2301<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<W2301SignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &indices[PMECH]);
        }
        return 0;
      }

      /**
       * @brief Validate the W2301 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks W2301<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("W2301");

        checks.check(va_component_base_ > ZERO<RealT>, "Trate must be positive");
        checks.check(Alpha_ < static_cast<RealT>(1.05), "Alpha must be less than 1.05");
        checks.check(Beta_ > ZERO<RealT>, "Beta must be positive");
        checks.check(Gamma_ > ZERO<RealT>, "Gamma must be positive");
        checks.check(Gain_ > ZERO<RealT>, "Gain must be positive");
        checks.check(Velamx_ > ZERO<RealT>, "Velamx must be positive");
        checks.check(Gmin_ < Gmax_, "Gmin must be less than Gmax");
        checks.check(ports_.out.template get<W2301SignalOutputs::pmech>().connected(), "pmech output signal must be assigned");
        checks.check(ports_.in.template get<W2301SignalInputs::pelec>().connected(), "pelec input signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int W2301<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "W2301: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();

        const ScalarT pmech{pmech_};
        const ScalarT omega{speed_};
        const ScalarT pelec{this->toComponentBase(pelec_)};

        const ScalarT xt   = this->toComponentBase(pmech) + D_ * omega;
        const ScalarT gate = xt / Gain_ + Gnl_;

        y[PMEAS] = pelec;
        y[XI]    = gate;
        y[GATE]  = gate;
        y[XT]    = xt;
        y[XW]    = omega;
        y[PMECH] = pmech_;

        w[OMEGA] = ScalarT{speed_};
        w[PELEC] = ScalarT{pelec_};
        w[PREF]  = ScalarT{pref_};
        w[PAUX]  = ScalarT{paux_};

        w_.setDataUpdated();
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
      int W2301<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[PMEAS] = true;
        tag_[XI]    = true;
        tag_[GATE]  = true;
        tag_[XT]    = true;
        tag_[XW]    = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int W2301<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void W2301<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int W2301<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* W2301<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int W2301<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT pmeas = y[PMEAS];
        const ScalarT xi    = y[XI];
        const ScalarT gate  = y[GATE];
        const ScalarT xt    = y[XT];
        const ScalarT xw    = y[XW];
        const ScalarT pmech = y[PMECH];

        const ScalarT pmeas_dot = yp[PMEAS];
        const ScalarT xi_dot    = yp[XI];
        const ScalarT gate_dot  = yp[GATE];
        const ScalarT xt_dot    = yp[XT];
        const ScalarT xw_dot    = yp[XW];

        const ScalarT omega = w[OMEGA];
        const ScalarT pelec = this->toComponentBase(w[PELEC]);
        const ScalarT pref  = this->toComponentBase(w[PREF]);
        const ScalarT paux  = this->toComponentBase(w[PAUX]);

        const ScalarT ew    = Gamma_ * (pref + paux - pmeas) - Math::leadlag(omega, xw, TWO<RealT> * Beta_, TIME_CONSTANT_MINIMUM<RealT>);
        const ScalarT gcmd  = xi + HALF<RealT> * Rho_ * ki_ * ew;
        const ScalarT pturb = Gain_ * (gate - Gnl_);

        f[PMEAS] = -pmeas_dot + (pelec - pmeas) / Tp_;
        f[XI]    = -xi_dot + ki_ * ew;
        f[GATE]  = -gate_dot + Math::antiwindup(gate, Math::slew((gcmd - gate) / TV_, Velamx_), Gmin_, Gmax_);
        f[XT]    = -xt_dot + (pturb - xt) / Tturb_;
        f[XW]    = -xw_dot + (omega - xw) / TIME_CONSTANT_MINIMUM<RealT>;
        f[PMECH] = -this->toComponentBase(pmech) + Math::leadlag(pturb, xt, Kt_ * Tturb_, Tturb_) - D_ * omega;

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
      void W2301<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "W2301");
        const Model::ParameterReader    reader(data, "W2301");

        pmech_ = initial_values.requireReal(InitialValue::pmech);
        speed_ = initial_values.readReal(InitialValue::speed).value_or(speed_);
        pelec_ = initial_values.readReal(InitialValue::pelec).value_or(pelec_);
        pref_  = initial_values.readReal(InitialValue::pref).value_or(pref_);
        paux_  = initial_values.readReal(InitialValue::paux).value_or(paux_);

        // A missing rating leaves the zero component base that verify() rejects
        if (const auto rating = reader.readReal(Params::Trate))
        {
          this->setComponentBase(*rating * static_cast<RealT>(1.0e6));
        }
        Tp_     = reader.readNonNegative(Params::Tp).value_or(Tp_);
        Alpha_  = reader.readReal(Params::Alpha).value_or(Alpha_);
        Beta_   = reader.readReal(Params::Beta).value_or(Beta_);
        Rho_    = reader.readNonNegative(Params::Rho).value_or(Rho_);
        Gamma_  = reader.readReal(Params::Gamma).value_or(Gamma_);
        Gain_   = reader.readReal(Params::Gain).value_or(Gain_);
        TV_     = reader.readNonNegative(Params::TV).value_or(TV_);
        Velamx_ = reader.readReal(Params::Velamx).value_or(Velamx_);
        Gmax_   = reader.readReal(Params::Gmax).value_or(Gmax_);
        Gmin_   = reader.readReal(Params::Gmin).value_or(Gmin_);
        Gnl_    = reader.readReal(Params::Gnl).value_or(Gnl_);
        Tturb_  = reader.readNonNegative(Params::Tturb).value_or(Tturb_);
        D_      = reader.readReal(Params::D).value_or(D_);
        Kt_     = reader.readReal(Params::Kt).value_or(Kt_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void W2301<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[PMECH]; });
        monitor_->set(Variable::gate, [this]
                      { return y_.getData()[GATE]; });
        monitor_->set(Variable::pmeas, [this]
                      { return y_.getData()[PMEAS]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void W2301<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<W2301_MANIFEST>({&Tp_, &TV_, &Tturb_});

        ki_ = ONE<RealT> / (Beta_ * (static_cast<RealT>(1.05) - Alpha_));
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
