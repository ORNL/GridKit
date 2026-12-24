/**
 * @file Bbgov1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the BBGOV1 governor model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/BBGOV1/Bbgov1.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/BBGOV1/Bbgov1Data.hpp>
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
       * @brief Construct a BBGOV1 governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Bbgov1<scalar_type, index_type>::Bbgov1(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Bbgov1InternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Bbgov1ExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Bbgov1CouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Bbgov1<scalar_type, index_type>::~Bbgov1() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Bbgov1<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Bbgov1SignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &indices[PMECH]);
        }
        return 0;
      }

      /**
       * @brief Validate the BBGOV1 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Bbgov1<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Bbgov1");

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Kls_ > ZERO<RealT>, "Kls must be positive");
        checks.check(Kp_ > ZERO<RealT> && Kd_ > ZERO<RealT>, "Kp and Kd must be positive");
        checks.check(Pmin_ < Pmax_, "Pmin must be less than Pmax");
        checks.check(Switch_ != static_cast<IdxT>(0) || ports_.in.template get<Bbgov1SignalInputs::pelec>().connected(), "pelec signal is required when Switch is 0");
        checks.check(ports_.out.template get<Bbgov1SignalOutputs::pmech>().connected(), "pmech output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Bbgov1<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Bbgov1: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();

        const ScalarT pmech{pmech_};
        const ScalarT pelec{this->toComponentBase(pelec_)};

        const ScalarT p4    = this->toComponentBase(pmech);
        const ScalarT p5    = K2_ * p4;
        const ScalarT pmeas = (ONE<RealT> - inlet_on_) * pelec + inlet_on_ * p4;

        y[XG]    = pmeas;
        y[PMEAS] = pmeas;
        y[XI]    = p4 / Kd_;
        y[XD]    = p4;
        y[P4]    = p4;
        y[P5]    = p5;
        y[P6]    = K3_ * p5;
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
      int Bbgov1<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XG]    = true;
        tag_[PMEAS] = true;
        tag_[XI]    = true;
        tag_[XD]    = true;
        tag_[P4]    = true;
        tag_[P5]    = true;
        tag_[P6]    = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Bbgov1<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Bbgov1<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Bbgov1<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Bbgov1<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Bbgov1<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT xg    = y[XG];
        const ScalarT pmeas = y[PMEAS];
        const ScalarT xi    = y[XI];
        const ScalarT xd    = y[XD];
        const ScalarT p4    = y[P4];
        const ScalarT p5    = y[P5];
        const ScalarT p6    = y[P6];
        const ScalarT pmech = y[PMECH];

        const ScalarT xg_dot    = yp[XG];
        const ScalarT pmeas_dot = yp[PMEAS];
        const ScalarT xi_dot    = yp[XI];
        const ScalarT xd_dot    = yp[XD];
        const ScalarT p4_dot    = yp[P4];
        const ScalarT p5_dot    = yp[P5];
        const ScalarT p6_dot    = yp[P6];

        const ScalarT omega = w[OMEGA];
        const ScalarT pelec = this->toComponentBase(w[PELEC]);
        const ScalarT pref  = this->toComponentBase(w[PREF]);
        const ScalarT paux  = this->toComponentBase(w[PAUX]);

        const ScalarT ys = Math::clamp(pref + paux - xg - Math::deadband2(Ks_ * omega, -Ks_ * fcut_, Ks_ * fcut_), -Kls_, Kls_);
        const ScalarT ep = ys + xg - pmeas;

        f[XG]    = -xg_dot + Kg_ / Kls_ * ys;
        f[PMEAS] = -pmeas_dot + ((ONE<RealT> - inlet_on_) * pelec + inlet_on_ * p4 - pmeas) / T1_;
        f[XI]    = -xi_dot + Kp_ / Tn_ * ep;
        f[XD]    = -xd_dot + (Kd_ * (Kp_ * ep + xi) - xd) / Td_;
        f[P4]    = -p4_dot + (Math::clamp(xd, Pmin_, Pmax_) - p4) / T4_;
        f[P5]    = -p5_dot + (K2_ * p4 - p5) / T5_;
        f[P6]    = -p6_dot + (K3_ * p5 - p6) / T6_;
        f[PMECH] = -this->toComponentBase(pmech) + (ONE<RealT> - K2_) * p4 + (ONE<RealT> - K3_) * p5 + p6;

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
      void Bbgov1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Bbgov1");
        const Model::ParameterReader    reader(data, "Bbgov1");

        pmech_ = initial_values.requireReal(InitialValue::pmech);
        speed_ = initial_values.readReal(InitialValue::speed).value_or(speed_);
        pelec_ = initial_values.readReal(InitialValue::pelec).value_or(pelec_);
        pref_  = initial_values.readReal(InitialValue::pref).value_or(pref_);
        paux_  = initial_values.readReal(InitialValue::paux).value_or(paux_);

        mva_    = reader.readReal(Params::mva).value_or(mva_);
        fcut_   = reader.readNonNegative(Params::fcut).value_or(fcut_);
        Ks_     = reader.readNonNegative(Params::Ks).value_or(Ks_);
        Kls_    = reader.readReal(Params::Kls).value_or(Kls_);
        Kg_     = reader.readNonNegative(Params::Kg).value_or(Kg_);
        Kp_     = reader.readReal(Params::Kp).value_or(Kp_);
        Tn_     = reader.readNonNegative(Params::Tn).value_or(Tn_);
        Kd_     = reader.readReal(Params::Kd).value_or(Kd_);
        Td_     = reader.readNonNegative(Params::Td).value_or(Td_);
        T4_     = reader.readNonNegative(Params::T4).value_or(T4_);
        K2_     = reader.readReal(Params::K2).value_or(K2_);
        T5_     = reader.readNonNegative(Params::T5).value_or(T5_);
        K3_     = reader.readReal(Params::K3).value_or(K3_);
        T6_     = reader.readNonNegative(Params::T6).value_or(T6_);
        T1_     = reader.readNonNegative(Params::T1).value_or(T1_);
        Switch_ = reader.readInteger(Params::Switch).value_or(Switch_);
        Pmax_   = reader.readReal(Params::Pmax).value_or(Pmax_);
        Pmin_   = reader.readReal(Params::Pmin).value_or(Pmin_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Bbgov1<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[PMECH]; });
        monitor_->set(Variable::setpoint, [this]
                      { return y_.getData()[XG]; });
        monitor_->set(Variable::valve, [this]
                      { return y_.getData()[XD]; });
        monitor_->set(Variable::pmeas, [this]
                      { return y_.getData()[PMEAS]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Bbgov1<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<BBGOV1_MANIFEST>({&Tn_, &Td_, &T4_, &T5_, &T6_, &T1_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        if (Switch_ != static_cast<IdxT>(0))
        {
          inlet_on_ = ONE<RealT>;
        }
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
