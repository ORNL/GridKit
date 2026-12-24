/**
 * @file BpagstcImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the BPAGSTC governor model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/BPAGSTC/Bpagstc.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/BPAGSTC/BpagstcData.hpp>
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
       * @brief Construct a BPAGSTC governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Bpagstc<scalar_type, index_type>::Bpagstc(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<BpagstcInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<BpagstcExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<BpagstcCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Bpagstc<scalar_type, index_type>::~Bpagstc() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Bpagstc<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<BpagstcSignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &indices[PMECH]);
        }
        return 0;
      }

      /**
       * @brief Validate the BPAGSTC configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Bpagstc<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Bpagstc");

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Pdown_ < ZERO<RealT> && ZERO<RealT> < Pup_, "Pdown must be negative and Pup positive");
        checks.check(Pmin_ <= Pmax_, "Pmin must not exceed Pmax");
        checks.check(ftotal_ > ZERO<RealT>, "the turbine fractions must have a positive sum");
        checks.check(ports_.out.template get<BpagstcSignalOutputs::pmech>().connected(), "pmech output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Bpagstc<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Bpagstc: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();

        const ScalarT omega{speed_};
        const ScalarT pref{this->toComponentBase(pref_)};
        const ScalarT paux{this->toComponentBase(paux_)};

        const ScalarT xll = K1_ * omega;
        const ScalarT pgv{std::clamp(static_cast<RealT>(pref + paux - xll), Pmin_, Pmax_)};

        y[PGV]   = pgv;
        y[XLL]   = xll;
        y[Y3]    = pgv;
        y[Y4]    = pgv;
        y[Y5]    = pgv;
        y[Y6]    = pgv;
        y[PMECH] = pmech_;

        w[OMEGA] = ScalarT{speed_};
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
      int Bpagstc<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[PGV] = true;
        tag_[XLL] = true;
        tag_[Y3]  = true;
        tag_[Y4]  = true;
        tag_[Y5]  = true;
        tag_[Y6]  = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Bpagstc<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Bpagstc<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Bpagstc<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Bpagstc<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Bpagstc<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT pgv   = y[PGV];
        const ScalarT xll   = y[XLL];
        const ScalarT y3    = y[Y3];
        const ScalarT y4    = y[Y4];
        const ScalarT y5    = y[Y5];
        const ScalarT y6    = y[Y6];
        const ScalarT pmech = y[PMECH];

        const ScalarT pgv_dot = yp[PGV];
        const ScalarT xll_dot = yp[XLL];
        const ScalarT y3_dot  = yp[Y3];
        const ScalarT y4_dot  = yp[Y4];
        const ScalarT y5_dot  = yp[Y5];
        const ScalarT y6_dot  = yp[Y6];

        const ScalarT omega = w[OMEGA];
        const ScalarT pref  = this->toComponentBase(w[PREF]);
        const ScalarT paux  = this->toComponentBase(w[PAUX]);

        f[PGV]   = -pgv_dot + Math::antiwindup(pgv, Math::clamp((pref + paux - Math::leadlag(K1_ * omega, xll, T2_, T1_) - pgv) / T3_, Pdown_, Pup_), Pmin_, Pmax_);
        f[XLL]   = -xll_dot + (K1_ * omega - xll) / T1_;
        f[Y3]    = -y3_dot + (pgv - y3) / Tch_;
        f[Y4]    = -y4_dot + (y3 - y4) / Trh1_;
        f[Y5]    = -y5_dot + (y4 - y5) / Trh2_;
        f[Y6]    = -y6_dot + (y5 - y6) / Tco_;
        f[PMECH] = -this->toComponentBase(pmech) + Fvhp_ * y3 + Fhp_ * y4 + Fip_ * y5 + Flp_ * y6;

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
      void Bpagstc<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Bpagstc");
        const Model::ParameterReader    reader(data, "Bpagstc");

        pmech_ = initial_values.requireReal(InitialValue::pmech);
        speed_ = initial_values.readReal(InitialValue::speed).value_or(speed_);
        pref_  = initial_values.readReal(InitialValue::pref).value_or(pref_);
        paux_  = initial_values.readReal(InitialValue::paux).value_or(paux_);

        mva_   = reader.readReal(Params::mva).value_or(mva_);
        K1_    = reader.readNonNegative(Params::K1).value_or(K1_);
        T1_    = reader.readNonNegative(Params::T1).value_or(T1_);
        T2_    = reader.readNonNegative(Params::T2).value_or(T2_);
        T3_    = reader.readNonNegative(Params::T3).value_or(T3_);
        Pup_   = reader.readReal(Params::Pup).value_or(Pup_);
        Pdown_ = reader.readReal(Params::Pdown).value_or(Pdown_);
        Pmax_  = reader.readReal(Params::Pmax).value_or(Pmax_);
        Pmin_  = reader.readReal(Params::Pmin).value_or(Pmin_);
        Tch_   = reader.readNonNegative(Params::Tch).value_or(Tch_);
        Fvhp_  = reader.readReal(Params::Fvhp).value_or(Fvhp_);
        Trh1_  = reader.readNonNegative(Params::Trh1).value_or(Trh1_);
        Fhp_   = reader.readReal(Params::Fhp).value_or(Fhp_);
        Trh2_  = reader.readNonNegative(Params::Trh2).value_or(Trh2_);
        Fip_   = reader.readReal(Params::Fip).value_or(Fip_);
        Tco_   = reader.readNonNegative(Params::Tco).value_or(Tco_);
        Flp_   = reader.readReal(Params::Flp).value_or(Flp_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Bpagstc<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[PMECH]; });
        monitor_->set(Variable::valve, [this]
                      { return y_.getData()[PGV]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Bpagstc<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<BPAGSTC_MANIFEST>({&T1_, &T3_, &Tch_, &Trh1_, &Trh2_, &Tco_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        ftotal_ = Fvhp_ + Fhp_ + Fip_ + Flp_;
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
