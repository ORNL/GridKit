/**
 * @file Tgov3Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the TGOV3 governor model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/TGOV3/Tgov3.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/TGOV3/Tgov3Data.hpp>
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
       * @brief Construct a TGOV3 governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Tgov3<scalar_type, index_type>::Tgov3(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Tgov3InternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Tgov3ExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Tgov3CouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Tgov3<scalar_type, index_type>::~Tgov3() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Tgov3<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Tgov3SignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &indices[PMECH]);
        }
        return 0;
      }

      /**
       * @brief Validate the TGOV3 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Tgov3<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Tgov3");

        checks.check(va_component_base_ > ZERO<RealT>, "Trate must be positive");
        checks.check(Uc_ < ZERO<RealT> && ZERO<RealT> < Uo_, "Uc must be negative and Uo positive");
        checks.check(Pmin_ <= Pmax_, "Pmin must not exceed Pmax");
        checks.check(ktotal_ > ZERO<RealT>, "K1 + K2 + K3 must be positive");
        checks.check(Prmax_ > ZERO<RealT>, "Prmax must be positive");
        checks.check(dbL_ <= ZERO<RealT> && ZERO<RealT> <= dbH_, "dbL must not be positive and dbH must not be negative");
        checks.check(Gv1_ < Gv2_ && Gv2_ < Gv3_ && Gv3_ < Gv4_ && Gv4_ < Gv5_ && Gv5_ < Gv6_, "Gv points must be strictly increasing");
        checks.check(ZERO<RealT> <= Pgv1_ && Pgv1_ <= Pgv2_ && Pgv2_ <= Pgv3_ && Pgv3_ <= Pgv4_ && Pgv4_ <= Pgv5_ && Pgv5_ <= Pgv6_, "Pgv points must be nonnegative and nondecreasing");
        checks.check(flow_max_ > ZERO<RealT>, "Pgv6 must be positive");
        checks.check(ports_.out.template get<Tgov3SignalOutputs::pmech>().connected(), "pmech output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Tgov3<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Tgov3: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();

        const ScalarT omega{speed_};
        const ScalarT ivalve{ivalve_};
        const ScalarT pref{this->toComponentBase(pref_)};
        const ScalarT paux{this->toComponentBase(paux_)};

        const ScalarT wdb = Math::deadband2(K_ * omega, K_ * dbL_, K_ * dbH_);
        const ScalarT pv{std::clamp(static_cast<RealT>(pref + paux - wdb), Pmin_, Pmax_)};
        const ScalarT opening = valveFlow(ivalve);

        y[XLL]   = wdb;
        y[PV]    = pv;
        y[P4]    = pv;
        y[PR]    = pv / opening;
        y[P6]    = pv;
        y[FLOW]  = pv;
        y[PMECH] = pmech_;

        w[OMEGA]  = ScalarT{speed_};
        w[IVALVE] = ScalarT{ivalve_};
        w[PREF]   = ScalarT{pref_};
        w[PAUX]   = ScalarT{paux_};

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
      int Tgov3<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XLL] = true;
        tag_[PV]  = true;
        tag_[P4]  = true;
        tag_[PR]  = true;
        tag_[P6]  = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Tgov3<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Tgov3<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Tgov3<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Tgov3<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Tgov3<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT xll   = y[XLL];
        const ScalarT pv    = y[PV];
        const ScalarT p4    = y[P4];
        const ScalarT pr    = y[PR];
        const ScalarT p6    = y[P6];
        const ScalarT flow  = y[FLOW];
        const ScalarT pmech = y[PMECH];

        const ScalarT xll_dot = yp[XLL];
        const ScalarT pv_dot  = yp[PV];
        const ScalarT p4_dot  = yp[P4];
        const ScalarT pr_dot  = yp[PR];
        const ScalarT p6_dot  = yp[P6];

        const ScalarT omega  = w[OMEGA];
        const ScalarT ivalve = w[IVALVE];
        const ScalarT pref   = this->toComponentBase(w[PREF]);
        const ScalarT paux   = this->toComponentBase(w[PAUX]);

        const ScalarT wdb = Math::deadband2(K_ * omega, K_ * dbL_, K_ * dbH_);
        const ScalarT cv  = Math::leadlag(wdb, xll, T2_, T1_);

        f[XLL]   = -xll_dot + (wdb - xll) / T1_;
        f[PV]    = -pv_dot + Math::antiwindup(pv, Math::clamp((pref + paux - cv - pv) / T3_, Uc_, Uo_), Pmin_, Pmax_);
        f[P4]    = -p4_dot + (pv - p4) / T4_;
        f[PR]    = -pr_dot + Math::antiwindup(pr, p4 - flow, ZERO<RealT>, Prmax_) / T5_;
        f[P6]    = -p6_dot + (flow - p6) / T6_;
        f[FLOW]  = -flow + pr * valveFlow(ivalve);
        f[PMECH] = -this->toComponentBase(pmech) + K1_ * p4 + K2_ * flow + K3_ * p6;

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Evaluate the intercept valve characteristic
       *
       * Sum of five linear segments.
       *
       * @param[in] position Intercept valve position.
       * @return Flow at unit reheater pressure.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Tgov3<scalar_type, index_type>::valveFlow(ScalarT position) const
      {
        return Pgv1_
               + Math::linseg(position, Gv1_, Gv2_, Pgv2_ - Pgv1_)
               + Math::linseg(position, Gv2_, Gv3_, Pgv3_ - Pgv2_)
               + Math::linseg(position, Gv3_, Gv4_, Pgv4_ - Pgv3_)
               + Math::linseg(position, Gv4_, Gv5_, Pgv5_ - Pgv4_)
               + Math::linseg(position, Gv5_, Gv6_, Pgv6_ - Pgv5_);
      }

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. The operating point supplies the required values.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Tgov3<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Tgov3");
        const Model::ParameterReader    reader(data, "Tgov3");

        pmech_  = initial_values.requireReal(InitialValue::pmech);
        speed_  = initial_values.readReal(InitialValue::speed).value_or(speed_);
        ivalve_ = initial_values.readReal(InitialValue::ivalve).value_or(ivalve_);
        pref_   = initial_values.readReal(InitialValue::pref).value_or(pref_);
        paux_   = initial_values.readReal(InitialValue::paux).value_or(paux_);

        // A missing rating leaves the zero component base that verify() rejects
        if (const auto rating = reader.readReal(Params::Trate))
        {
          this->setComponentBase(*rating * static_cast<RealT>(1.0e6));
        }
        K_     = reader.readNonNegative(Params::K).value_or(K_);
        T1_    = reader.readNonNegative(Params::T1).value_or(T1_);
        T2_    = reader.readNonNegative(Params::T2).value_or(T2_);
        T3_    = reader.readNonNegative(Params::T3).value_or(T3_);
        Uo_    = reader.readReal(Params::Uo).value_or(Uo_);
        Uc_    = reader.readReal(Params::Uc).value_or(Uc_);
        Pmax_  = reader.readReal(Params::Pmax).value_or(Pmax_);
        Pmin_  = reader.readReal(Params::Pmin).value_or(Pmin_);
        T4_    = reader.readNonNegative(Params::T4).value_or(T4_);
        K1_    = reader.readReal(Params::K1).value_or(K1_);
        T5_    = reader.readNonNegative(Params::T5).value_or(T5_);
        K2_    = reader.readReal(Params::K2).value_or(K2_);
        T6_    = reader.readNonNegative(Params::T6).value_or(T6_);
        K3_    = reader.readReal(Params::K3).value_or(K3_);
        Prmax_ = reader.readReal(Params::Prmax).value_or(Prmax_);
        Gv1_   = reader.readReal(Params::Gv1).value_or(Gv1_);
        Pgv1_  = reader.readReal(Params::Pgv1).value_or(Pgv1_);
        Gv2_   = reader.readReal(Params::Gv2).value_or(Gv2_);
        Pgv2_  = reader.readReal(Params::Pgv2).value_or(Pgv2_);
        Gv3_   = reader.readReal(Params::Gv3).value_or(Gv3_);
        Pgv3_  = reader.readReal(Params::Pgv3).value_or(Pgv3_);
        Gv4_   = reader.readReal(Params::Gv4).value_or(Gv4_);
        Pgv4_  = reader.readReal(Params::Pgv4).value_or(Pgv4_);
        Gv5_   = reader.readReal(Params::Gv5).value_or(Gv5_);
        Pgv5_  = reader.readReal(Params::Pgv5).value_or(Pgv5_);
        Gv6_   = reader.readReal(Params::Gv6).value_or(Gv6_);
        Pgv6_  = reader.readReal(Params::Pgv6).value_or(Pgv6_);
        dbH_   = reader.readReal(Params::dbH).value_or(dbH_);
        dbL_   = reader.readReal(Params::dbL).value_or(dbL_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Tgov3<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[PMECH]; });
        monitor_->set(Variable::valve, [this]
                      { return y_.getData()[PV]; });
        monitor_->set(Variable::reheat, [this]
                      { return y_.getData()[PR]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Tgov3<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<TGOV3_MANIFEST>({&T1_, &T3_, &T4_, &T5_, &T6_});

        ktotal_                   = K1_ + K2_ + K3_;
        const bool curve_supplied = Gv1_ != ZERO<RealT> || Gv2_ != ZERO<RealT> || Gv3_ != ZERO<RealT> || Gv4_ != ZERO<RealT> || Gv5_ != ZERO<RealT> || Gv6_ != ZERO<RealT>
                                    || Pgv1_ != ZERO<RealT> || Pgv2_ != ZERO<RealT> || Pgv3_ != ZERO<RealT> || Pgv4_ != ZERO<RealT> || Pgv5_ != ZERO<RealT> || Pgv6_ != ZERO<RealT>;
        if (!curve_supplied)
        {
          // Published characteristic: 0.8 flow at 0.3 opening and full flow at full opening
          Gv2_  = static_cast<RealT>(0.3);
          Pgv2_ = static_cast<RealT>(0.8);
          Gv3_  = static_cast<RealT>(0.475);
          Pgv3_ = static_cast<RealT>(0.85);
          Gv4_  = static_cast<RealT>(0.65);
          Pgv4_ = static_cast<RealT>(0.9);
          Gv5_  = static_cast<RealT>(0.825);
          Pgv5_ = static_cast<RealT>(0.95);
          Gv6_  = static_cast<RealT>(1.0);
          Pgv6_ = static_cast<RealT>(1.0);
        }
        flow_max_ = Pgv6_;
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
