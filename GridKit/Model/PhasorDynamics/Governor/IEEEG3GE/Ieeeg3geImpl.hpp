/**
 * @file Ieeeg3geImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the IEEEG3GE governor model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/IEEEG3GE/Ieeeg3ge.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/IEEEG3GE/Ieeeg3geData.hpp>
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
       * @brief Construct a IEEEG3GE governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Ieeeg3ge<scalar_type, index_type>::Ieeeg3ge(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Ieeeg3geInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Ieeeg3geExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Ieeeg3geCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Ieeeg3ge<scalar_type, index_type>::~Ieeeg3ge() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Ieeeg3ge<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Ieeeg3geSignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &indices[PMECH]);
        }
        return 0;
      }

      /**
       * @brief Validate the IEEEG3GE configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Ieeeg3ge<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Ieeeg3ge");

        checks.check(va_component_base_ > ZERO<RealT>, "Trate must be positive");
        checks.check(Uc_ < ZERO<RealT> && Uo_ > ZERO<RealT>, "Uc must be negative and Uo positive");
        checks.check(Pmin_ < Pmax_, "Pmin must be less than Pmax");
        checks.check(Kturb_ > ZERO<RealT> && Bturb_ > ZERO<RealT>, "Kturb and Bturb must be positive");
        checks.check(Gv1_ < Gv2_ && Gv2_ < Gv3_ && Gv3_ < Gv4_ && Gv4_ < Gv5_ && Gv5_ < Gv6_, "Gv points must be strictly increasing");
        checks.check(Pgv1_ <= Pgv2_ && Pgv2_ <= Pgv3_ && Pgv3_ <= Pgv4_ && Pgv4_ <= Pgv5_ && Pgv5_ <= Pgv6_, "Pgv points must be nondecreasing");
        checks.check(curve_on_ == ZERO<RealT> || Pgv1_ < Pgv6_, "Pgv6 must exceed Pgv1");
        checks.check(curve_on_ == ZERO<RealT> || (Gv1_ <= Pmin_ && Pmax_ <= Gv6_), "the gain curve must span Pmin and Pmax");
        checks.check(Eps_ == ZERO<RealT>, "deadband hysteresis Eps is not supported");
        checks.check(db2_ == ZERO<RealT>, "backlash db2 is not supported");
        checks.check(Rperm_ > ZERO<RealT>, "Rperm must be positive");
        checks.check(ports_.out.template get<Ieeeg3geSignalOutputs::pmech>().connected(), "pmech output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Ieeeg3ge<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Ieeeg3ge: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();

        const ScalarT omega{speed_};
        const ScalarT pref{this->toComponentBase(pref_)};
        const ScalarT paux{this->toComponentBase(paux_)};

        const ScalarT wdb = Math::deadband1(freq_system_base_ * omega, -db1_, db1_) / freq_system_base_;
        const ScalarT g{std::clamp(static_cast<RealT>((pref + paux - wdb) / Rperm_), Pmin_, Pmax_)};
        const ScalarT pgv = gatePower(g);
        const ScalarT err = pref + paux - wdb - Rperm_ * g;

        y[XT]    = pgv;
        y[XP]    = err;
        y[G]     = g;
        y[XR]    = g;
        y[PGV]   = pgv;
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
      int Ieeeg3ge<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XT] = true;
        tag_[XP] = true;
        tag_[G]  = true;
        tag_[XR] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Ieeeg3ge<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Ieeeg3ge<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Ieeeg3ge<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Ieeeg3ge<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Ieeeg3ge<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT xt    = y[XT];
        const ScalarT xp    = y[XP];
        const ScalarT g     = y[G];
        const ScalarT xr    = y[XR];
        const ScalarT pgv   = y[PGV];
        const ScalarT pmech = y[PMECH];

        const ScalarT xt_dot = yp[XT];
        const ScalarT xp_dot = yp[XP];
        const ScalarT g_dot  = yp[G];
        const ScalarT xr_dot = yp[XR];

        const ScalarT omega = w[OMEGA];
        const ScalarT pref  = this->toComponentBase(w[PREF]);
        const ScalarT paux  = this->toComponentBase(w[PAUX]);

        const ScalarT wdb = Math::deadband1(freq_system_base_ * omega, -db1_, db1_) / freq_system_base_;
        const ScalarT err = pref + paux - wdb - Rperm_ * g - Rtemp_ * (g - xr);

        f[XT]    = -xt_dot + (pgv - xt) / (Bturb_ * Tw_);
        f[XP]    = -xp_dot + (err - xp) / Tp_;
        f[G]     = -g_dot + Math::antiwindup(g, Math::clamp(xp / Tg_, Uc_, Uo_), Pmin_, Pmax_);
        f[XR]    = -xr_dot + (g - xr) / Tr_;
        f[PGV]   = -pgv + gatePower(g);
        f[PMECH] = -this->toComponentBase(pmech) + Kturb_ * Math::leadlag(pgv, xt, Aturb_ * Tw_, Bturb_ * Tw_);

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Evaluate the nonlinear gain curve
       *
       * Sum of five linear segments, or the identity when no curve is supplied.
       *
       * @param[in] gate Gate position.
       * @return Turbine power.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Ieeeg3ge<scalar_type, index_type>::gatePower(ScalarT gate) const
      {
        const ScalarT curve = Pgv1_
                              + Math::linseg(gate, Gv1_, Gv2_, Pgv2_ - Pgv1_)
                              + Math::linseg(gate, Gv2_, Gv3_, Pgv3_ - Pgv2_)
                              + Math::linseg(gate, Gv3_, Gv4_, Pgv4_ - Pgv3_)
                              + Math::linseg(gate, Gv4_, Gv5_, Pgv5_ - Pgv4_)
                              + Math::linseg(gate, Gv5_, Gv6_, Pgv6_ - Pgv5_);
        return gate + curve_on_ * (curve - gate);
      }

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. The operating point supplies the required values.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Ieeeg3ge<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Ieeeg3ge");
        const Model::ParameterReader    reader(data, "Ieeeg3ge");

        pmech_ = initial_values.requireReal(InitialValue::pmech);
        speed_ = initial_values.readReal(InitialValue::speed).value_or(speed_);
        pref_  = initial_values.readReal(InitialValue::pref).value_or(pref_);
        paux_  = initial_values.readReal(InitialValue::paux).value_or(paux_);

        // A missing rating leaves the zero component base that verify() rejects
        if (const auto rating = reader.readReal(Params::Trate))
        {
          this->setComponentBase(*rating * static_cast<RealT>(1.0e6));
        }
        Tg_    = reader.readNonNegative(Params::Tg).value_or(Tg_);
        Tp_    = reader.readNonNegative(Params::Tp).value_or(Tp_);
        Uo_    = reader.readReal(Params::Uo).value_or(Uo_);
        Uc_    = reader.readReal(Params::Uc).value_or(Uc_);
        Pmax_  = reader.readReal(Params::Pmax).value_or(Pmax_);
        Pmin_  = reader.readReal(Params::Pmin).value_or(Pmin_);
        Rperm_ = reader.readReal(Params::Rperm).value_or(Rperm_);
        Rtemp_ = reader.readReal(Params::Rtemp).value_or(Rtemp_);
        Tr_    = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Tw_    = reader.readNonNegative(Params::Tw).value_or(Tw_);
        Kturb_ = reader.readReal(Params::Kturb).value_or(Kturb_);
        Aturb_ = reader.readReal(Params::Aturb).value_or(Aturb_);
        Bturb_ = reader.readReal(Params::Bturb).value_or(Bturb_);
        db1_   = reader.readNonNegative(Params::db1).value_or(db1_);
        Eps_   = reader.readReal(Params::Eps).value_or(Eps_);
        db2_   = reader.readReal(Params::db2).value_or(db2_);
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

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Ieeeg3ge<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[PMECH]; });
        monitor_->set(Variable::gate, [this]
                      { return y_.getData()[G]; });
        monitor_->set(Variable::pilot, [this]
                      { return y_.getData()[XP]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Ieeeg3ge<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<IEEEG3GE_MANIFEST>({&Tg_, &Tp_, &Tr_, &Tw_});

        const bool curve_supplied = Gv1_ != ZERO<RealT> || Gv2_ != ZERO<RealT> || Gv3_ != ZERO<RealT> || Gv4_ != ZERO<RealT> || Gv5_ != ZERO<RealT> || Gv6_ != ZERO<RealT>
                                    || Pgv1_ != ZERO<RealT> || Pgv2_ != ZERO<RealT> || Pgv3_ != ZERO<RealT> || Pgv4_ != ZERO<RealT> || Pgv5_ != ZERO<RealT> || Pgv6_ != ZERO<RealT>;
        if (curve_supplied)
        {
          curve_on_ = ONE<RealT>;
        }
        else
        {
          // Distinct points keep the masked segments finite
          Gv2_ = static_cast<RealT>(0.2);
          Gv3_ = static_cast<RealT>(0.4);
          Gv4_ = static_cast<RealT>(0.6);
          Gv5_ = static_cast<RealT>(0.8);
          Gv6_ = ONE<RealT>;
        }
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
