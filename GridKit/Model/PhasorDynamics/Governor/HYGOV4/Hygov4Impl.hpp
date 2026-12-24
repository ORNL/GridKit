/**
 * @file Hygov4Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the HYGOV4 governor model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/HYGOV4/Hygov4.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/HYGOV4/Hygov4Data.hpp>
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
       * @brief Construct a HYGOV4 governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Hygov4<scalar_type, index_type>::Hygov4(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Hygov4InternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Hygov4ExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Hygov4CouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Hygov4<scalar_type, index_type>::~Hygov4() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Hygov4<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Hygov4SignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &indices[PMECH]);
        }
        return 0;
      }

      /**
       * @brief Validate the HYGOV4 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Hygov4<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Hygov4");

        checks.check(va_component_base_ > ZERO<RealT>, "Trate must be positive");
        checks.check(Pmin_ < Pmax_, "Pmin must be less than Pmax");
        checks.check(Uc_ < ZERO<RealT> && ZERO<RealT> < Uo_, "Uc must be negative and Uo positive");
        checks.check(At_ > ZERO<RealT> && head_dam_ > ZERO<RealT>, "At and the dam head must be positive");
        checks.check(Eps_ == ZERO<RealT>, "deadband hysteresis is not modeled; Eps must be zero");
        checks.check(db2_ == ZERO<RealT>, "gate backlash is not modeled; db2 must be zero");
        checks.check(Bgv0_ == ZERO<RealT> && Bgv1_ == ZERO<RealT> && Bgv2_ == ZERO<RealT> && Bgv3_ == ZERO<RealT> && Bgv4_ == ZERO<RealT> && Bgv5_ == ZERO<RealT> && Bmax_ == ZERO<RealT>, "the Kaplan blade servo is not modeled; Bgv and Bmax must be zero");
        checks.check(Gv0_ < Gv1_ && Gv1_ < Gv2_ && Gv2_ < Gv3_ && Gv3_ < Gv4_ && Gv4_ < Gv5_, "Gv points must be strictly increasing");
        checks.check(Pgv0_ <= Pgv1_ && Pgv1_ <= Pgv2_ && Pgv2_ <= Pgv3_ && Pgv3_ <= Pgv4_ && Pgv4_ <= Pgv5_, "Pgv points must be non-decreasing");
        checks.check(Pmin_ >= Gv0_ && (curve_on_ == ZERO<RealT> || Pmax_ <= Gv5_), "Pmin and Pmax must be within the Gv points");
        checks.check(Rperm_ > ZERO<RealT>, "Rperm must be positive");
        checks.check(ports_.out.template get<Hygov4SignalOutputs::pmech>().connected(), "pmech output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Hygov4<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Hygov4: cannot initialize with invalid configuration\n";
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

        y[XP]    = err;
        y[G]     = g;
        y[XR]    = g;
        y[Q]     = std::sqrt(head_dam_) * pgv;
        y[PGV]   = pgv;
        y[HEAD]  = head_dam_;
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
      int Hygov4<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XP] = true;
        tag_[G]  = true;
        tag_[XR] = true;
        tag_[Q]  = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Hygov4<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Hygov4<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Hygov4<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Hygov4<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Hygov4<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT xp    = y[XP];
        const ScalarT g     = y[G];
        const ScalarT xr    = y[XR];
        const ScalarT q     = y[Q];
        const ScalarT pgv   = y[PGV];
        const ScalarT head  = y[HEAD];
        const ScalarT pmech = y[PMECH];

        const ScalarT xp_dot = yp[XP];
        const ScalarT g_dot  = yp[G];
        const ScalarT xr_dot = yp[XR];
        const ScalarT q_dot  = yp[Q];

        const ScalarT omega = w[OMEGA];
        const ScalarT pref  = this->toComponentBase(w[PREF]);
        const ScalarT paux  = this->toComponentBase(w[PAUX]);

        const ScalarT wdb = Math::deadband1(freq_system_base_ * omega, -db1_, db1_) / freq_system_base_;
        const ScalarT err = pref + paux - wdb - Rperm_ * g - Rtemp_ * (g - xr);

        f[XP]    = -xp_dot + (err - xp) / Tp_;
        f[G]     = -g_dot + Math::antiwindup(g, Math::clamp(xp / Tg_, Uc_, Uo_), Pmin_, Pmax_);
        f[XR]    = -xr_dot + (g - xr) / Tr_;
        f[Q]     = -q_dot + (head_dam_ - head) / Tw_;
        f[PGV]   = -pgv + gatePower(g);
        f[HEAD]  = -q * q + head * pgv * pgv;
        f[PMECH] = -this->toComponentBase(pmech) + At_ * head * (q - Qnl_) - Dturb_ * omega * g;

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Evaluate the gate-to-power curve
       *
       * Sums one smooth linear segment per pair of curve points. The identity curve continues past its last point.
       *
       * @param[in] gate Gate position.
       * @return Turbine power at nominal head on component base.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Hygov4<scalar_type, index_type>::gatePower(ScalarT gate) const
      {
        return Pgv0_
               + Math::linseg(gate, Gv0_, Gv1_, Pgv1_ - Pgv0_)
               + Math::linseg(gate, Gv1_, Gv2_, Pgv2_ - Pgv1_)
               + Math::linseg(gate, Gv2_, Gv3_, Pgv3_ - Pgv2_)
               + Math::linseg(gate, Gv3_, Gv4_, Pgv4_ - Pgv3_)
               + Math::linseg(gate, Gv4_, Gv5_, Pgv5_ - Pgv4_)
               + (ONE<RealT> - curve_on_) * Math::ramp(gate - Gv5_);
      }

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. The operating point supplies the required values.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Hygov4<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Hygov4");
        const Model::ParameterReader    reader(data, "Hygov4");

        pmech_ = initial_values.requireReal(InitialValue::pmech);
        speed_ = initial_values.readReal(InitialValue::speed).value_or(speed_);
        pref_  = initial_values.readReal(InitialValue::pref).value_or(pref_);
        paux_  = initial_values.readReal(InitialValue::paux).value_or(paux_);

        // A missing rating leaves the zero component base that verify() rejects
        if (const auto rating = reader.readReal(Params::Trate))
        {
          this->setComponentBase(*rating * static_cast<RealT>(1.0e6));
        }
        Tg_     = reader.readNonNegative(Params::Tg).value_or(Tg_);
        Tp_     = reader.readNonNegative(Params::Tp).value_or(Tp_);
        Uo_     = reader.readReal(Params::Uo).value_or(Uo_);
        Uc_     = reader.readReal(Params::Uc).value_or(Uc_);
        Pmax_   = reader.readReal(Params::Pmax).value_or(Pmax_);
        Pmin_   = reader.readReal(Params::Pmin).value_or(Pmin_);
        Rperm_  = reader.readReal(Params::Rperm).value_or(Rperm_);
        Rtemp_  = reader.readReal(Params::Rtemp).value_or(Rtemp_);
        Tr_     = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Tw_     = reader.readNonNegative(Params::Tw).value_or(Tw_);
        At_     = reader.readReal(Params::At).value_or(At_);
        Dturb_  = reader.readReal(Params::Dturb).value_or(Dturb_);
        Hdam_   = reader.readReal(Params::Hdam).value_or(Hdam_);
        Qnl_    = reader.readReal(Params::Qnl).value_or(Qnl_);
        db1_    = reader.readNonNegative(Params::db1).value_or(db1_);
        Eps_    = reader.readReal(Params::Eps).value_or(Eps_);
        db2_    = reader.readReal(Params::db2).value_or(db2_);
        Gv0_    = reader.readReal(Params::Gv0).value_or(Gv0_);
        Pgv0_   = reader.readReal(Params::Pgv0).value_or(Pgv0_);
        Gv1_    = reader.readReal(Params::Gv1).value_or(Gv1_);
        Pgv1_   = reader.readReal(Params::Pgv1).value_or(Pgv1_);
        Gv2_    = reader.readReal(Params::Gv2).value_or(Gv2_);
        Pgv2_   = reader.readReal(Params::Pgv2).value_or(Pgv2_);
        Gv3_    = reader.readReal(Params::Gv3).value_or(Gv3_);
        Pgv3_   = reader.readReal(Params::Pgv3).value_or(Pgv3_);
        Gv4_    = reader.readReal(Params::Gv4).value_or(Gv4_);
        Pgv4_   = reader.readReal(Params::Pgv4).value_or(Pgv4_);
        Gv5_    = reader.readReal(Params::Gv5).value_or(Gv5_);
        Pgv5_   = reader.readReal(Params::Pgv5).value_or(Pgv5_);
        Hdam1_  = reader.readReal(Params::Hdam1).value_or(Hdam1_);
        Bgv0_   = reader.readReal(Params::Bgv0).value_or(Bgv0_);
        Bgv1_   = reader.readReal(Params::Bgv1).value_or(Bgv1_);
        Bgv2_   = reader.readReal(Params::Bgv2).value_or(Bgv2_);
        Bgv3_   = reader.readReal(Params::Bgv3).value_or(Bgv3_);
        Bgv4_   = reader.readReal(Params::Bgv4).value_or(Bgv4_);
        Bgv5_   = reader.readReal(Params::Bgv5).value_or(Bgv5_);
        Bmax_   = reader.readReal(Params::Bmax).value_or(Bmax_);
        Tblade_ = reader.readReal(Params::Tblade).value_or(Tblade_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Hygov4<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[PMECH]; });
        monitor_->set(Variable::gate, [this]
                      { return y_.getData()[G]; });
        monitor_->set(Variable::flow, [this]
                      { return y_.getData()[Q]; });
        monitor_->set(Variable::head, [this]
                      { return y_.getData()[HEAD]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Hygov4<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<HYGOV4_MANIFEST>({&Tg_, &Tp_, &Tr_, &Tw_});

        head_dam_ = Hdam_;
        if (Hdam1_ > ZERO<RealT>)
        {
          head_dam_ = Hdam1_;
        }
        if (Gv0_ != ZERO<RealT> || Pgv0_ != ZERO<RealT> || Gv1_ != ZERO<RealT> || Pgv1_ != ZERO<RealT> || Gv2_ != ZERO<RealT> || Pgv2_ != ZERO<RealT> || Gv3_ != ZERO<RealT> || Pgv3_ != ZERO<RealT> || Gv4_ != ZERO<RealT> || Pgv4_ != ZERO<RealT> || Gv5_ != ZERO<RealT> || Pgv5_ != ZERO<RealT>)
        {
          curve_on_ = ONE<RealT>;
        }
        else
        {
          Gv1_  = static_cast<RealT>(0.2);
          Pgv1_ = static_cast<RealT>(0.2);
          Gv2_  = static_cast<RealT>(0.4);
          Pgv2_ = static_cast<RealT>(0.4);
          Gv3_  = static_cast<RealT>(0.6);
          Pgv3_ = static_cast<RealT>(0.6);
          Gv4_  = static_cast<RealT>(0.8);
          Pgv4_ = static_cast<RealT>(0.8);
          Gv5_  = static_cast<RealT>(1.0);
          Pgv5_ = static_cast<RealT>(1.0);
        }
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
