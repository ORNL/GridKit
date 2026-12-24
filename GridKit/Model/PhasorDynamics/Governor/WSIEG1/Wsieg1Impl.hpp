/**
 * @file Wsieg1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the WSIEG1 governor model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WSIEG1/Wsieg1.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WSIEG1/Wsieg1Data.hpp>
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
       * @brief Construct a WSIEG1 governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Wsieg1<scalar_type, index_type>::Wsieg1(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Wsieg1InternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Wsieg1ExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Wsieg1CouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Wsieg1<scalar_type, index_type>::~Wsieg1() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Wsieg1<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Wsieg1SignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &indices[PMECH]);
        }
        if (auto port = ports_.out.template get<Wsieg1SignalOutputs::pmechlp>())
        {
          port.link(&y[PMECHLP], &indices[PMECHLP]);
        }
        return 0;
      }

      /**
       * @brief Validate the WSIEG1 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Wsieg1<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Wsieg1");

        checks.check(va_component_base_ > ZERO<RealT>, "Trate must be positive");
        checks.check(Uc_ < ZERO<RealT> && ZERO<RealT> < Uo_, "Uc must be negative and Uo positive");
        checks.check(Pmin_ <= Pmax_, "Pmin must not exceed Pmax");
        checks.check(khp_ > ZERO<RealT>, "K1 + K3 + K5 + K7 must be positive");
        checks.check(Gv1_ < Gv2_ && Gv2_ < Gv3_ && Gv3_ < Gv4_ && Gv4_ < Gv5_, "Gv points must be strictly increasing");
        checks.check(Pgv1_ <= Pgv2_ && Pgv2_ <= Pgv3_ && Pgv3_ <= Pgv4_ && Pgv4_ <= Pgv5_, "Pgv points must be nondecreasing");
        checks.check(curve_on_ == ZERO<RealT> || Pgv1_ < Pgv5_, "Pgv5 must exceed Pgv1");
        checks.check(curve_on_ == ZERO<RealT> || (Gv1_ <= Pmin_ && Pmax_ <= Gv5_), "the gain curve must span Pmin and Pmax");
        checks.check(Err_ == ZERO<RealT>, "deadband hysteresis Err is not supported");
        checks.check(db2pu_ == ZERO<RealT>, "backlash db2pu is not supported");
        checks.check(Iblock_ == static_cast<IdxT>(0) || Iblock_ == static_cast<IdxT>(1) || Iblock_ == static_cast<IdxT>(2) || Iblock_ == static_cast<IdxT>(3), "Iblock must be 0, 1, 2 or 3");
        checks.check(ports_.out.template get<Wsieg1SignalOutputs::pmech>().connected(), "pmech output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Wsieg1<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Wsieg1: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();

        const ScalarT omega{speed_};
        const ScalarT pref{this->toComponentBase(pref_)};
        const ScalarT paux{this->toComponentBase(paux_)};

        const ScalarT wdb   = Math::deadband1(K_ * omega, -K_ * db1pu_, K_ * db1pu_);
        const ScalarT power = pref + paux - wdb;

        pvmax_ = Pmax_;
        if (Pmax_ == ZERO<RealT> && (Iblock_ == static_cast<IdxT>(2) || Iblock_ == static_cast<IdxT>(3)))
        {
          pvmax_ = static_cast<RealT>(std::max(static_cast<RealT>(power), Pmin_));
        }
        pvmin_ = Pmin_;
        if (Pmin_ == ZERO<RealT> && (Iblock_ == static_cast<IdxT>(1) || Iblock_ == static_cast<IdxT>(3)))
        {
          pvmin_ = static_cast<RealT>(std::min(static_cast<RealT>(power), pvmax_));
        }

        const ScalarT pv{std::clamp(static_cast<RealT>(power), pvmin_, pvmax_)};
        const ScalarT p4 = gatePower(pv);

        y[XLL]     = wdb;
        y[PV]      = pv;
        y[P4]      = p4;
        y[P5]      = p4;
        y[P6]      = p4;
        y[P7]      = p4;
        y[PMECH]   = pmech_;
        y[PMECHLP] = pmechlp_;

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
      int Wsieg1<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XLL] = true;
        tag_[PV]  = true;
        tag_[P4]  = true;
        tag_[P5]  = true;
        tag_[P6]  = true;
        tag_[P7]  = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Wsieg1<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Wsieg1<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Wsieg1<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Wsieg1<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Wsieg1<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT xll     = y[XLL];
        const ScalarT pv      = y[PV];
        const ScalarT p4      = y[P4];
        const ScalarT p5      = y[P5];
        const ScalarT p6      = y[P6];
        const ScalarT p7      = y[P7];
        const ScalarT pmech   = y[PMECH];
        const ScalarT pmechlp = y[PMECHLP];

        const ScalarT xll_dot = yp[XLL];
        const ScalarT pv_dot  = yp[PV];
        const ScalarT p4_dot  = yp[P4];
        const ScalarT p5_dot  = yp[P5];
        const ScalarT p6_dot  = yp[P6];
        const ScalarT p7_dot  = yp[P7];

        const ScalarT omega = w[OMEGA];
        const ScalarT pref  = this->toComponentBase(w[PREF]);
        const ScalarT paux  = this->toComponentBase(w[PAUX]);

        const ScalarT wdb = Math::deadband1(K_ * omega, -K_ * db1pu_, K_ * db1pu_);
        const ScalarT cv  = Math::leadlag(wdb, xll, T2_, T1_);

        f[XLL]     = -xll_dot + (wdb - xll) / T1_;
        f[PV]      = -pv_dot + Math::antiwindup(pv, Math::clamp((pref + paux - cv - pv) / T3_, Uc_, Uo_), pvmin_, pvmax_);
        f[P4]      = -p4_dot + (gatePower(pv) - p4) / T4_;
        f[P5]      = -p5_dot + (p4 - p5) / T5_;
        f[P6]      = -p6_dot + (p5 - p6) / T6_;
        f[P7]      = -p7_dot + (p6 - p7) / T7_;
        f[PMECH]   = -this->toComponentBase(pmech) + K1_ * p4 + K3_ * p5 + K5_ * p6 + K7_ * p7;
        f[PMECHLP] = -this->toComponentBase(pmechlp) + K2_ * p4 + K4_ * p5 + K6_ * p6 + K8_ * p7;

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Evaluate the nonlinear gain curve
       *
       * Sum of four linear segments, or the identity when no curve is supplied.
       *
       * @param[in] gate Valve opening.
       * @return Turbine power.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Wsieg1<scalar_type, index_type>::gatePower(ScalarT gate) const
      {
        const ScalarT curve = Pgv1_
                              + Math::linseg(gate, Gv1_, Gv2_, Pgv2_ - Pgv1_)
                              + Math::linseg(gate, Gv2_, Gv3_, Pgv3_ - Pgv2_)
                              + Math::linseg(gate, Gv3_, Gv4_, Pgv4_ - Pgv3_)
                              + Math::linseg(gate, Gv4_, Gv5_, Pgv5_ - Pgv4_);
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
      void Wsieg1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Wsieg1");
        const Model::ParameterReader    reader(data, "Wsieg1");

        pmech_   = initial_values.requireReal(InitialValue::pmech);
        pmechlp_ = initial_values.requireReal(InitialValue::pmechlp);
        speed_   = initial_values.readReal(InitialValue::speed).value_or(speed_);
        pref_    = initial_values.readReal(InitialValue::pref).value_or(pref_);
        paux_    = initial_values.readReal(InitialValue::paux).value_or(paux_);

        // A missing rating leaves the zero component base that verify() rejects
        if (const auto rating = reader.readReal(Params::Trate))
        {
          this->setComponentBase(*rating * static_cast<RealT>(1.0e6));
        }
        K_      = reader.readNonNegative(Params::K).value_or(K_);
        T1_     = reader.readNonNegative(Params::T1).value_or(T1_);
        T2_     = reader.readNonNegative(Params::T2).value_or(T2_);
        T3_     = reader.readNonNegative(Params::T3).value_or(T3_);
        Uo_     = reader.readReal(Params::Uo).value_or(Uo_);
        Uc_     = reader.readReal(Params::Uc).value_or(Uc_);
        Pmax_   = reader.readReal(Params::Pmax).value_or(Pmax_);
        Pmin_   = reader.readReal(Params::Pmin).value_or(Pmin_);
        T4_     = reader.readNonNegative(Params::T4).value_or(T4_);
        K1_     = reader.readReal(Params::K1).value_or(K1_);
        K2_     = reader.readReal(Params::K2).value_or(K2_);
        T5_     = reader.readNonNegative(Params::T5).value_or(T5_);
        K3_     = reader.readReal(Params::K3).value_or(K3_);
        K4_     = reader.readReal(Params::K4).value_or(K4_);
        T6_     = reader.readNonNegative(Params::T6).value_or(T6_);
        K5_     = reader.readReal(Params::K5).value_or(K5_);
        K6_     = reader.readReal(Params::K6).value_or(K6_);
        T7_     = reader.readNonNegative(Params::T7).value_or(T7_);
        K7_     = reader.readReal(Params::K7).value_or(K7_);
        K8_     = reader.readReal(Params::K8).value_or(K8_);
        db1pu_  = reader.readNonNegative(Params::db1pu).value_or(db1pu_);
        Err_    = reader.readReal(Params::Err).value_or(Err_);
        db2pu_  = reader.readReal(Params::db2pu).value_or(db2pu_);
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
        Iblock_ = reader.readInteger(Params::Iblock).value_or(Iblock_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Wsieg1<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[PMECH]; });
        monitor_->set(Variable::pmechlp, [this]
                      { return y_.getData()[PMECHLP]; });
        monitor_->set(Variable::valve, [this]
                      { return y_.getData()[PV]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Wsieg1<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<WSIEG1_MANIFEST>({&T1_, &T3_, &T4_, &T5_, &T6_, &T7_});

        khp_                      = K1_ + K3_ + K5_ + K7_;
        const bool curve_supplied = Gv1_ != ZERO<RealT> || Gv2_ != ZERO<RealT> || Gv3_ != ZERO<RealT> || Gv4_ != ZERO<RealT> || Gv5_ != ZERO<RealT>
                                    || Pgv1_ != ZERO<RealT> || Pgv2_ != ZERO<RealT> || Pgv3_ != ZERO<RealT> || Pgv4_ != ZERO<RealT> || Pgv5_ != ZERO<RealT>;
        if (curve_supplied)
        {
          curve_on_ = ONE<RealT>;
        }
        else
        {
          // Distinct points keep the masked segments finite
          Gv2_ = static_cast<RealT>(0.25);
          Gv3_ = HALF<RealT>;
          Gv4_ = static_cast<RealT>(0.75);
          Gv5_ = ONE<RealT>;
        }
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
