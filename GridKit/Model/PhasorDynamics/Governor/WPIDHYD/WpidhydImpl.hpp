/**
 * @file WpidhydImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the WPIDHYD governor model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WPIDHYD/Wpidhyd.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WPIDHYD/WpidhydData.hpp>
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
       * @brief Construct a WPIDHYD governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Wpidhyd<scalar_type, index_type>::Wpidhyd(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<WpidhydInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<WpidhydExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<WpidhydCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Wpidhyd<scalar_type, index_type>::~Wpidhyd() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Wpidhyd<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y         = y_.getData();
        auto* y_indices = y_indices_.getData();

        if (auto port = ports_.out.template get<WpidhydSignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &y_indices[PMECH]);
        }
        return 0;
      }

      /**
       * @brief Validate the WPIDHYD configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Wpidhyd<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Wpidhyd");

        checks.check(va_component_base_ > ZERO<RealT>, "Trate must be positive");
        checks.check(Reg_ != ZERO<RealT>, "Reg must be nonzero");
        checks.check(Velmin_ < ZERO<RealT> && Velmax_ > ZERO<RealT>, "Velmin must be negative and Velmax positive");
        checks.check(Gmin_ < Gmax_ && Gmax_ <= ONE<RealT>, "Gmin must be less than Gmax and Gmax at most one");
        checks.check(Pmin_ < Pmax_, "Pmin must be less than Pmax");
        checks.check(G0_ < G1_ && G1_ < G2_ && G2_ < ONE<RealT>, "G0, G1, and G2 must be strictly increasing and below one");
        checks.check(ZERO<RealT> <= P1_ && P1_ <= P2_ && P2_ <= P3_, "P1, P2, and P3 must be non-negative and non-decreasing");
        checks.check(dbL_ <= ZERO<RealT> && dbH_ >= ZERO<RealT>, "dbL must not be positive and dbH not negative");
        checks.check(ports_.in.template get<WpidhydSignalInputs::pelec>().connected(), "pelec signal is required");
        checks.check(ports_.out.template get<WpidhydSignalOutputs::pmech>().connected(), "pmech output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Wpidhyd<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Wpidhyd: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();

        w[OMEGA] = ScalarT{speed_};
        w[PELEC] = ScalarT{pelec_};
        w[PREF]  = ScalarT{pref_};
        w[PAUX]  = ScalarT{paux_};
        w_.setDataUpdated();

        const ScalarT g{gate_};
        const ScalarT xreg{Reg_ * this->toComponentBase(pelec_ - pref_ + paux_)};

        y[XT]    = gatePower(g);
        y[XREG]  = xreg;
        y[X1]    = xreg - speedError(ScalarT{speed_});
        y[XI]    = ZERO<RealT>;
        y[X2]    = ZERO<RealT>;
        y[V]     = ZERO<RealT>;
        y[G]     = g;
        y[PMECH] = pmech_;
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
      int Wpidhyd<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XT]   = true;
        tag_[XREG] = true;
        tag_[X1]   = true;
        tag_[XI]   = true;
        tag_[X2]   = true;
        tag_[V]    = true;
        tag_[G]    = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Wpidhyd<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Wpidhyd<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Wpidhyd<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Wpidhyd<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Wpidhyd<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT xt    = y[XT];
        const ScalarT xreg  = y[XREG];
        const ScalarT x1    = y[X1];
        const ScalarT xi    = y[XI];
        const ScalarT x2    = y[X2];
        const ScalarT v     = y[V];
        const ScalarT g     = y[G];
        const ScalarT pmech = y[PMECH];

        const ScalarT xt_dot   = yp[XT];
        const ScalarT xreg_dot = yp[XREG];
        const ScalarT x1_dot   = yp[X1];
        const ScalarT xi_dot   = yp[XI];
        const ScalarT x2_dot   = yp[X2];
        const ScalarT v_dot    = yp[V];
        const ScalarT g_dot    = yp[G];

        const ScalarT omega = w[OMEGA];
        const ScalarT pelec = this->toComponentBase(w[PELEC]);
        const ScalarT pref  = this->toComponentBase(w[PREF]);
        const ScalarT paux  = this->toComponentBase(w[PAUX]);

        const ScalarT wdb = speedError(omega);
        const ScalarT err = xreg - wdb;
        const ScalarT pgv = gatePower(g);

        f[XT]    = -xt_dot + TWO<RealT> * (pgv - xt) / Tw_;
        f[XREG]  = -xreg_dot + Reg_ / Treg_ * (pelec - pref) + (Reg_ * paux - xreg) / Treg_;
        f[X1]    = -x1_dot + (err - x1) / Ta_;
        f[XI]    = -xi_dot + Ki_ * x1;
        f[X2]    = -x2_dot + (Kp_ * x1 + Kd_ / Ta_ * (err - x1) + xi - x2) / Ta_;
        f[V]     = -v_dot + (x2 - v) / Tb_;
        f[G]     = -g_dot + Math::antiwindup(g, Math::clamp(v, Velmin_, Velmax_), Gmin_, Gmax_);
        f[PMECH] = -this->toComponentBase(pmech) + Math::clamp(Math::leadlag(pgv, xt, -Tw_, HALF<RealT> * Tw_), Pmin_, Pmax_) - D_ * wdb;

        return 0;
      }

      //
      //  Private methods
      //

      /// Speed deviation after the deadband
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Wpidhyd<scalar_type, index_type>::speedError(ScalarT omega) const
      {
        return Math::deadband2(freq_system_base_ * omega, freq_system_base_ * dbL_, freq_system_base_ * dbH_) / freq_system_base_;
      }

      /// Steady turbine power of a gate position on component base
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Wpidhyd<scalar_type, index_type>::gatePower(ScalarT gate) const
      {
        return Math::linseg(gate, G0_, G1_, P1_)
               + Math::linseg(gate, G1_, G2_, P2_ - P1_)
               + Math::linseg(gate, G2_, ONE<RealT>, P3_ - P2_);
      }

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. The operating point supplies the required values.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Wpidhyd<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Wpidhyd");
        const Model::ParameterReader    reader(data, "Wpidhyd");

        pmech_ = initial_values.requireReal(InitialValue::pmech);
        speed_ = initial_values.readReal(InitialValue::speed).value_or(speed_);
        pelec_ = initial_values.readReal(InitialValue::pelec).value_or(pelec_);
        paux_  = initial_values.readReal(InitialValue::paux).value_or(paux_);
        pref_  = initial_values.readReal(InitialValue::pref).value_or(pref_);
        gate_  = initial_values.requireReal(InitialValue::gate);

        // A missing rating leaves the zero component base that verify() rejects
        if (const auto rating = reader.readReal(Params::Trate))
        {
          this->setComponentBase(*rating * static_cast<RealT>(1.0e6));
        }
        Treg_   = reader.readNonNegative(Params::Treg).value_or(Treg_);
        Reg_    = reader.readReal(Params::Reg).value_or(Reg_);
        Kp_     = reader.readReal(Params::Kp).value_or(Kp_);
        Ki_     = reader.readReal(Params::Ki).value_or(Ki_);
        Kd_     = reader.readNonNegative(Params::Kd).value_or(Kd_);
        Ta_     = reader.readNonNegative(Params::Ta).value_or(Ta_);
        Tb_     = reader.readNonNegative(Params::Tb).value_or(Tb_);
        Velmax_ = reader.readReal(Params::Velmax).value_or(Velmax_);
        Velmin_ = reader.readReal(Params::Velmin).value_or(Velmin_);
        Gmax_   = reader.readReal(Params::Gmax).value_or(Gmax_);
        Gmin_   = reader.readReal(Params::Gmin).value_or(Gmin_);
        Tw_     = reader.readNonNegative(Params::Tw).value_or(Tw_);
        Pmax_   = reader.readReal(Params::Pmax).value_or(Pmax_);
        Pmin_   = reader.readReal(Params::Pmin).value_or(Pmin_);
        D_      = reader.readReal(Params::D).value_or(D_);
        G0_     = reader.readReal(Params::G0).value_or(G0_);
        G1_     = reader.readReal(Params::G1).value_or(G1_);
        P1_     = reader.readReal(Params::P1).value_or(P1_);
        G2_     = reader.readReal(Params::G2).value_or(G2_);
        P2_     = reader.readReal(Params::P2).value_or(P2_);
        P3_     = reader.readReal(Params::P3).value_or(P3_);
        dbH_    = reader.readReal(Params::dbH).value_or(dbH_);
        dbL_    = reader.readReal(Params::dbL).value_or(dbL_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Wpidhyd<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[PMECH]; });
        monitor_->set(Variable::gate, [this]
                      { return y_.getData()[G]; });
        monitor_->set(Variable::velocity, [this]
                      { return y_.getData()[V]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Wpidhyd<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<WPIDHYD_MANIFEST>({&Treg_, &Ta_, &Tb_, &Tw_});
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
