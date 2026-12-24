/**
 * @file GastgeImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the GASTGE governor model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/GASTGE/Gastge.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/GASTGE/GastgeData.hpp>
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
       * @brief Construct a GASTGE governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Gastge<scalar_type, index_type>::Gastge(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<GastgeInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<GastgeExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<GastgeCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Gastge<scalar_type, index_type>::~Gastge() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Gastge<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<GastgeSignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &indices[PMECH]);
        }
        return 0;
      }

      /**
       * @brief Validate the GASTGE configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Gastge<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Gastge");

        checks.check(va_component_base_ > ZERO<RealT>, "MWCap must be positive");
        checks.check(R_ > ZERO<RealT>, "R must be positive");
        checks.check(Ka_ > ZERO<RealT>, "Ka must be positive");
        checks.check(B_ > ZERO<RealT>, "B must be positive");
        checks.check(Rmax_ > ZERO<RealT> && Ltrat_ > ZERO<RealT>, "Rmax and Ltrat must be positive");
        checks.check(Vmin_ < Vmax_, "Vmin must be less than Vmax");
        checks.check(Gv1_ < Gv2_ && Gv2_ < Gv3_ && Gv3_ < Gv4_ && Gv4_ < Gv5_ && Gv5_ < Gv6_, "Gv points must be strictly increasing");
        checks.check(Pgv1_ <= Pgv2_ && Pgv2_ <= Pgv3_ && Pgv3_ <= Pgv4_ && Pgv4_ <= Pgv5_ && Pgv5_ <= Pgv6_, "Pgv points must be nondecreasing");
        checks.check(curve_on_ == ZERO<RealT> || Pgv1_ < Pgv6_, "Pgv6 must exceed Pgv1");
        checks.check(Err_ == ZERO<RealT>, "deadband hysteresis Err is not supported");
        checks.check(db2pu_ == ZERO<RealT>, "backlash db2pu is not supported");
        checks.check(ports_.out.template get<GastgeSignalOutputs::pmech>().connected(), "pmech output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Gastge<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Gastge: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();

        const ScalarT omega{speed_};
        const ScalarT pref{this->toComponentBase(pref_)};
        const ScalarT paux{this->toComponentBase(paux_)};

        const ScalarT wdb  = Math::deadband1(freq_system_base_ * omega, -freq_system_base_ * db1pu_, freq_system_base_ * db1pu_) / freq_system_base_;
        const ScalarT ep   = pref + paux - wdb / R_;
        const ScalarT vgov = Ka_ * ep;
        const ScalarT valve{std::clamp(static_cast<RealT>(std::min(static_cast<RealT>(vgov), Fidle_ + Lmax_)), Vmin_, Vmax_)};
        const ScalarT xt = valve - Fidle_;

        y[XLL]   = ep;
        y[VALVE] = valve;
        y[XT]    = xt;
        y[TEX]   = xt;
        y[VAVG]  = valve;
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
      int Gastge<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XLL]   = true;
        tag_[VALVE] = true;
        tag_[XT]    = true;
        tag_[TEX]   = true;
        tag_[VAVG]  = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Gastge<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Gastge<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Gastge<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Gastge<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Gastge<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT xll   = y[XLL];
        const ScalarT valve = y[VALVE];
        const ScalarT xt    = y[XT];
        const ScalarT tex   = y[TEX];
        const ScalarT vavg  = y[VAVG];
        const ScalarT pmech = y[PMECH];

        const ScalarT xll_dot   = yp[XLL];
        const ScalarT valve_dot = yp[VALVE];
        const ScalarT xt_dot    = yp[XT];
        const ScalarT tex_dot   = yp[TEX];
        const ScalarT vavg_dot  = yp[VAVG];

        const ScalarT omega = w[OMEGA];
        const ScalarT pref  = this->toComponentBase(w[PREF]);
        const ScalarT paux  = this->toComponentBase(w[PAUX]);

        const ScalarT wdb   = Math::deadband1(freq_system_base_ * omega, -freq_system_base_ * db1pu_, freq_system_base_ * db1pu_) / freq_system_base_;
        const ScalarT ep    = pref + paux - wdb / R_;
        const ScalarT vgov  = Ka_ * Math::leadlag(ep, xll, T4_, T5_);
        const ScalarT vtemp = Fidle_ + Lmax_ - Kt_ * (tex - Lmax_);
        const ScalarT rlim  = Rmax_ + (Ltrat_ - Rmax_) * Math::above(valve - vavg, Linc_);
        const ScalarT pturb = Math::leadlag(valve - Fidle_, xt, A_ * T2_, B_ * T2_);

        f[XLL]   = -xll_dot + (ep - xll) / T5_;
        f[VALVE] = -valve_dot + Math::antiwindup(valve, Math::min((Math::min(vgov, vtemp) - valve) / T1_, rlim), Vmin_, Vmax_);
        f[XT]    = -xt_dot + (valve - Fidle_ - xt) / (B_ * T2_);
        f[TEX]   = -tex_dot + (pturb - tex) / T3_;
        f[VAVG]  = -vavg_dot + (valve - vavg) / Tltr_;
        f[PMECH] = -this->toComponentBase(pmech) + gatePower(pturb) - Dturb_ * omega;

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
       * @param[in] gate Fuel flow above idle.
       * @return Turbine power.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Gastge<scalar_type, index_type>::gatePower(ScalarT gate) const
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
      void Gastge<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Gastge");
        const Model::ParameterReader    reader(data, "Gastge");

        pmech_ = initial_values.requireReal(InitialValue::pmech);
        speed_ = initial_values.readReal(InitialValue::speed).value_or(speed_);
        pref_  = initial_values.readReal(InitialValue::pref).value_or(pref_);
        paux_  = initial_values.readReal(InitialValue::paux).value_or(paux_);

        // A missing rating leaves the zero component base that verify() rejects
        if (const auto rating = reader.readReal(Params::MWCap))
        {
          this->setComponentBase(*rating * static_cast<RealT>(1.0e6));
        }
        R_     = reader.readReal(Params::R).value_or(R_);
        T1_    = reader.readNonNegative(Params::T1).value_or(T1_);
        T2_    = reader.readNonNegative(Params::T2).value_or(T2_);
        T3_    = reader.readNonNegative(Params::T3).value_or(T3_);
        Lmax_  = reader.readReal(Params::Lmax).value_or(Lmax_);
        Kt_    = reader.readNonNegative(Params::Kt).value_or(Kt_);
        Vmax_  = reader.readReal(Params::Vmax).value_or(Vmax_);
        Vmin_  = reader.readReal(Params::Vmin).value_or(Vmin_);
        Dturb_ = reader.readReal(Params::Dturb).value_or(Dturb_);
        Fidle_ = reader.readReal(Params::Fidle).value_or(Fidle_);
        Rmax_  = reader.readReal(Params::Rmax).value_or(Rmax_);
        Linc_  = reader.readNonNegative(Params::Linc).value_or(Linc_);
        Tltr_  = reader.readNonNegative(Params::Tltr).value_or(Tltr_);
        Ltrat_ = reader.readReal(Params::Ltrat).value_or(Ltrat_);
        A_     = reader.readReal(Params::A).value_or(A_);
        B_     = reader.readReal(Params::B).value_or(B_);
        db1pu_ = reader.readNonNegative(Params::db1pu).value_or(db1pu_);
        Err_   = reader.readReal(Params::Err).value_or(Err_);
        db2pu_ = reader.readReal(Params::db2pu).value_or(db2pu_);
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
        Ka_    = reader.readReal(Params::Ka).value_or(Ka_);
        T4_    = reader.readNonNegative(Params::T4).value_or(T4_);
        T5_    = reader.readNonNegative(Params::T5).value_or(T5_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Gastge<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[PMECH]; });
        monitor_->set(Variable::valve, [this]
                      { return y_.getData()[VALVE]; });
        monitor_->set(Variable::temperature, [this]
                      { return y_.getData()[TEX]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Gastge<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<GASTGE_MANIFEST>({&T1_, &T2_, &T3_, &Tltr_, &T5_});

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
