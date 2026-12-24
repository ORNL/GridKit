/**
 * @file Ieeeg1pidImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the IEEEG1PID governor model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/IEEEG1PID/Ieeeg1pid.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/IEEEG1PID/Ieeeg1pidData.hpp>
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
       * @brief Construct a IEEEG1PID governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Ieeeg1pid<scalar_type, index_type>::Ieeeg1pid(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Ieeeg1pidInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Ieeeg1pidExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Ieeeg1pidCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Ieeeg1pid<scalar_type, index_type>::~Ieeeg1pid() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Ieeeg1pid<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Ieeeg1pidSignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &indices[PMECH]);
        }
        if (auto port = ports_.out.template get<Ieeeg1pidSignalOutputs::pmechlp>())
        {
          port.link(&y[PMECHLP], &indices[PMECHLP]);
        }
        return 0;
      }

      /**
       * @brief Validate the IEEEG1PID configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Ieeeg1pid<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Ieeeg1pid");

        checks.check(va_component_base_ > ZERO<RealT>, "Trate must be positive");
        checks.check(Kp_ > ZERO<RealT> || Ki_ > ZERO<RealT>, "Kp or Ki must be positive");
        checks.check(Uc_ < ZERO<RealT> && ZERO<RealT> < Uo_, "Uc must be negative and Uo positive");
        checks.check(Pmin_ <= Pmax_, "Pmin must not exceed Pmax");
        checks.check(Pthrot_ > ZERO<RealT>, "Pthrot must be positive");
        checks.check(khp_ > ZERO<RealT>, "K1 + K3 + K5 + K7 must be positive");
        checks.check(klp_ > ZERO<RealT> || !ports_.out.template get<Ieeeg1pidSignalOutputs::pmechlp>().connected(), "K2 + K4 + K6 + K8 must be positive when pmechlp is assigned");
        checks.check(dbL_ <= ZERO<RealT> && ZERO<RealT> <= dbH_, "dbL must not be positive and dbH must not be negative");
        checks.check(ports_.out.template get<Ieeeg1pidSignalOutputs::pmech>().connected(), "pmech output signal must be assigned");
        checks.check(ports_.in.template get<Ieeeg1pidSignalInputs::pelec>().connected(), "pelec input signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Ieeeg1pid<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Ieeeg1pid: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();

        const ScalarT pmech{pmech_};
        const ScalarT pmechlp{pmechlp_};
        const ScalarT omega{speed_};
        const ScalarT pelec{this->toComponentBase(pelec_)};
        const ScalarT peleclp{this->toComponentBase(peleclp_)};
        const ScalarT pref{this->toComponentBase(pref_)};
        const ScalarT paux{this->toComponentBase(paux_)};

        const ScalarT wdb = Math::deadband2(kw_ * omega, kw_ * dbL_, kw_ * dbH_) / kw_;
        const ScalarT xdr = Droop_ * (pelec + peleclp);
        const ScalarT err = pref + paux - xdr - wdb;
        const ScalarT php = this->toComponentBase(pmech) + losshp_;
        const ScalarT plp = this->toComponentBase(pmechlp) + losslp_;
        const ScalarT p5  = php + plp;

        khinit_ = static_cast<RealT>(php / (khp_ * p5));
        klinit_ = ZERO<RealT>;
        if (klp_ > ZERO<RealT>)
        {
          klinit_ = static_cast<RealT>(plp / (klp_ * p5));
        }

        const ScalarT pv = p5 / Pthrot_;

        ScalarT xi = pv;
        if (Ki_ == ZERO<RealT>)
        {
          xi = ZERO<RealT>;
        }

        y[XDR]     = xdr;
        y[XI]      = xi;
        y[XD]      = err;
        y[PV]      = pv;
        y[P5]      = p5;
        y[P6]      = p5;
        y[P7]      = p5;
        y[P8]      = p5;
        y[PMECH]   = pmech_;
        y[PMECHLP] = pmechlp_;

        w[OMEGA]   = ScalarT{speed_};
        w[PELEC]   = ScalarT{pelec_};
        w[PELECLP] = ScalarT{peleclp_};
        w[PREF]    = ScalarT{pref_};
        w[PAUX]    = ScalarT{paux_};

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
      int Ieeeg1pid<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XDR] = true;
        tag_[XI]  = true;
        tag_[XD]  = true;
        tag_[PV]  = true;
        tag_[P5]  = true;
        tag_[P6]  = true;
        tag_[P7]  = true;
        tag_[P8]  = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Ieeeg1pid<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Ieeeg1pid<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Ieeeg1pid<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Ieeeg1pid<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Ieeeg1pid<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT xdr     = y[XDR];
        const ScalarT xi      = y[XI];
        const ScalarT xd      = y[XD];
        const ScalarT pv      = y[PV];
        const ScalarT p5      = y[P5];
        const ScalarT p6      = y[P6];
        const ScalarT p7      = y[P7];
        const ScalarT p8      = y[P8];
        const ScalarT pmech   = y[PMECH];
        const ScalarT pmechlp = y[PMECHLP];

        const ScalarT xdr_dot = yp[XDR];
        const ScalarT xi_dot  = yp[XI];
        const ScalarT xd_dot  = yp[XD];
        const ScalarT pv_dot  = yp[PV];
        const ScalarT p5_dot  = yp[P5];
        const ScalarT p6_dot  = yp[P6];
        const ScalarT p7_dot  = yp[P7];
        const ScalarT p8_dot  = yp[P8];

        const ScalarT omega   = w[OMEGA];
        const ScalarT pelec   = this->toComponentBase(w[PELEC]);
        const ScalarT peleclp = this->toComponentBase(w[PELECLP]);
        const ScalarT pref    = this->toComponentBase(w[PREF]);
        const ScalarT paux    = this->toComponentBase(w[PAUX]);

        const ScalarT wdb = Math::deadband2(kw_ * omega, kw_ * dbL_, kw_ * dbH_) / kw_;
        const ScalarT err = pref + paux - xdr - wdb;
        const ScalarT ucv = Kp_ * err + xi + Kd_ / Td_ * (err - xd);

        f[XDR]     = -xdr_dot + (Droop_ * (pelec + peleclp) - xdr) / Tdc_;
        f[XI]      = -xi_dot + limitIntegral(xi, Ki_ * err, pv);
        f[XD]      = -xd_dot + (err - xd) / Td_;
        f[PV]      = -pv_dot + Math::antiwindup(pv, Math::clamp((ucv - pv) / Tcv_, Uc_, Uo_), Pmin_, Pmax_);
        f[P5]      = -p5_dot + (Pthrot_ * pv - p5) / Tb_;
        f[P6]      = -p6_dot + (p5 - p6) / Trh_;
        f[P7]      = -p7_dot + (p6 - p7) / Tco_;
        f[P8]      = -p8_dot + (p7 - p8) / Trhd_;
        f[PMECH]   = -this->toComponentBase(pmech) + khinit_ * (K1_ * p5 + K3_ * p6 + K5_ * p7 + K7_ * p8) - losshp_;
        f[PMECHLP] = -this->toComponentBase(pmechlp) + klinit_ * (K2_ * p5 + K4_ * p6 + K6_ * p7 + K8_ * p8) - losslp_;

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Limit the controller integrator while the valve is at its limit
       *
       * @param[in] x Integrator state.
       * @param[in] f Unconstrained derivative of @p x.
       * @param[in] valve Valve opening.
       * @return Limited derivative.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Ieeeg1pid<scalar_type, index_type>::limitIntegral(ScalarT x, ScalarT f, ScalarT valve) const
      {
        const ScalarT high   = Math::above(x, Pmax_ + Dlim_) * Math::above(valve, Pmax_);
        const ScalarT low    = Math::below(x, Pmin_ - Dlim_) * Math::below(valve, Pmin_);
        const ScalarT rising = Math::sigmoid(f);
        return (ONE<RealT> - high * rising - low * (ONE<RealT> - rising)) * f;
      }

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. The operating point supplies the required values.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Ieeeg1pid<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Ieeeg1pid");
        const Model::ParameterReader    reader(data, "Ieeeg1pid");

        pmech_   = initial_values.requireReal(InitialValue::pmech);
        pmechlp_ = initial_values.requireReal(InitialValue::pmechlp);
        speed_   = initial_values.readReal(InitialValue::speed).value_or(speed_);
        pelec_   = initial_values.readReal(InitialValue::pelec).value_or(pelec_);
        peleclp_ = initial_values.readReal(InitialValue::peleclp).value_or(peleclp_);
        pref_    = initial_values.readReal(InitialValue::pref).value_or(pref_);
        paux_    = initial_values.readReal(InitialValue::paux).value_or(paux_);

        Droop_   = reader.readNonNegative(Params::Droop).value_or(Droop_);
        Tdc_     = reader.readNonNegative(Params::Tdc).value_or(Tdc_);
        Kp_      = reader.readNonNegative(Params::Kp).value_or(Kp_);
        Ki_      = reader.readNonNegative(Params::Ki).value_or(Ki_);
        Kd_      = reader.readNonNegative(Params::Kd).value_or(Kd_);
        Td_      = reader.readNonNegative(Params::Td).value_or(Td_);
        Tcv_     = reader.readNonNegative(Params::Tcv).value_or(Tcv_);
        Uo_      = reader.readReal(Params::Uo).value_or(Uo_);
        Uc_      = reader.readReal(Params::Uc).value_or(Uc_);
        Pmax_    = reader.readReal(Params::Pmax).value_or(Pmax_);
        Pmin_    = reader.readReal(Params::Pmin).value_or(Pmin_);
        Pthrot_  = reader.readReal(Params::Pthrot).value_or(Pthrot_);
        Tb_      = reader.readNonNegative(Params::Tb).value_or(Tb_);
        K1_      = reader.readReal(Params::K1).value_or(K1_);
        K2_      = reader.readReal(Params::K2).value_or(K2_);
        Trh_     = reader.readNonNegative(Params::Trh).value_or(Trh_);
        K3_      = reader.readReal(Params::K3).value_or(K3_);
        K4_      = reader.readReal(Params::K4).value_or(K4_);
        Tco_     = reader.readNonNegative(Params::Tco).value_or(Tco_);
        K5_      = reader.readReal(Params::K5).value_or(K5_);
        K6_      = reader.readReal(Params::K6).value_or(K6_);
        Trhd_    = reader.readNonNegative(Params::Trhd).value_or(Trhd_);
        K7_      = reader.readReal(Params::K7).value_or(K7_);
        K8_      = reader.readReal(Params::K8).value_or(K8_);
        Plosshp_ = reader.readNonNegative(Params::Plosshp).value_or(Plosshp_);
        Plosslp_ = reader.readNonNegative(Params::Plosslp).value_or(Plosslp_);
        MBaseH_  = reader.readNonNegative(Params::MBaseH).value_or(MBaseH_);
        MBaseL_  = reader.readNonNegative(Params::MBaseL).value_or(MBaseL_);
        Dlim_    = reader.readNonNegative(Params::Dlim).value_or(Dlim_);
        dbH_     = reader.readReal(Params::dbH).value_or(dbH_);
        dbL_     = reader.readReal(Params::dbL).value_or(dbL_);
        // A missing rating leaves the zero component base that verify() rejects
        if (const auto rating = reader.readReal(Params::Trate))
        {
          this->setComponentBase(*rating * static_cast<RealT>(1.0e6));
        }

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Ieeeg1pid<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[PMECH]; });
        monitor_->set(Variable::pmechlp, [this]
                      { return y_.getData()[PMECHLP]; });
        monitor_->set(Variable::valve, [this]
                      { return y_.getData()[PV]; });
        monitor_->set(Variable::integral, [this]
                      { return y_.getData()[XI]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Ieeeg1pid<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<IEEEG1PID_MANIFEST>({&Tdc_, &Td_, &Tcv_, &Tb_, &Trh_, &Tco_, &Trhd_});

        kw_     = std::max(Kp_, ONE<RealT>);
        khp_    = K1_ + K3_ + K5_ + K7_;
        klp_    = K2_ + K4_ + K6_ + K8_;
        losshp_ = Plosshp_ * MBaseH_ * static_cast<RealT>(1.0e6) / va_component_base_;
        losslp_ = Plosslp_ * MBaseL_ * static_cast<RealT>(1.0e6) / va_component_base_;
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
