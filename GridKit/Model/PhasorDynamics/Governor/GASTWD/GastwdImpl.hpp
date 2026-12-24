/**
 * @file GastwdImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the GASTWD governor model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/GASTWD/Gastwd.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/GASTWD/GastwdData.hpp>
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
       * @brief Construct a GASTWD governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Gastwd<scalar_type, index_type>::Gastwd(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<GastwdInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<GastwdExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<GastwdCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Gastwd<scalar_type, index_type>::~Gastwd() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Gastwd<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<GastwdSignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &indices[PMECH]);
        }
        return 0;
      }

      /**
       * @brief Validate the GASTWD configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Gastwd<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Gastwd");

        checks.check(va_component_base_ > ZERO<RealT>, "Trate must be positive");
        checks.check(Kp_ > ZERO<RealT> || Ki_ > ZERO<RealT>, "Kp or Ki must be positive");
        checks.check(Kdroop_ == ZERO<RealT> || ports_.in.template get<GastwdSignalInputs::pelec>().connected(), "pelec signal is required when Kdroop is nonzero");
        checks.check(T_ == ZERO<RealT> && Ecr_ == ZERO<RealT> && Etd_ == ZERO<RealT>, "transport delays T, Ecr and Etd are not supported");
        checks.check(MinLimit_ < MaxLimit_, "MinLimit must be less than MaxLimit");
        checks.check(K3_ > ZERO<RealT> && A_ > ZERO<RealT> && Bf2_ > ZERO<RealT>, "K3, A and Bf2 must be positive");
        checks.check(C_ + Kf_ > ZERO<RealT>, "C or Kf must be positive");
        checks.check(TauT_ > ZERO<RealT> && T5_ > ZERO<RealT>, "TauT and T5 must be positive");
        checks.check(dbL_ <= ZERO<RealT> && ZERO<RealT> <= dbH_, "dbL must be nonpositive and dbH nonnegative");
        checks.check(ports_.out.template get<GastwdSignalOutputs::pmech>().connected(), "pmech output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Gastwd<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Gastwd: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();

        const ScalarT pmech{pmech_};
        const ScalarT omega{speed_};
        const ScalarT pelec{this->toComponentBase(pelec_)};
        const ScalarT wref{wref_};

        const ScalarT wdb = Math::deadband2(freq_system_base_ * omega, freq_system_base_ * dbL_, freq_system_base_ * dbH_) / freq_system_base_;
        const ScalarT xe  = Kdroop_ * pelec;
        const ScalarT err = wref - wdb - xe;
        const ScalarT wf2 = (this->toComponentBase(pmech) / (ONE<RealT> + wdb) - Af2_ + Cf2_ * wdb) / Bf2_;
        const ScalarT f1  = Tr_ - Af1_ * (ONE<RealT> - wf2) - Bf1_ * wdb;
        const ScalarT vce = ((C_ / A_ + Kf_) * wf2 - K6_) / (K3_ * (ONE<RealT> + wdb));

        y[XE]    = xe;
        y[XV]    = wf2;
        y[WF]    = wf2;
        y[XRS]   = f1;
        y[TEX]   = K4_ * f1 + K5_ * f1;
        y[XTC]   = vce;
        y[WF2]   = wf2;
        y[XI]    = vce - Kp_ * err;
        y[XD]    = err;
        y[VCE]   = vce;
        y[PMECH] = pmech_;

        w[OMEGA] = ScalarT{speed_};
        w[PELEC] = ScalarT{pelec_};
        w[WREF]  = ScalarT{wref_};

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
      int Gastwd<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XE]  = true;
        tag_[XV]  = true;
        tag_[WF]  = true;
        tag_[XRS] = true;
        tag_[TEX] = true;
        tag_[XTC] = true;
        tag_[WF2] = true;
        tag_[XI]  = true;
        tag_[XD]  = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Gastwd<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Gastwd<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Gastwd<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Gastwd<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Gastwd<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT xe    = y[XE];
        const ScalarT xv    = y[XV];
        const ScalarT wf    = y[WF];
        const ScalarT xrs   = y[XRS];
        const ScalarT tex   = y[TEX];
        const ScalarT xtc   = y[XTC];
        const ScalarT wf2   = y[WF2];
        const ScalarT xi    = y[XI];
        const ScalarT xd    = y[XD];
        const ScalarT vce   = y[VCE];
        const ScalarT pmech = y[PMECH];

        const ScalarT xe_dot  = yp[XE];
        const ScalarT xv_dot  = yp[XV];
        const ScalarT wf_dot  = yp[WF];
        const ScalarT xrs_dot = yp[XRS];
        const ScalarT tex_dot = yp[TEX];
        const ScalarT xtc_dot = yp[XTC];
        const ScalarT wf2_dot = yp[WF2];
        const ScalarT xi_dot  = yp[XI];
        const ScalarT xd_dot  = yp[XD];

        const ScalarT omega = w[OMEGA];
        const ScalarT pelec = this->toComponentBase(w[PELEC]);
        const ScalarT wref  = w[WREF];

        const ScalarT wdb   = Math::deadband2(freq_system_base_ * omega, freq_system_base_ * dbL_, freq_system_base_ * dbH_) / freq_system_base_;
        const ScalarT err   = wref - wdb - xe;
        const ScalarT dg    = Kd_ / TIME_CONSTANT_MINIMUM<RealT> * (err - xd);
        const ScalarT vgov  = Kp_ * err + xi + dg;
        const ScalarT f1    = Tr_ - Af1_ * (ONE<RealT> - wf) - Bf1_ * wdb;
        const ScalarT vtemp = xtc + T5_ / TauT_ * (Tc_ - tex);
        const ScalarT fuel  = K3_ * (ONE<RealT> + wdb) * vce + K6_;

        f[XE]    = -xe_dot + (Kdroop_ * pelec - xe) / Td_;
        f[XV]    = -xv_dot + (A_ * (fuel - Kf_ * wf) - C_ * xv) / B_;
        f[WF]    = -wf_dot + (xv - wf) / TauF_;
        f[XRS]   = -xrs_dot + (f1 - xrs) / T3_;
        f[TEX]   = -tex_dot + (K4_ * f1 + K5_ * xrs - tex) / T4_;
        f[XTC]   = -xtc_dot + (vce - xtc) / T5_;
        f[WF2]   = -wf2_dot + (wf - wf2) / Tcd_;
        f[XI]    = -xi_dot + Math::antiwindup(vgov, Ki_ * err, MinLimit_, MaxLimit_);
        f[XD]    = -xd_dot + (err - xd) / TIME_CONSTANT_MINIMUM<RealT>;
        f[VCE]   = -vce + Math::min(Math::clamp(vgov, MinLimit_, MaxLimit_), vtemp);
        f[PMECH] = -this->toComponentBase(pmech) + (ONE<RealT> + wdb) * (Af2_ + Bf2_ * wf2 - Cf2_ * wdb);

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
      void Gastwd<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Gastwd");
        const Model::ParameterReader    reader(data, "Gastwd");

        pmech_ = initial_values.requireReal(InitialValue::pmech);
        speed_ = initial_values.readReal(InitialValue::speed).value_or(speed_);
        pelec_ = initial_values.readReal(InitialValue::pelec).value_or(pelec_);
        wref_  = initial_values.readReal(InitialValue::wref).value_or(wref_);

        Kdroop_ = reader.readNonNegative(Params::Kdroop).value_or(Kdroop_);
        Kp_     = reader.readNonNegative(Params::Kp).value_or(Kp_);
        Ki_     = reader.readNonNegative(Params::Ki).value_or(Ki_);
        Kd_     = reader.readNonNegative(Params::Kd).value_or(Kd_);
        Etd_    = reader.readReal(Params::Etd).value_or(Etd_);
        Tcd_    = reader.readNonNegative(Params::Tcd).value_or(Tcd_);
        // A missing rating leaves the zero component base that verify() rejects
        if (const auto rating = reader.readReal(Params::Trate))
        {
          this->setComponentBase(*rating * static_cast<RealT>(1.0e6));
        }
        T_        = reader.readReal(Params::T).value_or(T_);
        MaxLimit_ = reader.readReal(Params::MaxLimit).value_or(MaxLimit_);
        MinLimit_ = reader.readReal(Params::MinLimit).value_or(MinLimit_);
        Ecr_      = reader.readReal(Params::Ecr).value_or(Ecr_);
        K3_       = reader.readReal(Params::K3).value_or(K3_);
        A_        = reader.readReal(Params::A).value_or(A_);
        B_        = reader.readNonNegative(Params::B).value_or(B_);
        C_        = reader.readNonNegative(Params::C).value_or(C_);
        TauF_     = reader.readNonNegative(Params::TauF).value_or(TauF_);
        Kf_       = reader.readNonNegative(Params::Kf).value_or(Kf_);
        K5_       = reader.readNonNegative(Params::K5).value_or(K5_);
        K4_       = reader.readNonNegative(Params::K4).value_or(K4_);
        T3_       = reader.readNonNegative(Params::T3).value_or(T3_);
        T4_       = reader.readNonNegative(Params::T4).value_or(T4_);
        TauT_     = reader.readReal(Params::TauT).value_or(TauT_);
        T5_       = reader.readReal(Params::T5).value_or(T5_);
        Af1_      = reader.readReal(Params::Af1).value_or(Af1_);
        Bf1_      = reader.readReal(Params::Bf1).value_or(Bf1_);
        Af2_      = reader.readReal(Params::Af2).value_or(Af2_);
        Bf2_      = reader.readReal(Params::Bf2).value_or(Bf2_);
        Cf2_      = reader.readReal(Params::Cf2).value_or(Cf2_);
        Tr_       = reader.readReal(Params::Tr).value_or(Tr_);
        K6_       = reader.readReal(Params::K6).value_or(K6_);
        Tc_       = reader.readReal(Params::Tc).value_or(Tc_);
        Td_       = reader.readNonNegative(Params::Td).value_or(Td_);
        dbH_      = reader.readReal(Params::dbH).value_or(dbH_);
        dbL_      = reader.readReal(Params::dbL).value_or(dbL_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Gastwd<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[PMECH]; });
        monitor_->set(Variable::fueldemand, [this]
                      { return y_.getData()[VCE]; });
        monitor_->set(Variable::fuel, [this]
                      { return y_.getData()[WF]; });
        monitor_->set(Variable::temperature, [this]
                      { return y_.getData()[TEX]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Gastwd<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<GASTWD_MANIFEST>({&Tcd_, &B_, &TauF_, &T3_, &T4_, &Td_});
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
