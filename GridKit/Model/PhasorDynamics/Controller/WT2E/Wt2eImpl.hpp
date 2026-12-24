/**
 * @file Wt2eImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the WT2E rotor-resistance control model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WT2E/Wt2e.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WT2E/Wt2eData.hpp>
#include <GridKit/Model/PhasorDynamics/ModelMath.hpp>
#include <GridKit/Model/PhasorDynamics/TimeConstants.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Construct a WT2E rotor-resistance control from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Wt2e<scalar_type, index_type>::Wt2e(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Wt2eInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Wt2eExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Wt2eCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Wt2e<scalar_type, index_type>::~Wt2e() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Wt2e<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Wt2eSignalOutputs::rext>())
        {
          port.link(&y[REXT], &indices[REXT]);
        }
        return 0;
      }

      /**
       * @brief Validate the WT2E configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Wt2e<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Wt2e");

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Rmin_ < Rmax_, "Rmin must be less than Rmax");
        checks.check(Power_Ref_1_ <= Power_Ref_2_ && Power_Ref_2_ <= Power_Ref_3_ && Power_Ref_3_ <= Power_Ref_4_ && Power_Ref_4_ <= Power_Ref_5_, "Power_Ref_1 to Power_Ref_5 must not decrease");
        checks.check(Slip_1_ < Slip_2_ && Slip_2_ < Slip_3_ && Slip_3_ < Slip_4_ && Slip_4_ < Slip_5_, "Slip_1 to Slip_5 must be increasing");
        checks.check(ports_.out.template get<Wt2eSignalOutputs::rext>().connected(), "rext output signal must be assigned");
        checks.check(ports_.in.template get<Wt2eSignalInputs::speed>().connected(), "speed input signal must be assigned");
        checks.check(ports_.in.template get<Wt2eSignalInputs::pelec>().connected(), "pelec input signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Wt2e<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Wt2e: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();

        const ScalarT rext{rext_};
        const ScalarT omega{speed_};
        const ScalarT pelec{this->toComponentBase(pelec_)};

        const ScalarT sf     = Kw_ * omega;
        const ScalarT pf     = Kp_ * pelec;
        const ScalarT pcurve = powerSlip(sf);
        const ScalarT err    = pf - pcurve;

        y[XR]   = restingIntegral(static_cast<RealT>((rext - Rmin_) / dR_), ZERO<RealT>, ONE<RealT>) - Kpp_ / dR_ * err;
        y[SF]   = sf;
        y[PF]   = pf;
        y[ERR]  = err;
        y[REXT] = rext_;

        w[OMEGA] = ScalarT{speed_};
        w[PELEC] = ScalarT{pelec_};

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
      int Wt2e<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XR] = true;
        tag_[SF] = true;
        tag_[PF] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Wt2e<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Wt2e<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Wt2e<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Wt2e<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Wt2e<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT xr   = y[XR];
        const ScalarT sf   = y[SF];
        const ScalarT pf   = y[PF];
        const ScalarT err  = y[ERR];
        const ScalarT rext = y[REXT];

        const ScalarT xr_dot = yp[XR];
        const ScalarT sf_dot = yp[SF];
        const ScalarT pf_dot = yp[PF];

        const ScalarT omega = w[OMEGA];
        const ScalarT pelec = this->toComponentBase(w[PELEC]);

        const ScalarT pcurve = powerSlip(sf);

        f[XR]   = -xr_dot + Math::antiwindup(xr, Kip_ / dR_ * err, ZERO<RealT>, ONE<RealT>);
        f[SF]   = -sf_dot + (Kw_ * omega - sf) / Tw_;
        f[PF]   = -pf_dot + (Kp_ * pelec - pf) / Tp_;
        f[ERR]  = -err + pf - pcurve;
        f[REXT] = -rext + Rmin_ + dR_ * Math::clamp(xr + Kpp_ / dR_ * err, ZERO<RealT>, ONE<RealT>);

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Power reference of the power-slip curve
       *
       * @param[in] slip Generator speed deviation.
       * @return Power reference on component base.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Wt2e<scalar_type, index_type>::powerSlip(ScalarT slip) const
      {
        return Power_Ref_1_
               + Math::linseg((slip - Slip_1_) / (Slip_2_ - Slip_1_), ZERO<RealT>, ONE<RealT>, Power_Ref_2_ - Power_Ref_1_)
               + Math::linseg((slip - Slip_2_) / (Slip_3_ - Slip_2_), ZERO<RealT>, ONE<RealT>, Power_Ref_3_ - Power_Ref_2_)
               + Math::linseg((slip - Slip_3_) / (Slip_4_ - Slip_3_), ZERO<RealT>, ONE<RealT>, Power_Ref_4_ - Power_Ref_3_)
               + Math::linseg((slip - Slip_4_) / (Slip_5_ - Slip_4_), ZERO<RealT>, ONE<RealT>, Power_Ref_5_ - Power_Ref_4_);
      }

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. The operating point supplies the required values.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Wt2e<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Wt2e");
        const Model::ParameterReader    reader(data, "Wt2e");

        rext_  = initial_values.requireReal(InitialValue::rext);
        speed_ = initial_values.readReal(InitialValue::speed).value_or(speed_);
        pelec_ = initial_values.readReal(InitialValue::pelec).value_or(pelec_);

        mva_         = reader.readReal(Params::mva).value_or(mva_);
        Tw_          = reader.readNonNegative(Params::Tw).value_or(Tw_);
        Kw_          = reader.readReal(Params::Kw).value_or(Kw_);
        Tp_          = reader.readNonNegative(Params::Tp).value_or(Tp_);
        Kp_          = reader.readReal(Params::Kp).value_or(Kp_);
        Kpp_         = reader.readNonNegative(Params::Kpp).value_or(Kpp_);
        Kip_         = reader.readNonNegative(Params::Kip).value_or(Kip_);
        Rmax_        = reader.readReal(Params::Rmax).value_or(Rmax_);
        Rmin_        = reader.readNonNegative(Params::Rmin).value_or(Rmin_);
        Slip_1_      = reader.readReal(Params::Slip_1).value_or(Slip_1_);
        Slip_2_      = reader.readReal(Params::Slip_2).value_or(Slip_2_);
        Slip_3_      = reader.readReal(Params::Slip_3).value_or(Slip_3_);
        Slip_4_      = reader.readReal(Params::Slip_4).value_or(Slip_4_);
        Slip_5_      = reader.readReal(Params::Slip_5).value_or(Slip_5_);
        Power_Ref_1_ = reader.readReal(Params::Power_Ref_1).value_or(Power_Ref_1_);
        Power_Ref_2_ = reader.readReal(Params::Power_Ref_2).value_or(Power_Ref_2_);
        Power_Ref_3_ = reader.readReal(Params::Power_Ref_3).value_or(Power_Ref_3_);
        Power_Ref_4_ = reader.readReal(Params::Power_Ref_4).value_or(Power_Ref_4_);
        Power_Ref_5_ = reader.readReal(Params::Power_Ref_5).value_or(Power_Ref_5_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Wt2e<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::rext, [this]
                      { return y_.getData()[REXT]; });
        monitor_->set(Variable::error, [this]
                      { return y_.getData()[ERR]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Wt2e<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<WT2E_MANIFEST>({&Tw_, &Tp_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        dR_ = Rmax_ - Rmin_;
      }
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
