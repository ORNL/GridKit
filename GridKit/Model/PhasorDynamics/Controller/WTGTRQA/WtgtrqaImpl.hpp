/**
 * @file WtgtrqaImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the WTGTRQA torque-control model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WTGTRQA/Wtgtrqa.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WTGTRQA/WtgtrqaData.hpp>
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
       * @brief Construct a WTGTRQA torque-control from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Wtgtrqa<scalar_type, index_type>::Wtgtrqa(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<WtgtrqaInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<WtgtrqaExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<WtgtrqaCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Wtgtrqa<scalar_type, index_type>::~Wtgtrqa() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Wtgtrqa<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<WtgtrqaSignalOutputs::pref>())
        {
          port.link(&y[PREF], &indices[PREF]);
        }
        if (auto port = ports_.out.template get<WtgtrqaSignalOutputs::wref>())
        {
          port.link(&y[WREF], &indices[WREF]);
        }
        return 0;
      }

      /**
       * @brief Validate the WTGTRQA configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Wtgtrqa<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Wtgtrqa");

        checks.check(va_component_base_ > ZERO<RealT>, "MVABase must be positive");
        checks.check(Flag_ == 0 || Flag_ == 1, "Flag must be 0 or 1");
        checks.check(Temin_ < Temax_, "Temin must be less than Temax");
        checks.check(P1_ < P2_ && P2_ < P3_ && P3_ < P4_, "P1 to P4 must be increasing");
        checks.check(ports_.out.template get<WtgtrqaSignalOutputs::pref>().connected(), "pref output signal must be assigned");
        checks.check(ports_.in.template get<WtgtrqaSignalInputs::pelec>().connected(), "pelec input signal must be assigned");
        checks.check(ports_.in.template get<WtgtrqaSignalInputs::speedg>().connected(), "speedg input signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Wtgtrqa<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Wtgtrqa: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();

        const ScalarT pref{pref_};
        const ScalarT wref{wref_};
        const ScalarT pelec{this->toComponentBase(pelec_)};
        const ScalarT omegag{speedg_};
        const ScalarT pref0{this->toComponentBase(pref0_)};

        const ScalarT err = power_on_ * (pref0 - pelec) / omegag + (ONE<RealT> - power_on_) * (omegag - wref);
        const ScalarT te  = this->toComponentBase(pref) / omegag;

        y[WREF] = wref_;
        y[PF]   = pelec;
        y[XT]   = restingIntegral(static_cast<RealT>(te), Temin_, Temax_) - Kpp_ * err;
        y[ERR]  = err;
        y[TE]   = te;
        y[PREF] = pref_;

        w[PELEC]  = ScalarT{pelec_};
        w[OMEGAG] = ScalarT{speedg_};
        w[PREF0]  = ScalarT{pref0_};
        w[SDIP]   = ScalarT{sdip_};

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
      int Wtgtrqa<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[WREF] = true;
        tag_[PF]   = true;
        tag_[XT]   = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Wtgtrqa<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Wtgtrqa<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Wtgtrqa<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Wtgtrqa<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Wtgtrqa<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT wref = y[WREF];
        const ScalarT pf   = y[PF];
        const ScalarT xt   = y[XT];
        const ScalarT err  = y[ERR];
        const ScalarT te   = y[TE];
        const ScalarT pref = y[PREF];

        const ScalarT wref_dot = yp[WREF];
        const ScalarT pf_dot   = yp[PF];
        const ScalarT xt_dot   = yp[XT];

        const ScalarT pelec  = this->toComponentBase(w[PELEC]);
        const ScalarT omegag = w[OMEGAG];
        const ScalarT pref0  = this->toComponentBase(w[PREF0]);
        const ScalarT sdip   = w[SDIP];

        const ScalarT wcurve = speedCurve(pf);

        f[WREF] = -wref_dot + (wcurve - wref) / Twref_;
        f[PF]   = -pf_dot + (pelec - pf) / Tp_;
        f[XT]   = -xt_dot + sdip * Math::antiwindup(xt, Kip_ * err, Temin_, Temax_);
        f[ERR]  = -err + power_on_ * (pref0 - pf) / omegag + (ONE<RealT> - power_on_) * (omegag - wref);
        f[TE]   = -te + Math::clamp(xt + Kpp_ * err, Temin_, Temax_);
        f[PREF] = -this->toComponentBase(pref) + te * omegag;

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Speed reference of the power lookup table
       *
       * @param[in] power Electrical power on component base.
       * @return Absolute per-unit speed reference.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Wtgtrqa<scalar_type, index_type>::speedCurve(ScalarT power) const
      {
        return Speed1_ + Math::linseg(power, P1_, P2_, Speed2_ - Speed1_)
               + Math::linseg(power, P2_, P3_, Speed3_ - Speed2_)
               + Math::linseg(power, P3_, P4_, Speed4_ - Speed3_);
      }

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. The operating point supplies the required values.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Wtgtrqa<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Wtgtrqa");
        const Model::ParameterReader    reader(data, "Wtgtrqa");

        pref_   = initial_values.requireReal(InitialValue::pref);
        wref_   = initial_values.requireReal(InitialValue::wref);
        pelec_  = initial_values.readReal(InitialValue::pelec).value_or(pelec_);
        speedg_ = initial_values.readReal(InitialValue::speedg).value_or(speedg_);
        pref0_  = initial_values.readReal(InitialValue::pref0).value_or(pref0_);
        sdip_   = initial_values.readReal(InitialValue::sdip).value_or(sdip_);

        Flag_    = reader.readInteger(Params::Flag).value_or(Flag_);
        Kip_     = reader.readNonNegative(Params::Kip).value_or(Kip_);
        Kpp_     = reader.readNonNegative(Params::Kpp).value_or(Kpp_);
        Tp_      = reader.readNonNegative(Params::Tp).value_or(Tp_);
        Twref_   = reader.readNonNegative(Params::Twref).value_or(Twref_);
        Temax_   = reader.readReal(Params::Temax).value_or(Temax_);
        Temin_   = reader.readReal(Params::Temin).value_or(Temin_);
        P1_      = reader.readReal(Params::P1).value_or(P1_);
        Speed1_  = reader.readReal(Params::Speed1).value_or(Speed1_);
        P2_      = reader.readReal(Params::P2).value_or(P2_);
        Speed2_  = reader.readReal(Params::Speed2).value_or(Speed2_);
        P3_      = reader.readReal(Params::P3).value_or(P3_);
        Speed3_  = reader.readReal(Params::Speed3).value_or(Speed3_);
        P4_      = reader.readReal(Params::P4).value_or(P4_);
        Speed4_  = reader.readReal(Params::Speed4).value_or(Speed4_);
        MVABase_ = reader.readReal(Params::MVABase).value_or(MVABase_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Wtgtrqa<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pref, [this]
                      { return y_.getData()[PREF]; });
        monitor_->set(Variable::wref, [this]
                      { return y_.getData()[WREF]; });
        monitor_->set(Variable::te, [this]
                      { return y_.getData()[TE]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Wtgtrqa<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<WTGTRQA_MANIFEST>({&Tp_, &Twref_});

        this->setComponentBase(MVABase_ * static_cast<RealT>(1.0e6));

        if (Flag_ == 1)
        {
          power_on_ = ONE<RealT>;
        }
      }
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
