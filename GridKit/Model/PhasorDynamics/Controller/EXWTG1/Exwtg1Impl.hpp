/**
 * @file Exwtg1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the EXWTG1 rotor-resistance control model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/EXWTG1/Exwtg1.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/EXWTG1/Exwtg1Data.hpp>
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
       * @brief Construct a EXWTG1 rotor-resistance control from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Exwtg1<scalar_type, index_type>::Exwtg1(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Exwtg1InternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Exwtg1ExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Exwtg1CouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Exwtg1<scalar_type, index_type>::~Exwtg1() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Exwtg1<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Exwtg1SignalOutputs::rext>())
        {
          port.link(&y[REXT], &indices[REXT]);
        }
        return 0;
      }

      /**
       * @brief Validate the EXWTG1 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Exwtg1<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Exwtg1");

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Rmin_ < Rmax_, "Rmin must be less than Rmax");
        checks.check(ports_.out.template get<Exwtg1SignalOutputs::rext>().connected(), "rext output signal must be assigned");
        checks.check(ports_.in.template get<Exwtg1SignalInputs::speed>().connected(), "speed input signal must be assigned");
        checks.check(ports_.in.template get<Exwtg1SignalInputs::pelec>().connected(), "pelec input signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Exwtg1<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Exwtg1: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();

        const ScalarT omega{speed_};
        const ScalarT pelec{this->toComponentBase(pelec_)};
        const ScalarT wref{wref_};
        const ScalarT rref{rref_};

        // Distance beyond a limit at which the smooth limiter is closed to rounding
        const ScalarT closed{static_cast<RealT>(36.0) / Math::MU<RealT>};

        const ScalarT ew = wref - omega;
        const ScalarT u  = rref + Kw_ * ew;

        y[XR]   = std::clamp(static_cast<RealT>((u - Rmin_) / dR_), static_cast<RealT>(-closed), static_cast<RealT>(ONE<RealT> + closed));
        y[XW]   = ew;
        y[XD]   = pelec;
        y[REXT] = rext_;

        w[OMEGA] = ScalarT{speed_};
        w[PELEC] = ScalarT{pelec_};
        w[WREF]  = ScalarT{wref_};
        w[RREF]  = ScalarT{rref_};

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
      int Exwtg1<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XR] = true;
        tag_[XW] = true;
        tag_[XD] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Exwtg1<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Exwtg1<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Exwtg1<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Exwtg1<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Exwtg1<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT xr   = y[XR];
        const ScalarT xw   = y[XW];
        const ScalarT xd   = y[XD];
        const ScalarT rext = y[REXT];

        const ScalarT xr_dot = yp[XR];
        const ScalarT xw_dot = yp[XW];
        const ScalarT xd_dot = yp[XD];

        const ScalarT omega = w[OMEGA];
        const ScalarT pelec = this->toComponentBase(w[PELEC]);
        const ScalarT wref  = w[WREF];
        const ScalarT rref  = w[RREF];

        const ScalarT ew = wref - omega;
        const ScalarT u  = rref + Kw_ * Math::leadlag(ew, xw, Tw1_, Tw2_) + Kdp_ / Tdp_ * (pelec - xd);

        f[XR]   = -xr_dot + Math::antiwindup(xr, ((u - Rmin_) / dR_ - xr) / Ta_, ZERO<RealT>, ONE<RealT>);
        f[XW]   = -xw_dot + (ew - xw) / Tw2_;
        f[XD]   = -xd_dot + (pelec - xd) / Tdp_;
        f[REXT] = -rext + Rmin_ + dR_ * Math::clamp(xr, ZERO<RealT>, ONE<RealT>);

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
      void Exwtg1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Exwtg1");
        const Model::ParameterReader    reader(data, "Exwtg1");

        rext_  = initial_values.requireReal(InitialValue::rext);
        speed_ = initial_values.readReal(InitialValue::speed).value_or(speed_);
        pelec_ = initial_values.readReal(InitialValue::pelec).value_or(pelec_);
        wref_  = initial_values.readReal(InitialValue::wref).value_or(wref_);
        rref_  = initial_values.readReal(InitialValue::rref).value_or(rref_);

        mva_  = reader.readReal(Params::mva).value_or(mva_);
        Ta_   = reader.readNonNegative(Params::Ta).value_or(Ta_);
        Kdp_  = reader.readNonNegative(Params::Kdp).value_or(Kdp_);
        Tdp_  = reader.readNonNegative(Params::Tdp).value_or(Tdp_);
        Kw_   = reader.readReal(Params::Kw).value_or(Kw_);
        Tw1_  = reader.readNonNegative(Params::Tw1).value_or(Tw1_);
        Tw2_  = reader.readNonNegative(Params::Tw2).value_or(Tw2_);
        Rmax_ = reader.readReal(Params::Rmax).value_or(Rmax_);
        Rmin_ = reader.readNonNegative(Params::Rmin).value_or(Rmin_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Exwtg1<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::rext, [this]
                      { return y_.getData()[REXT]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Exwtg1<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<EXWTG1_MANIFEST>({&Ta_, &Tdp_, &Tw2_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        dR_ = Rmax_ - Rmin_;
      }
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
