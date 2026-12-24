/**
 * @file Oel1bImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the OEL1B limiter model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/OEL1B/Oel1b.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/OEL1B/Oel1bData.hpp>
#include <GridKit/Model/PhasorDynamics/ModelMath.hpp>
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
       * @brief Construct a OEL1B limiter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Oel1b<scalar_type, index_type>::Oel1b(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Oel1bInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Oel1bExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Oel1bCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Oel1b<scalar_type, index_type>::~Oel1b() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Oel1b<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Oel1bSignalOutputs::voel>())
        {
          port.link(&y[VOEL], &indices[VOEL]);
        }
        return 0;
      }

      /**
       * @brief Validate the OEL1B configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Oel1b<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Oel1b");

        checks.check(ITFpu_ > static_cast<RealT>(1.001), "ITFpu must be greater than 1");
        checks.check(IFDmax_ > ITFpu_, "IFDmax must be greater than ITFpu");
        checks.check(IFDlim_ > ZERO<RealT> && IFDlim_ < IFDmax_, "IFDlim must be positive and less than IFDmax");
        checks.check(HYST_ == ZERO<RealT>, "HYST must be 0");
        checks.check(KCD_ > ZERO<RealT> && Kramp_ > ZERO<RealT> && IFDrated_ > ZERO<RealT>, "KCD, Kramp, and IFDrated must be positive");
        checks.check(ports_.out.template get<Oel1bSignalOutputs::voel>().connected(), "voel output signal must be assigned");
        checks.check(ports_.in.template get<Oel1bSignalInputs::ifd>().connected(), "ifd input signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Oel1b<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Oel1b: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();

        const ScalarT ifd{ifd_};

        const ScalarT ipu = ifd / IFDrated_;

        // Distance beyond a limit at which the sharp limiter is closed to rounding
        const ScalarT closed{static_cast<RealT>(0.01)};

        y[IPU]  = ipu;
        y[XT]   = -closed;
        y[RT]   = Math::above(ipu, ITFpu_) - KCD_ * Math::ramp(ITFpu_ - ipu);
        y[VOEL] = voel_;

        w[IFD] = ScalarT{ifd_};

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
      int Oel1b<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[IPU] = true;
        tag_[XT]  = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Oel1b<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Oel1b<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Oel1b<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Oel1b<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Oel1b<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT ipu  = y[IPU];
        const ScalarT xt   = y[XT];
        const ScalarT rt   = y[RT];
        const ScalarT voel = y[VOEL];

        const ScalarT ipu_dot = yp[IPU];
        const ScalarT xt_dot  = yp[XT];

        const ScalarT ifd = w[IFD];

        const ScalarT ilim   = std::sqrt(ONE<RealT> + A_ / Math::max(xt, Tlow_));
        const ScalarT vinst  = Math::max(IFDmax_ + KL_ * (IFDmax_ - ipu), IFDmax_);
        const ScalarT vtimed = Math::max(ilim + KL_ * (ilim - ipu), IFDlim_);

        f[IPU]  = -ipu_dot + (ifd / IFDrated_ - ipu) / Tm_;
        f[XT]   = -xt_dot + sharpAntiwindup<ScalarT>(xt, rt, ZERO<RealT>, Ttop_);
        f[RT]   = -rt + Math::above(ipu, ITFpu_) - KCD_ * Math::ramp(ITFpu_ - ipu);
        f[VOEL] = -voel + Math::min(IFDrated_ * Math::min(vinst, vtimed), Vopen_);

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
      void Oel1b<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Oel1b");
        const Model::ParameterReader    reader(data, "Oel1b");

        voel_ = initial_values.requireReal(InitialValue::voel);
        ifd_  = initial_values.readReal(InitialValue::ifd).value_or(ifd_);

        ITFpu_    = reader.readReal(Params::ITFpu).value_or(ITFpu_);
        IFDmax_   = reader.readReal(Params::IFDmax).value_or(IFDmax_);
        IFDlim_   = reader.readReal(Params::IFDlim).value_or(IFDlim_);
        HYST_     = reader.readNonNegative(Params::HYST).value_or(HYST_);
        KCD_      = reader.readReal(Params::KCD).value_or(KCD_);
        Kramp_    = reader.readReal(Params::Kramp).value_or(Kramp_);
        IFDrated_ = reader.readReal(Params::IFDrated).value_or(IFDrated_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Oel1b<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::voel, [this]
                      { return y_.getData()[VOEL]; });
        monitor_->set(Variable::ipu, [this]
                      { return y_.getData()[IPU]; });
        monitor_->set(Variable::timer, [this]
                      { return y_.getData()[XT]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Oel1b<scalar_type, index_type>::setDerivedParameters()
      {
        A_     = static_cast<RealT>(33.75);
        Tlow_  = static_cast<RealT>(0.1);
        Ttop_  = A_ / (ITFpu_ * ITFpu_ - ONE<RealT>);
        KL_    = static_cast<RealT>(10.0) * Kramp_;
        Tm_    = static_cast<RealT>(1.0e-3);
        Vopen_ = static_cast<RealT>(100.0);
      }
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
