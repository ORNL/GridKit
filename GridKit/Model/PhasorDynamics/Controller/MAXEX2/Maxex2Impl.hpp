/**
 * @file Maxex2Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the MAXEX2 limiter model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/MAXEX2/Maxex2.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/MAXEX2/Maxex2Data.hpp>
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
       * @brief Construct a MAXEX2 limiter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Maxex2<scalar_type, index_type>::Maxex2(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Maxex2InternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Maxex2ExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Maxex2CouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Maxex2<scalar_type, index_type>::~Maxex2() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Maxex2<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Maxex2SignalOutputs::voel>())
        {
          port.link(&y[VOEL], &indices[VOEL]);
        }
        return 0;
      }

      /**
       * @brief Validate the MAXEX2 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Maxex2<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Maxex2");

        checks.check(FieldRated_ > ZERO<RealT>, "FieldRated must be positive");
        checks.check(Field1_ < Field2_ && Field2_ < Field3_, "Field1, Field2, and Field3 must increase");
        checks.check(Kmx_ > ZERO<RealT>, "Kmx must be positive");
        checks.check(Vlow_ < ZERO<RealT>, "Vlow must be negative");
        checks.check(EorIField_ || ports_.in.template get<Maxex2SignalInputs::efd>().connected(), "efd signal is required when EorIField is false");
        checks.check(!EorIField_ || ports_.in.template get<Maxex2SignalInputs::ifd>().connected(), "ifd signal is required when EorIField is true");
        checks.check(ports_.out.template get<Maxex2SignalOutputs::voel>().connected(), "voel output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Maxex2<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Maxex2: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();

        const ScalarT efd{efd_};
        const ScalarT ifd{ifd_};

        const ScalarT uf     = ((ONE<RealT> - ifd_on_) * efd + ifd_on_ * ifd) / FieldRated_;
        const ScalarT over   = Math::above(uf, Field1_);
        const ScalarT tallow = Time1_ + Math::linseg(uf, Field1_, Field2_, Time2_ - Time1_) + Math::linseg(uf, Field2_, Field3_, Time3_ - Time2_);

        y[VOEL] = voel_;
        y[XT]   = over * Time1_ / (tallow * (ONE<RealT> - over));

        w[EFD] = ScalarT{efd_};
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
      int Maxex2<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VOEL] = true;
        tag_[XT]   = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Maxex2<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Maxex2<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Maxex2<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Maxex2<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Maxex2<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT voel = y[VOEL];
        const ScalarT xt   = y[XT];

        const ScalarT voel_dot = yp[VOEL];
        const ScalarT xt_dot   = yp[XT];

        const ScalarT efd = w[EFD];
        const ScalarT ifd = w[IFD];

        const ScalarT uf      = ((ONE<RealT> - ifd_on_) * efd + ifd_on_ * ifd) / FieldRated_;
        const ScalarT eu      = FieldDes_ - uf;
        const ScalarT tallow  = Time1_ + Math::linseg(uf, Field1_, Field2_, Time2_ - Time1_) + Math::linseg(uf, Field2_, Field3_, Time3_ - Time2_);
        const ScalarT over    = Math::above(uf, Field1_);
        const ScalarT expired = Math::above(xt, ONE<RealT>);
        const ScalarT z       = -voel / Vlow_;
        const ScalarT active  = Math::below(z, ZERO<RealT>) - Math::above(z, ZERO<RealT>);

        f[VOEL] = -voel_dot + Kmx_ * Math::antiwindup(z, eu * (Math::below(eu, ZERO<RealT>) * expired + Math::above(eu, ZERO<RealT>) * active), -ONE<RealT>, ZERO<RealT>);
        f[XT]   = -xt_dot + Math::antiwindup(xt, over * Time1_ / tallow - (ONE<RealT> - over) * (ONE<RealT> - active) * xt, ZERO<RealT>, ONE<RealT>) / Time1_;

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
      void Maxex2<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Maxex2");
        const Model::ParameterReader    reader(data, "Maxex2");

        voel_ = initial_values.requireReal(InitialValue::voel);
        efd_  = initial_values.readReal(InitialValue::efd).value_or(efd_);
        ifd_  = initial_values.readReal(InitialValue::ifd).value_or(ifd_);

        EorIField_  = reader.readBool(Params::EorIField).value_or(EorIField_);
        FieldRated_ = reader.readReal(Params::FieldRated).value_or(FieldRated_);
        Field1_     = reader.readReal(Params::Field1).value_or(Field1_);
        Time1_      = reader.readNonNegative(Params::Time1).value_or(Time1_);
        Field2_     = reader.readReal(Params::Field2).value_or(Field2_);
        Time2_      = reader.readNonNegative(Params::Time2).value_or(Time2_);
        Field3_     = reader.readReal(Params::Field3).value_or(Field3_);
        Time3_      = reader.readNonNegative(Params::Time3).value_or(Time3_);
        FieldDes_   = reader.readReal(Params::FieldDes).value_or(FieldDes_);
        Kmx_        = reader.readReal(Params::Kmx).value_or(Kmx_);
        Vlow_       = reader.readReal(Params::Vlow).value_or(Vlow_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Maxex2<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::voel, [this]
                      { return y_.getData()[VOEL]; });
        monitor_->set(Variable::timer, [this]
                      { return y_.getData()[XT]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Maxex2<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<MAXEX2_MANIFEST>({&Time1_, &Time2_, &Time3_});

        if (EorIField_)
        {
          ifd_on_ = ONE<RealT>;
        }
      }
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
