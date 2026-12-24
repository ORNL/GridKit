/**
 * @file Oel1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the OEL1 limiter model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/OEL1/Oel1.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/OEL1/Oel1Data.hpp>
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
       * @brief Construct a OEL1 limiter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Oel1<scalar_type, index_type>::Oel1(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Oel1InternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Oel1ExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Oel1CouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Oel1<scalar_type, index_type>::~Oel1() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Oel1<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Oel1SignalOutputs::voel>())
        {
          port.link(&y[VOEL], &indices[VOEL]);
        }
        if (auto port = ports_.out.template get<Oel1SignalOutputs::vhard>())
        {
          port.link(&y[VHARD], &indices[VHARD]);
        }
        return 0;
      }

      /**
       * @brief Validate the OEL1 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Oel1<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Oel1");

        checks.check(Vfdflag_ == static_cast<IdxT>(0) || Vfdflag_ == static_cast<IdxT>(1), "Vfdflag must be 0 or 1");
        checks.check(Tpickup_ != ZERO<RealT>, "Tpickup must be nonzero");
        checks.check(Ifcont_ > ZERO<RealT> && Ifcont_ <= Ifdset_, "Ifcont must be positive and at most Ifdset");
        checks.check(Vfdflag_ == static_cast<IdxT>(0) || ports_.in.template get<Oel1SignalInputs::efd>().connected(), "efd signal is required when Vfdflag is 1");
        checks.check(ports_.out.template get<Oel1SignalOutputs::voel>().connected(), "voel output signal must be assigned");
        checks.check(ports_.in.template get<Oel1SignalInputs::ifd>().connected(), "ifd input signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Oel1<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Oel1: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();

        y[XT]    = ZERO<RealT>;
        y[VOEL]  = voel_;
        y[VHARD] = vhard_;

        w[IFD] = ScalarT{ifd_};
        w[EFD] = ScalarT{efd_};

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
      int Oel1<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XT]    = true;
        tag_[VOEL]  = true;
        tag_[VHARD] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Oel1<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Oel1<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Oel1<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Oel1<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Oel1<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT xt    = y[XT];
        const ScalarT voel  = y[VOEL];
        const ScalarT vhard = y[VHARD];

        const ScalarT xt_dot    = yp[XT];
        const ScalarT voel_dot  = yp[VOEL];
        const ScalarT vhard_dot = yp[VHARD];

        const ScalarT ifd = w[IFD];
        const ScalarT efd = w[EFD];

        const ScalarT uf      = (ONE<RealT> - efd_in_) * ifd + efd_in_ * efd;
        const ScalarT up      = GI_ * Math::ramp(uf - Ifdset_) + GD_ * Math::above(uf, Ifdset_);
        const ScalarT us      = static_cast<RealT>(15.0) * (uf - Ireset_);
        const ScalarT over    = Math::sigmoid(us);
        const ScalarT xs      = static_cast<RealT>(15.0) * (xt - ONE<RealT>);
        const ScalarT expired = act_on_ * Math::sigmoid(xs);
        const ScalarT sh      = act_on_ * Math::above(ifd, Ifdmax_);
        const ScalarT sc      = cont_on_ * expired;

        f[XT]    = -xt_dot + sharpAntiwindup<ScalarT>(xt, up - (ONE<RealT> - over) * xt / Treset_, -ONE<RealT>, static_cast<RealT>(1.05));
        f[VOEL]  = -voel_dot + expired * (GF_ * (RunBack_ - voel) - GR_ * over);
        f[VHARD] = -vhard_dot + (Vopen_ + sc * (Ifcont_ - Vopen_) + (ONE<RealT> - sc) * sh * (Ihard_ - Vopen_) - vhard) / Thard_;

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
      void Oel1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Oel1");
        const Model::ParameterReader    reader(data, "Oel1");

        voel_  = initial_values.requireReal(InitialValue::voel);
        vhard_ = initial_values.requireReal(InitialValue::vhard);
        ifd_   = initial_values.readReal(InitialValue::ifd).value_or(ifd_);
        efd_   = initial_values.readReal(InitialValue::efd).value_or(efd_);

        Vfdflag_ = reader.readInteger(Params::Vfdflag).value_or(Vfdflag_);
        Ifdset_  = reader.readReal(Params::Ifdset).value_or(Ifdset_);
        Ifdmax_  = reader.readReal(Params::Ifdmax).value_or(Ifdmax_);
        Tpickup_ = reader.readReal(Params::Tpickup).value_or(Tpickup_);
        RunBack_ = reader.readReal(Params::RunBack).value_or(RunBack_);
        Ifcont_  = reader.readReal(Params::Ifcont).value_or(Ifcont_);
        Alarm_   = reader.readInteger(Params::Alarm).value_or(Alarm_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Oel1<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::voel, [this]
                      { return y_.getData()[VOEL]; });
        monitor_->set(Variable::vhard, [this]
                      { return y_.getData()[VHARD]; });
        monitor_->set(Variable::timer, [this]
                      { return y_.getData()[XT]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Oel1<scalar_type, index_type>::setDerivedParameters()
      {
        if (Vfdflag_ == static_cast<IdxT>(1))
        {
          efd_in_ = ONE<RealT>;
        }
        if (Alarm_ == static_cast<IdxT>(0))
        {
          act_on_ = ONE<RealT>;
        }
        if (Tpickup_ > ZERO<RealT>)
        {
          GI_ = ONE<RealT> / Tpickup_;
        }
        if (Tpickup_ < ZERO<RealT>)
        {
          GD_ = -ONE<RealT> / Tpickup_;
        }
        Treset_ = static_cast<RealT>(0.01);
        if (RunBack_ > ZERO<RealT>)
        {
          GR_ = ONE<RealT> / RunBack_;
        }
        if (RunBack_ < ZERO<RealT>)
        {
          GF_ = ONE<RealT> / Treset_;
        }
        if (RunBack_ == ZERO<RealT>)
        {
          cont_on_ = ONE<RealT>;
        }
        Ireset_ = Ifcont_ * (ONE<RealT> - static_cast<RealT>(0.01) * cont_on_);
        Ihard_  = Ifdmax_;
        if (Ifdmax_ <= ZERO<RealT>)
        {
          Ihard_ = Ifcont_;
        }
        Vopen_ = static_cast<RealT>(100.0);
        Thard_ = static_cast<RealT>(1.0e-3);
      }
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
