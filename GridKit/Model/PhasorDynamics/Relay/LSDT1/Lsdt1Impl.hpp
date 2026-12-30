/**
 * @file Lsdt1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the LSDT1 relay model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Relay/LSDT1/Lsdt1.hpp>
#include <GridKit/Model/PhasorDynamics/Relay/LSDT1/Lsdt1Data.hpp>
#include <GridKit/Model/PhasorDynamics/TimeConstants.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Relay
    {
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Construct a LSDT1 relay from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Lsdt1<scalar_type, index_type>::Lsdt1(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Lsdt1InternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Lsdt1ExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Lsdt1CouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Lsdt1<scalar_type, index_type>::~Lsdt1() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Lsdt1<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* h         = h_.getData();
        auto* h_indices = h_indices_.getData();

        if (auto port = ports_.out.template get<Lsdt1SignalOutputs::shed>())
        {
          port.link(&h[SHED], &h_indices[SHED]);
        }
        return 0;
      }

      /**
       * @brief Validate the LSDT1 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Lsdt1<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Lsdt1");

        for (size_t k = 0; k < STAGES; ++k)
        {
          checks.check(ZERO<RealT> <= f_[k] && f_[k] < freq_system_base_, "f1 to f3 must be non-negative and less than the system frequency");
          checks.check(frac_[k] >= ZERO<RealT>, "frac1 to frac3 must be non-negative");
        }
        checks.check(std::accumulate(frac_.begin(), frac_.end(), ZERO<RealT>) <= ONE<RealT> + static_cast<RealT>(STAGES) * std::numeric_limits<RealT>::epsilon(), "frac1 to frac3 must not exceed 1 in total");
        checks.check(shed_ == ZERO<RealT>, "initial value shed must be 0");
        checks.check(ports_.in.template get<Lsdt1SignalInputs::freq>().connected(), "freq signal is required");
        checks.check(ports_.out.template get<Lsdt1SignalOutputs::shed>().connected(), "shed output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Lsdt1<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Lsdt1: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();
        auto* h = h_.getData();

        w[FREQ] = ScalarT{freq_};
        w_.setDataUpdated();

        for (size_t k = 0; k < STAGES; ++k)
        {
          pickup_[k] = f_[k] / freq_system_base_;
          gain_[k]   = ONE<RealT> / (pickup_[k] * pickup_[k] - ONE<RealT>);
        }

        y[FFILT] = w[FREQ];
        for (size_t k = 0; k < STAGES; ++k)
        {
          y[X1 + k] = ZERO<RealT>;
          y[S1 + k] = ZERO<RealT>;
        }
        y_.setDataUpdated();
        yp_.setToConst(static_cast<ScalarT>(ZERO<RealT>));

        h[SHED] = ScalarT{shed_};
        h_.setDataUpdated();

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
      int Lsdt1<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), true);
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Lsdt1<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Lsdt1<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Lsdt1<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Lsdt1<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Lsdt1<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT ffilt = y[FFILT];

        const ScalarT ffilt_dot = yp[FFILT];

        const ScalarT freq = w[FREQ];

        f[FFILT] = -ffilt_dot + (freq - ffilt) / Tfilter_;
        evaluateStage(0, y, yp, f);
        evaluateStage(1, y, yp, f);
        evaluateStage(2, y, yp, f);

        return 0;
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Lsdt1<scalar_type, index_type>::evaluateCouplingResidual(const ScalarT* y, ScalarT* h)
      {
        ScalarT shed{ZERO<RealT>};
        for (size_t k = 0; k < STAGES; ++k)
        {
          shed += frac_[k] * y[S1 + k];
        }

        h[SHED] = shed;

        return 0;
      }

      //
      //  Private methods
      //

      /// Rows of the timer and the latch of a stage
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline void Lsdt1<scalar_type, index_type>::evaluateStage(size_t k, const ScalarT* y, const ScalarT* yp, ScalarT* f) const
      {
        const ScalarT ffilt = y[FFILT];
        const ScalarT x     = y[X1 + k];
        const ScalarT s     = y[S1 + k];

        const ScalarT x_dot = yp[X1 + k];
        const ScalarT s_dot = yp[S1 + k];

        const ScalarT p  = enabled_[k] * Math::sigmoid(gain_[k] * (ffilt * ffilt - pickup_[k] * pickup_[k]));
        const ScalarT z  = Math::sigmoid(x - ONE<RealT>);
        const ScalarT fx = z / tb_[k] + (ONE<RealT> - z) * (p / t_[k] - (ONE<RealT> - p) * x / tres_);

        f[X1 + k] = -x_dot + Math::antiwindup(x, fx, ZERO<RealT>, TWO<RealT>);
        f[S1 + k] = -s_dot + Math::latch(s, Math::sigmoid(x - TWO<RealT>), ScalarT{0}) / LATCH_TIME<RealT>;
      }

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. The operating point supplies the required values.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Lsdt1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Lsdt1");
        const Model::ParameterReader    reader(data, "Lsdt1");

        shed_ = initial_values.readReal(InitialValue::shed).value_or(shed_);
        freq_ = initial_values.readReal(InitialValue::freq).value_or(freq_);

        Tfilter_ = reader.readNonNegative(Params::Tfilter).value_or(Tfilter_);
        tres_    = reader.readNonNegative(Params::tres).value_or(tres_);
        f_[0]    = reader.readReal(Params::f1).value_or(f_[0]);
        f_[1]    = reader.readReal(Params::f2).value_or(f_[1]);
        f_[2]    = reader.readReal(Params::f3).value_or(f_[2]);
        t_[0]    = reader.readNonNegative(Params::t1).value_or(t_[0]);
        t_[1]    = reader.readNonNegative(Params::t2).value_or(t_[1]);
        t_[2]    = reader.readNonNegative(Params::t3).value_or(t_[2]);
        tb_[0]   = reader.readNonNegative(Params::tb1).value_or(tb_[0]);
        tb_[1]   = reader.readNonNegative(Params::tb2).value_or(tb_[1]);
        tb_[2]   = reader.readNonNegative(Params::tb3).value_or(tb_[2]);
        frac_[0] = reader.readReal(Params::frac1).value_or(frac_[0]);
        frac_[1] = reader.readReal(Params::frac2).value_or(frac_[1]);
        frac_[2] = reader.readReal(Params::frac3).value_or(frac_[2]);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Lsdt1<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::shed, [this]
                      { return h_.getData()[SHED]; });
        monitor_->set(Variable::ffilt, [this]
                      { return y_.getData()[FFILT]; });
        monitor_->set(Variable::x1, [this]
                      { return y_.getData()[X1]; });
        monitor_->set(Variable::x2, [this]
                      { return y_.getData()[X2]; });
        monitor_->set(Variable::x3, [this]
                      { return y_.getData()[X3]; });
        monitor_->set(Variable::trip1, [this]
                      { return y_.getData()[S1]; });
        monitor_->set(Variable::trip2, [this]
                      { return y_.getData()[S2]; });
        monitor_->set(Variable::trip3, [this]
                      { return y_.getData()[S3]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Lsdt1<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<LSDT1_MANIFEST>({&Tfilter_, &tres_});

        for (size_t k = 0; k < STAGES; ++k)
        {
          floorTimeConstants<LSDT1_MANIFEST>({&t_[k], &tb_[k]});
          enabled_[k] = static_cast<RealT>(f_[k] != ZERO<RealT>);
        }
      }
    } // namespace Relay
  } // namespace PhasorDynamics
} // namespace GridKit
