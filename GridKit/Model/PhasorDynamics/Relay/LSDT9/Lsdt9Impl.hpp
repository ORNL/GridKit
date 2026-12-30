/**
 * @file Lsdt9Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the LSDT9 relay model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Relay/LSDT9/Lsdt9.hpp>
#include <GridKit/Model/PhasorDynamics/Relay/LSDT9/Lsdt9Data.hpp>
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
       * @brief Construct a LSDT9 relay from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Lsdt9<scalar_type, index_type>::Lsdt9(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Lsdt9InternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Lsdt9ExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Lsdt9CouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Lsdt9<scalar_type, index_type>::~Lsdt9() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Lsdt9<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* h         = h_.getData();
        auto* h_indices = h_indices_.getData();

        if (auto port = ports_.out.template get<Lsdt9SignalOutputs::shed>())
        {
          port.link(&h[SHED], &h_indices[SHED]);
        }
        return 0;
      }

      /**
       * @brief Validate the LSDT9 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Lsdt9<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Lsdt9");

        for (size_t k = 0; k < STAGES; ++k)
        {
          checks.check(ZERO<RealT> <= f_[k] && f_[k] < freq_system_base_, "f1 to f9 must be non-negative and less than the system frequency");
          checks.check(frac_[k] >= ZERO<RealT>, "frac1 to frac9 must be non-negative");
        }
        checks.check(std::accumulate(frac_.begin(), frac_.end(), ZERO<RealT>) <= ONE<RealT> + static_cast<RealT>(STAGES) * std::numeric_limits<RealT>::epsilon(), "frac1 to frac9 must not exceed 1 in total");
        checks.check(shed_ == ZERO<RealT>, "initial value shed must be 0");
        checks.check(ports_.in.template get<Lsdt9SignalInputs::freq>().connected(), "freq signal is required");
        checks.check(ports_.out.template get<Lsdt9SignalOutputs::shed>().connected(), "shed output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Lsdt9<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Lsdt9: cannot initialize with invalid configuration\n";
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
      int Lsdt9<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), true);
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Lsdt9<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Lsdt9<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Lsdt9<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Lsdt9<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Lsdt9<scalar_type, index_type>::evaluateInternalResidual(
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
        evaluateStage(3, y, yp, f);
        evaluateStage(4, y, yp, f);
        evaluateStage(5, y, yp, f);
        evaluateStage(6, y, yp, f);
        evaluateStage(7, y, yp, f);
        evaluateStage(8, y, yp, f);

        return 0;
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Lsdt9<scalar_type, index_type>::evaluateCouplingResidual(const ScalarT* y, ScalarT* h)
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
      __attribute__((always_inline)) inline void Lsdt9<scalar_type, index_type>::evaluateStage(size_t k, const ScalarT* y, const ScalarT* yp, ScalarT* f) const
      {
        const ScalarT ffilt = y[FFILT];
        const ScalarT x     = y[X1 + k];
        const ScalarT s     = y[S1 + k];

        const ScalarT x_dot = yp[X1 + k];
        const ScalarT s_dot = yp[S1 + k];

        const ScalarT p  = enabled_[k] * Math::sigmoid(gain_[k] * (ffilt * ffilt - pickup_[k] * pickup_[k]));
        const ScalarT z  = Math::sigmoid(x - ONE<RealT>);
        const ScalarT fx = z / tcb_[k] + (ONE<RealT> - z) * (p / t_[k] - (ONE<RealT> - p) * x / tres_);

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
      void Lsdt9<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Lsdt9");
        const Model::ParameterReader    reader(data, "Lsdt9");

        shed_ = initial_values.readReal(InitialValue::shed).value_or(shed_);
        freq_ = initial_values.readReal(InitialValue::freq).value_or(freq_);

        Tfilter_ = reader.readNonNegative(Params::Tfilter).value_or(Tfilter_);
        tres_    = reader.readNonNegative(Params::tres).value_or(tres_);
        f_[0]    = reader.readReal(Params::f1).value_or(f_[0]);
        f_[1]    = reader.readReal(Params::f2).value_or(f_[1]);
        f_[2]    = reader.readReal(Params::f3).value_or(f_[2]);
        f_[3]    = reader.readReal(Params::f4).value_or(f_[3]);
        f_[4]    = reader.readReal(Params::f5).value_or(f_[4]);
        f_[5]    = reader.readReal(Params::f6).value_or(f_[5]);
        f_[6]    = reader.readReal(Params::f7).value_or(f_[6]);
        f_[7]    = reader.readReal(Params::f8).value_or(f_[7]);
        f_[8]    = reader.readReal(Params::f9).value_or(f_[8]);
        t_[0]    = reader.readNonNegative(Params::t1).value_or(t_[0]);
        t_[1]    = reader.readNonNegative(Params::t2).value_or(t_[1]);
        t_[2]    = reader.readNonNegative(Params::t3).value_or(t_[2]);
        t_[3]    = reader.readNonNegative(Params::t4).value_or(t_[3]);
        t_[4]    = reader.readNonNegative(Params::t5).value_or(t_[4]);
        t_[5]    = reader.readNonNegative(Params::t6).value_or(t_[5]);
        t_[6]    = reader.readNonNegative(Params::t7).value_or(t_[6]);
        t_[7]    = reader.readNonNegative(Params::t8).value_or(t_[7]);
        t_[8]    = reader.readNonNegative(Params::t9).value_or(t_[8]);
        tcb_[0]  = reader.readNonNegative(Params::tcb1).value_or(tcb_[0]);
        tcb_[1]  = reader.readNonNegative(Params::tcb2).value_or(tcb_[1]);
        tcb_[2]  = reader.readNonNegative(Params::tcb3).value_or(tcb_[2]);
        tcb_[3]  = reader.readNonNegative(Params::tcb4).value_or(tcb_[3]);
        tcb_[4]  = reader.readNonNegative(Params::tcb5).value_or(tcb_[4]);
        tcb_[5]  = reader.readNonNegative(Params::tcb6).value_or(tcb_[5]);
        tcb_[6]  = reader.readNonNegative(Params::tcb7).value_or(tcb_[6]);
        tcb_[7]  = reader.readNonNegative(Params::tcb8).value_or(tcb_[7]);
        tcb_[8]  = reader.readNonNegative(Params::tcb9).value_or(tcb_[8]);
        frac_[0] = reader.readReal(Params::frac1).value_or(frac_[0]);
        frac_[1] = reader.readReal(Params::frac2).value_or(frac_[1]);
        frac_[2] = reader.readReal(Params::frac3).value_or(frac_[2]);
        frac_[3] = reader.readReal(Params::frac4).value_or(frac_[3]);
        frac_[4] = reader.readReal(Params::frac5).value_or(frac_[4]);
        frac_[5] = reader.readReal(Params::frac6).value_or(frac_[5]);
        frac_[6] = reader.readReal(Params::frac7).value_or(frac_[6]);
        frac_[7] = reader.readReal(Params::frac8).value_or(frac_[7]);
        frac_[8] = reader.readReal(Params::frac9).value_or(frac_[8]);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Lsdt9<scalar_type, index_type>::initializeMonitor()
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
        monitor_->set(Variable::x4, [this]
                      { return y_.getData()[X4]; });
        monitor_->set(Variable::x5, [this]
                      { return y_.getData()[X5]; });
        monitor_->set(Variable::x6, [this]
                      { return y_.getData()[X6]; });
        monitor_->set(Variable::x7, [this]
                      { return y_.getData()[X7]; });
        monitor_->set(Variable::x8, [this]
                      { return y_.getData()[X8]; });
        monitor_->set(Variable::x9, [this]
                      { return y_.getData()[X9]; });
        monitor_->set(Variable::trip1, [this]
                      { return y_.getData()[S1]; });
        monitor_->set(Variable::trip2, [this]
                      { return y_.getData()[S2]; });
        monitor_->set(Variable::trip3, [this]
                      { return y_.getData()[S3]; });
        monitor_->set(Variable::trip4, [this]
                      { return y_.getData()[S4]; });
        monitor_->set(Variable::trip5, [this]
                      { return y_.getData()[S5]; });
        monitor_->set(Variable::trip6, [this]
                      { return y_.getData()[S6]; });
        monitor_->set(Variable::trip7, [this]
                      { return y_.getData()[S7]; });
        monitor_->set(Variable::trip8, [this]
                      { return y_.getData()[S8]; });
        monitor_->set(Variable::trip9, [this]
                      { return y_.getData()[S9]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Lsdt9<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<LSDT9_MANIFEST>({&Tfilter_, &tres_});

        for (size_t k = 0; k < STAGES; ++k)
        {
          floorTimeConstants<LSDT9_MANIFEST>({&t_[k], &tcb_[k]});
          enabled_[k] = static_cast<RealT>(f_[k] != ZERO<RealT>);
        }
      }
    } // namespace Relay
  } // namespace PhasorDynamics
} // namespace GridKit
