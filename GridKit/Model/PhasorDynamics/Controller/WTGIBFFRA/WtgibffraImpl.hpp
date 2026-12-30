/**
 * @file WtgibffraImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the WTGIBFFRA controller model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WTGIBFFRA/Wtgibffra.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WTGIBFFRA/WtgibffraData.hpp>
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
       * @brief Construct a WTGIBFFRA controller from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Wtgibffra<scalar_type, index_type>::Wtgibffra(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<WtgibffraInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<WtgibffraExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<WtgibffraCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Wtgibffra<scalar_type, index_type>::~Wtgibffra() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Wtgibffra<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* h         = h_.getData();
        auto* h_indices = h_indices_.getData();

        if (auto port = ports_.out.template get<WtgibffraSignalOutputs::paux>())
        {
          port.link(&h[PAUX], &h_indices[PAUX]);
        }
        return 0;
      }

      /**
       * @brief Validate the WTGIBFFRA configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Wtgibffra<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Wtgibffra");

        checks.check(va_component_base_ > ZERO<RealT>, "mvab must be positive");
        checks.check(db_ > ZERO<RealT>, "db must be positive");
        for (size_t j = 1; j < SETS; ++j)
        {
          checks.check(p_[j - 1] < p_[j], "p1 to p6 must increase");
        }
        checks.check(ports_.in.template get<WtgibffraSignalInputs::pelec>().connected(), "pelec signal is required");
        checks.check(ports_.out.template get<WtgibffraSignalOutputs::paux>().connected(), "paux output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Wtgibffra<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Wtgibffra: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();
        auto* h = h_.getData();

        w[FREQ]  = ScalarT{freq_};
        w[PELEC] = ScalarT{pelec_};
        w_.setDataUpdated();

        P0_      = this->toComponentBase(pelec_);
        s_power_ = static_cast<RealT>(P0_ >= p_[0]);
        set_     = 0;
        for (size_t j = 1; j < SETS; ++j)
        {
          if (P0_ >= p_[j])
          {
            set_ = j;
          }
        }

        y[FFILT] = freq_;
        y[XT]    = ZERO<RealT>;
        y[S]     = ZERO<RealT>;
        y_.setDataUpdated();
        yp_.setToConst(static_cast<ScalarT>(ZERO<RealT>));

        h[PAUX] = paux_;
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
      int Wtgibffra<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[FFILT] = true;
        tag_[XT]    = true;
        tag_[S]     = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Wtgibffra<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Wtgibffra<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Wtgibffra<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Wtgibffra<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Wtgibffra<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT ffilt = y[FFILT];
        const ScalarT xt    = y[XT];
        const ScalarT s     = y[S];

        const ScalarT ffilt_dot = yp[FFILT];
        const ScalarT xt_dot    = yp[XT];
        const ScalarT s_dot     = yp[S];

        const ScalarT freq = w[FREQ];

        const ScalarT p = Math::sigmoid((ONE<RealT> - ffilt) / db_ - ONE<RealT>);
        const ScalarT r = s_lapse_ * (ONE<RealT> - p) * Math::sigmoid(xt / t5_[set_] - ONE<RealT>);

        f[FFILT] = -ffilt_dot + (freq - ffilt) / Tflt_;
        f[XT]    = -xt_dot + Math::above(s, HALF<RealT>) - Math::below(s, QUARTER<RealT>) * xt / TIMER_RESET_TIME<RealT>;
        f[S]     = -s_dot + Math::latch(s, p, r) / LATCH_TIME<RealT>;

        return 0;
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Wtgibffra<scalar_type, index_type>::evaluateCouplingResidual(const ScalarT* y, ScalarT* h)
      {
        h[PAUX] = this->toSystemBase(s_power_ * P0_) * Math::above(y[S], HALF<RealT>) * profile(y[XT]);

        return 0;
      }

      //
      //  Private methods
      //

      /// Power change at a time since the start of the event, per unit of the initial power
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline typename Wtgibffra<scalar_type, index_type>::ScalarT Wtgibffra<scalar_type, index_type>::profile(ScalarT xt) const
      {
        const RealT up   = dP_[set_];
        const RealT down = dPmin_[set_];
        return Math::linseg(xt, ZERO<RealT>, t1_[set_], up) - Math::linseg(xt, t2_[set_], t3_[set_], up + down) + Math::linseg(xt, t3_[set_], t4_[set_], down);
      }

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. The operating point supplies the required values.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Wtgibffra<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Wtgibffra");
        const Model::ParameterReader    reader(data, "Wtgibffra");

        paux_  = initial_values.requireReal(InitialValue::paux);
        freq_  = initial_values.readReal(InitialValue::freq).value_or(freq_);
        pelec_ = initial_values.readReal(InitialValue::pelec).value_or(pelec_);

        mvab_     = reader.readReal(Params::mvab).value_or(mvab_);
        db_       = reader.readReal(Params::db).value_or(db_);
        p_[0]     = reader.readReal(Params::p1).value_or(p_[0]);
        p_[1]     = reader.readReal(Params::p2).value_or(p_[1]);
        p_[2]     = reader.readReal(Params::p3).value_or(p_[2]);
        p_[3]     = reader.readReal(Params::p4).value_or(p_[3]);
        p_[4]     = reader.readReal(Params::p5).value_or(p_[4]);
        p_[5]     = reader.readReal(Params::p6).value_or(p_[5]);
        dP_[0]    = reader.readNonNegative(Params::dP1).value_or(dP_[0]);
        dPmin_[0] = reader.readNonNegative(Params::dPmin1).value_or(dPmin_[0]);
        Trise_[0] = reader.readNonNegative(Params::Trise1).value_or(Trise_[0]);
        Tpeak_[0] = reader.readNonNegative(Params::Tpeak1).value_or(Tpeak_[0]);
        Tfall_[0] = reader.readNonNegative(Params::Tfall1).value_or(Tfall_[0]);
        Trec_[0]  = reader.readNonNegative(Params::Trec1).value_or(Trec_[0]);
        dP_[1]    = reader.readNonNegative(Params::dP2).value_or(dP_[1]);
        dPmin_[1] = reader.readNonNegative(Params::dPmin2).value_or(dPmin_[1]);
        Trise_[1] = reader.readNonNegative(Params::Trise2).value_or(Trise_[1]);
        Tpeak_[1] = reader.readNonNegative(Params::Tpeak2).value_or(Tpeak_[1]);
        Tfall_[1] = reader.readNonNegative(Params::Tfall2).value_or(Tfall_[1]);
        Trec_[1]  = reader.readNonNegative(Params::Trec2).value_or(Trec_[1]);
        dP_[2]    = reader.readNonNegative(Params::dP3).value_or(dP_[2]);
        dPmin_[2] = reader.readNonNegative(Params::dPmin3).value_or(dPmin_[2]);
        Trise_[2] = reader.readNonNegative(Params::Trise3).value_or(Trise_[2]);
        Tpeak_[2] = reader.readNonNegative(Params::Tpeak3).value_or(Tpeak_[2]);
        Tfall_[2] = reader.readNonNegative(Params::Tfall3).value_or(Tfall_[2]);
        Trec_[2]  = reader.readNonNegative(Params::Trec3).value_or(Trec_[2]);
        dP_[3]    = reader.readNonNegative(Params::dP4).value_or(dP_[3]);
        dPmin_[3] = reader.readNonNegative(Params::dPmin4).value_or(dPmin_[3]);
        Trise_[3] = reader.readNonNegative(Params::Trise4).value_or(Trise_[3]);
        Tpeak_[3] = reader.readNonNegative(Params::Tpeak4).value_or(Tpeak_[3]);
        Tfall_[3] = reader.readNonNegative(Params::Tfall4).value_or(Tfall_[3]);
        Trec_[3]  = reader.readNonNegative(Params::Trec4).value_or(Trec_[3]);
        dP_[4]    = reader.readNonNegative(Params::dP5).value_or(dP_[4]);
        dPmin_[4] = reader.readNonNegative(Params::dPmin5).value_or(dPmin_[4]);
        Trise_[4] = reader.readNonNegative(Params::Trise5).value_or(Trise_[4]);
        Tpeak_[4] = reader.readNonNegative(Params::Tpeak5).value_or(Tpeak_[4]);
        Tfall_[4] = reader.readNonNegative(Params::Tfall5).value_or(Tfall_[4]);
        Trec_[4]  = reader.readNonNegative(Params::Trec5).value_or(Trec_[4]);
        dP_[5]    = reader.readNonNegative(Params::dP6).value_or(dP_[5]);
        dPmin_[5] = reader.readNonNegative(Params::dPmin6).value_or(dPmin_[5]);
        Trise_[5] = reader.readNonNegative(Params::Trise6).value_or(Trise_[5]);
        Tpeak_[5] = reader.readNonNegative(Params::Tpeak6).value_or(Tpeak_[5]);
        Tfall_[5] = reader.readNonNegative(Params::Tfall6).value_or(Tfall_[5]);
        Trec_[5]  = reader.readNonNegative(Params::Trec6).value_or(Trec_[5]);
        Tflt_     = reader.readNonNegative(Params::Tflt).value_or(Tflt_);
        Tlapse_   = reader.readReal(Params::Tlapse).value_or(Tlapse_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Wtgibffra<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::paux, [this]
                      { return h_.getData()[PAUX]; });
        monitor_->set(Variable::event, [this]
                      { return y_.getData()[S]; });
        monitor_->set(Variable::ffilt, [this]
                      { return y_.getData()[FFILT]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Wtgibffra<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<WTGIBFFRA_MANIFEST>({&Tflt_});

        this->setComponentBase(mvab_ * static_cast<RealT>(1.0e6));

        s_lapse_ = static_cast<RealT>(Tlapse_ > ZERO<RealT>);

        for (size_t j = 0; j < SETS; ++j)
        {
          floorTimeConstants<WTGIBFFRA_MANIFEST>({&Trise_[j], &Tfall_[j]});

          RealT Tbal{ZERO<RealT>};
          if (dPmin_[j] > ZERO<RealT>)
          {
            Tbal = (dP_[j] * (Trise_[j] + TWO<RealT> * Tpeak_[j]) + (dP_[j] - dPmin_[j]) * Tfall_[j]) / dPmin_[j];
          }

          t1_[j] = Trise_[j];
          t2_[j] = t1_[j] + Tpeak_[j];
          t3_[j] = t2_[j] + Tfall_[j];
          t4_[j] = t3_[j] + std::max({Trec_[j], Tbal, TIME_CONSTANT_MINIMUM<RealT>});
          t5_[j] = t4_[j] + std::max(Tlapse_, ZERO<RealT>);
        }
      }
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
