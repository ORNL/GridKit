/**
 * @file Pss1aImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the PSS1A stabilizer model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PSS1A/Pss1a.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PSS1A/Pss1aData.hpp>
#include <GridKit/Model/PhasorDynamics/TimeConstants.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Construct a PSS1A stabilizer from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Pss1a<scalar_type, index_type>::Pss1a(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Pss1aInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Pss1aExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Pss1aCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Pss1a<scalar_type, index_type>::~Pss1a() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Pss1a<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Pss1aSignalOutputs::output>())
        {
          port.link(&y[VSS], &indices[VSS]);
        }
        return 0;
      }

      /**
       * @brief Validate the PSS1A configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Pss1a<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Pss1a");

        bus_ports_.verify(checks, this->parent_);

        checks.check(A2_ == ZERO<RealT> || A1_ > ZERO<RealT>, "A1 must be positive when A2 is nonzero");
        checks.check(Lsmin_ <= ZERO<RealT> && Lsmax_ >= ZERO<RealT>, "Lsmin must be nonpositive and Lsmax nonnegative");
        checks.check(Vcu_ == ZERO<RealT> || Vcl_ < Vcu_, "Vcl must be less than Vcu");
        checks.check(ports_.in.template get<Pss1aSignalInputs::input>().connected(), "input input signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Pss1a<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Pss1a: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto*       y   = y_.getData();
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();

        const ScalarT input{input_};

        if (ports_.in.template get<Pss1aSignalInputs::vct>().connected())
        {
          vct_on_ = ONE<RealT>;
        }

        const ScalarT x2 = Ks_ * input;
        const ScalarT x4 = x2 - wo_on_ * x2;
        const ScalarT v2 = Ks_ * input - wo_on_ * x2;
        const ScalarT v3 = x4 + f0_on_ * (v2 - x4);

        y[X1]  = input;
        y[X2]  = x2;
        y[X3]  = ZERO<RealT>;
        y[X4]  = x4;
        y[X5]  = v3;
        y[X6]  = v3;
        y[VSS] = output_;

        w[INPUT] = ScalarT{input_};
        w[VCT]   = ScalarT{vct_};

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
      int Pss1a<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[X1] = true;
        tag_[X2] = true;
        tag_[X3] = true;
        tag_[X4] = true;
        tag_[X5] = true;
        tag_[X6] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Pss1a<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VR]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Pss1a<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Pss1a<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Pss1a<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Pss1a<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT x1  = y[X1];
        const ScalarT x2  = y[X2];
        const ScalarT x3  = y[X3];
        const ScalarT x4  = y[X4];
        const ScalarT x5  = y[X5];
        const ScalarT x6  = y[X6];
        const ScalarT vss = y[VSS];

        const ScalarT x1_dot = yp[X1];
        const ScalarT x2_dot = yp[X2];
        const ScalarT x3_dot = yp[X3];
        const ScalarT x4_dot = yp[X4];
        const ScalarT x5_dot = yp[X5];
        const ScalarT x6_dot = yp[X6];

        const ScalarT input = w[INPUT];
        const ScalarT vct   = w[VCT];

        const ScalarT ec = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);

        const ScalarT v2 = Ks_ * x1 - wo_on_ * x2;
        const ScalarT v3 = x4 + f0_on_ * (v2 - x4);
        const ScalarT v4 = Math::leadlag(v3, x5, T1_, T2_);
        const ScalarT v5 = Math::leadlag(v4, x6, T3_, T4_);
        const ScalarT vc = ec + vct_on_ * (vct - ec);
        const ScalarT cu = ONE<RealT> + cu_on_ * (Math::below(vc, Vcu_) - ONE<RealT>);
        const ScalarT cl = ONE<RealT> + cl_on_ * (Math::above(vc, Vcl_) - ONE<RealT>);

        f[X1]  = -x1_dot + (input - x1) / T6_;
        f[X2]  = -x2_dot + (Ks_ * x1 - x2) / T5_;
        f[X3]  = -x3_dot + R2_ * (v2 - x4 - A1_ * x3);
        f[X4]  = -x4_dot + f2_on_ * x3 + R1_ * (v2 - x4);
        f[X5]  = -x5_dot + (v3 - x5) / T2_;
        f[X6]  = -x6_dot + (v4 - x6) / T4_;
        f[VSS] = -vss + cu * cl * Math::clamp(v5, Lsmin_, Lsmax_);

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
      void Pss1a<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Pss1a");
        const Model::ParameterReader    reader(data, "Pss1a");

        output_ = initial_values.requireReal(InitialValue::output);
        input_  = initial_values.readReal(InitialValue::input).value_or(input_);
        vct_    = initial_values.readReal(InitialValue::vct).value_or(vct_);

        A1_    = reader.readNonNegative(Params::A1).value_or(A1_);
        A2_    = reader.readNonNegative(Params::A2).value_or(A2_);
        T1_    = reader.readNonNegative(Params::T1).value_or(T1_);
        T2_    = reader.readNonNegative(Params::T2).value_or(T2_);
        T3_    = reader.readNonNegative(Params::T3).value_or(T3_);
        T4_    = reader.readNonNegative(Params::T4).value_or(T4_);
        T5_    = reader.readNonNegative(Params::T5).value_or(T5_);
        T6_    = reader.readNonNegative(Params::T6).value_or(T6_);
        Ks_    = reader.readReal(Params::Ks).value_or(Ks_);
        Lsmax_ = reader.readReal(Params::Lsmax).value_or(Lsmax_);
        Lsmin_ = reader.readReal(Params::Lsmin).value_or(Lsmin_);
        Vcu_   = reader.readNonNegative(Params::Vcu).value_or(Vcu_);
        Vcl_   = reader.readNonNegative(Params::Vcl).value_or(Vcl_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Pss1a<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::vss, [this]
                      { return y_.getData()[VSS]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Pss1a<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<PSS1A_MANIFEST>({&T2_, &T4_, &T5_, &T6_});

        wo_on_ = static_cast<RealT>(T5_ > TIME_CONSTANT_MINIMUM<RealT>);
        f2_on_ = static_cast<RealT>(A2_ > ZERO<RealT>);
        f0_on_ = static_cast<RealT>(A2_ == ZERO<RealT> && A1_ == ZERO<RealT>);
        if (A2_ > ZERO<RealT>)
        {
          R2_ = ONE<RealT> / A2_;
        }
        if (A2_ == ZERO<RealT> && A1_ > ZERO<RealT>)
        {
          R1_ = ONE<RealT> / A1_;
        }
        cu_on_ = static_cast<RealT>(Vcu_ > ZERO<RealT>);
        cl_on_ = static_cast<RealT>(Vcl_ > ZERO<RealT>);
      }

    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
