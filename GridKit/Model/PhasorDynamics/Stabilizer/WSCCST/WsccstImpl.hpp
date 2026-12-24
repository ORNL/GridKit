/**
 * @file WsccstImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the WSCCST stabilizer model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/WSCCST/Wsccst.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/WSCCST/WsccstData.hpp>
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
       * @brief Construct a WSCCST stabilizer from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Wsccst<scalar_type, index_type>::Wsccst(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<WsccstInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<WsccstExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<WsccstCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Wsccst<scalar_type, index_type>::~Wsccst() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Wsccst<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<WsccstSignalOutputs::output>())
        {
          port.link(&y[VSS], &indices[VSS]);
        }
        return 0;
      }

      /**
       * @brief Validate the WSCCST configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Wsccst<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Wsccst");

        bus_ports_.verify(checks, this->parent_);

        checks.check(Vslow_ <= ZERO<RealT> && Vsmax_ >= ZERO<RealT>, "Vslow must be nonpositive and Vsmax nonnegative");
        checks.check(Kboost_ == ZERO<RealT>, "Kboost must be zero");
        checks.check(!Sw1_ || Vtl_ > ZERO<RealT>, "Vtl must be positive when Sw1 is enabled");
        checks.check(ports_.in.template get<WsccstSignalInputs::input>().connected(), "input input signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Wsccst<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Wsccst: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto*       y   = y_.getData();
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();

        const ScalarT ec = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);
        const ScalarT input{input_};
        const ScalarT boost{boost_};

        Vto_             = static_cast<RealT>(ec);
        const ScalarT x1 = Kqv_ * (ec - Vto_);
        const ScalarT v0 = x1 + Kqs_ * input;
        const ScalarT v1 = v0 - tq_on_ * v0;
        const ScalarT x7 = sw_on_ * Vk_ * boost;

        y[X1]  = x1;
        y[X2]  = input;
        y[X3]  = v0;
        y[X4]  = v1;
        y[X5]  = v1;
        y[X6]  = v1;
        y[X7]  = x7;
        y[X8]  = x7;
        y[VSS] = output_;

        w[INPUT] = ScalarT{input_};
        w[BOOST] = ScalarT{boost_};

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
      int Wsccst<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[X1] = true;
        tag_[X2] = true;
        tag_[X3] = true;
        tag_[X4] = true;
        tag_[X5] = true;
        tag_[X6] = true;
        tag_[X7] = true;
        tag_[X8] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Wsccst<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VR]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Wsccst<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Wsccst<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Wsccst<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Wsccst<scalar_type, index_type>::evaluateInternalResidual(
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
        const ScalarT x7  = y[X7];
        const ScalarT x8  = y[X8];
        const ScalarT vss = y[VSS];

        const ScalarT x1_dot = yp[X1];
        const ScalarT x2_dot = yp[X2];
        const ScalarT x3_dot = yp[X3];
        const ScalarT x4_dot = yp[X4];
        const ScalarT x5_dot = yp[X5];
        const ScalarT x6_dot = yp[X6];
        const ScalarT x7_dot = yp[X7];
        const ScalarT x8_dot = yp[X8];

        const ScalarT input = w[INPUT];
        const ScalarT boost = w[BOOST];

        const ScalarT ec = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);

        const ScalarT v0  = x1 + Kqs_ * x2;
        const ScalarT v1  = v0 - tq_on_ * x3;
        const ScalarT v2  = Math::leadlag(v1, x4, Tpq1_, Tq1_);
        const ScalarT v3  = Math::leadlag(v2, x5, Tpq2_, Tq2_);
        const ScalarT v4  = Math::leadlag(v3, x6, Tpq3_, Tq3_);
        const ScalarT vb  = sw_on_ * Math::min(x7 - tb_on_ * x8, Vtl_);
        const ScalarT cut = ONE<RealT> + cut_on_ * (Math::inside(ec - Vto_, -Vcutoff_, Vcutoff_) - ONE<RealT>);

        f[X1]  = -x1_dot + (Kqv_ * (ec - Vto_) - x1) / Tqv_;
        f[X2]  = -x2_dot + (input - x2) / Tqs_;
        f[X3]  = -x3_dot + (v0 - x3) / Tq_;
        f[X4]  = -x4_dot + (v1 - x4) / Tq1_;
        f[X5]  = -x5_dot + (v2 - x5) / Tq2_;
        f[X6]  = -x6_dot + (v3 - x6) / Tq3_;
        f[X7]  = -x7_dot + (sw_on_ * Vk_ * boost - x7) / Td1_;
        f[X8]  = -x8_dot + (x7 - x8) / Td2_;
        f[VSS] = -vss + cut * (Math::clamp(v4, Vslow_, Vsmax_) + vb);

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
      void Wsccst<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Wsccst");
        const Model::ParameterReader    reader(data, "Wsccst");

        output_ = initial_values.requireReal(InitialValue::output);
        input_  = initial_values.readReal(InitialValue::input).value_or(input_);
        boost_  = initial_values.readReal(InitialValue::boost).value_or(boost_);

        Kqv_     = reader.readReal(Params::Kqv).value_or(Kqv_);
        Tqv_     = reader.readNonNegative(Params::Tqv).value_or(Tqv_);
        Kqs_     = reader.readReal(Params::Kqs).value_or(Kqs_);
        Tqs_     = reader.readNonNegative(Params::Tqs).value_or(Tqs_);
        Tq_      = reader.readNonNegative(Params::Tq).value_or(Tq_);
        Tq1_     = reader.readNonNegative(Params::Tq1).value_or(Tq1_);
        Tpq1_    = reader.readNonNegative(Params::Tpq1).value_or(Tpq1_);
        Tq2_     = reader.readNonNegative(Params::Tq2).value_or(Tq2_);
        Tpq2_    = reader.readNonNegative(Params::Tpq2).value_or(Tpq2_);
        Tq3_     = reader.readNonNegative(Params::Tq3).value_or(Tq3_);
        Tpq3_    = reader.readNonNegative(Params::Tpq3).value_or(Tpq3_);
        Vsmax_   = reader.readReal(Params::Vsmax).value_or(Vsmax_);
        Vcutoff_ = reader.readReal(Params::Vcutoff).value_or(Vcutoff_);
        Vslow_   = reader.readReal(Params::Vslow).value_or(Vslow_);
        Kboost_  = reader.readReal(Params::Kboost).value_or(Kboost_);
        Sw1_     = reader.readBool(Params::Sw1).value_or(Sw1_);
        Td1_     = reader.readNonNegative(Params::Td1).value_or(Td1_);
        Td2_     = reader.readNonNegative(Params::Td2).value_or(Td2_);
        Vtl_     = reader.readReal(Params::Vtl).value_or(Vtl_);
        Vk_      = reader.readReal(Params::Vk).value_or(Vk_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Wsccst<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::vss, [this]
                      { return y_.getData()[VSS]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Wsccst<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<WSCCST_MANIFEST>({&Tqv_, &Tqs_, &Tq_, &Tq1_, &Tq2_, &Tq3_, &Td1_, &Td2_});

        tq_on_  = static_cast<RealT>(Tq_ > TIME_CONSTANT_MINIMUM<RealT>);
        sw_on_  = static_cast<RealT>(Sw1_);
        tb_on_  = static_cast<RealT>(Td2_ > TIME_CONSTANT_MINIMUM<RealT>);
        cut_on_ = static_cast<RealT>(Vcutoff_ > ZERO<RealT>);
      }

    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
