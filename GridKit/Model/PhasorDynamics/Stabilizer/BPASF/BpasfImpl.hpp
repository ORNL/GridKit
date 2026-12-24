/**
 * @file BpasfImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the BPASF stabilizer model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/BPASF/Bpasf.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/BPASF/BpasfData.hpp>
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
       * @brief Construct a BPASF stabilizer from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Bpasf<scalar_type, index_type>::Bpasf(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<BpasfInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Bpasf<scalar_type, index_type>::~Bpasf()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Bpasf<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Bpasf<scalar_type, index_type>::allocate()
      {
        const auto VSS = static_cast<size_t>(BpasfInternalVariables::VSS);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        wb_.resize(2);
        wb_.setToZero();

        const auto signal_size = Utilities::enum_size<BpasfExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<BpasfSignalOutputs::output>())
        {
          port.link(&y[VSS], &(this->getVariableIndex(static_cast<IdxT>(VSS))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the BPASF configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Bpasf<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Bpasf");

        bus_ports_.verify(checks);

        checks.check(Vsmin_ <= ZERO<RealT> && Vsmax_ >= ZERO<RealT>, "Vsmin must be nonpositive and Vsmax nonnegative");
        checks.check(ports_.in.template get<BpasfSignalInputs::input>().connected() || ports_.in.template get<BpasfSignalInputs::ets>().connected() || Kqv_ != ZERO<RealT>, "input or ets signal is required when Kqv is zero");

        auto check_attached_signal = [&]<BpasfSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<BpasfSignalInputs::input>("input");
        check_attached_signal.template operator()<BpasfSignalInputs::ets>("ets");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the input signals
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Bpasf<scalar_type, index_type>::initialize()
      {
        const auto X1  = static_cast<size_t>(BpasfInternalVariables::X1);
        const auto X2  = static_cast<size_t>(BpasfInternalVariables::X2);
        const auto X3  = static_cast<size_t>(BpasfInternalVariables::X3);
        const auto X4  = static_cast<size_t>(BpasfInternalVariables::X4);
        const auto X5  = static_cast<size_t>(BpasfInternalVariables::X5);
        const auto X6  = static_cast<size_t>(BpasfInternalVariables::X6);
        const auto VSS = static_cast<size_t>(BpasfInternalVariables::VSS);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Bpasf: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT ec = static_cast<RealT>(std::sqrt(Vr() * Vr() + Vi() * Vi()));

        if (auto port = ports_.in.template get<BpasfSignalInputs::input>())
        {
          input_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<BpasfSignalInputs::ets>())
        {
          ets_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT input = static_cast<RealT>(input_set_);
        const RealT ets   = static_cast<RealT>(ets_set_);

        ret = std::isfinite(ec) && std::isfinite(input) && std::isfinite(ets);
        if (!ret)
        {
          Log::error() << "Bpasf: initial values must be finite\n";
          return 1;
        }

        ret = ec > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Bpasf: initial bus voltage must be nonzero\n";
          return 1;
        }

        Vto_            = ec;
        const RealT x1  = input;
        const RealT x2  = ZERO<RealT>;
        const RealT x3  = Kqs_ * (x1 + ets);
        const RealT x4  = x3 - tq_on_ * x3;
        const RealT x5  = x4;
        const RealT x6  = x4;
        const RealT cut = ONE<RealT> + cut_on_ * (Math::inside(ZERO<RealT>, -Vcutoff_, Vcutoff_) - ONE<RealT>);
        const RealT vss = cut * Math::clamp(x6, Vsmin_, Vsmax_);

        y[X1]  = x1;
        y[X2]  = x2;
        y[X3]  = x3;
        y[X4]  = x4;
        y[X5]  = x5;
        y[X6]  = x6;
        y[VSS] = vss;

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
      int Bpasf<scalar_type, index_type>::tagDifferentiable()
      {
        const auto X1 = static_cast<size_t>(BpasfInternalVariables::X1);
        const auto X2 = static_cast<size_t>(BpasfInternalVariables::X2);
        const auto X3 = static_cast<size_t>(BpasfInternalVariables::X3);
        const auto X4 = static_cast<size_t>(BpasfInternalVariables::X4);
        const auto X5 = static_cast<size_t>(BpasfInternalVariables::X5);
        const auto X6 = static_cast<size_t>(BpasfInternalVariables::X6);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[X1] = true;
        tag_[X2] = true;
        tag_[X3] = true;
        tag_[X4] = true;
        tag_[X5] = true;
        tag_[X6] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Bpasf<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Bpasf<scalar_type, index_type>::setSignalIndices()
      {
        const auto INPUT = static_cast<size_t>(BpasfExternalVariables::INPUT);
        const auto ETS   = static_cast<size_t>(BpasfExternalVariables::ETS);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<BpasfSignalInputs::input>())
        {
          ws_indices_[INPUT] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<BpasfSignalInputs::ets>())
        {
          ws_indices_[ETS] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Bpasf<scalar_type, index_type>::evaluateResidual()
      {
        const auto INPUT = static_cast<size_t>(BpasfExternalVariables::INPUT);
        const auto ETS   = static_cast<size_t>(BpasfExternalVariables::ETS);

        auto* ws = ws_.getData();

        ws[INPUT] = input_set_;
        ws[ETS]   = ets_set_;

        if (auto port = ports_.in.template get<BpasfSignalInputs::input>())
        {
          ws[INPUT] = port.readSignal();
        }
        if (auto port = ports_.in.template get<BpasfSignalInputs::ets>())
        {
          ws[ETS] = port.readSignal();
        }

        auto* wb = wb_.getData();
        wb[0]    = Vr();
        wb[1]    = Vi();

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();

        evaluateInternalResidual(y, yp, wb, ws, f);
        f_.setDataUpdated();

        return 0;
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Bpasf<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      /**
       * @brief Evaluate the internal residual
       *
       * The body is free of branches so sparse automatic differentiation sees a fixed structure.
       *
       * @param[in] y Internal variables.
       * @param[in] yp Internal derivatives.
       * @param[in] wb Terminal-bus voltage components.
       * @param[in] ws Signal values.
       * @param[out] f Internal residuals.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Bpasf<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto X1  = static_cast<size_t>(BpasfInternalVariables::X1);
        const auto X2  = static_cast<size_t>(BpasfInternalVariables::X2);
        const auto X3  = static_cast<size_t>(BpasfInternalVariables::X3);
        const auto X4  = static_cast<size_t>(BpasfInternalVariables::X4);
        const auto X5  = static_cast<size_t>(BpasfInternalVariables::X5);
        const auto X6  = static_cast<size_t>(BpasfInternalVariables::X6);
        const auto VSS = static_cast<size_t>(BpasfInternalVariables::VSS);

        const auto INPUT = static_cast<size_t>(BpasfExternalVariables::INPUT);
        const auto ETS   = static_cast<size_t>(BpasfExternalVariables::ETS);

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

        const ScalarT input = ws[INPUT];
        const ScalarT ets   = ws[ETS];

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);

        const ScalarT v0  = Kqs_ * (x1 + ets) - x2;
        const ScalarT v1  = v0 - tq_on_ * x3;
        const ScalarT v2  = Math::leadlag(v1, x4, Tpq1_, Tq1_);
        const ScalarT v3  = Math::leadlag(v2, x5, Tpq2_, Tq2_);
        const ScalarT v4  = Math::leadlag(v3, x6, Tpq3_, Tq3_);
        const ScalarT cut = ONE<RealT> + cut_on_ * (Math::inside(ec - Vto_, -Vcutoff_, Vcutoff_) - ONE<RealT>);

        f[X1]  = -x1_dot + (input - x1) / Tqs_;
        f[X2]  = -x2_dot + (Kqv_ * (Vto_ - ec) - x2) / Tqv_;
        f[X3]  = -x3_dot + (v0 - x3) / Tq_;
        f[X4]  = -x4_dot + (v1 - x4) / Tq1_;
        f[X5]  = -x5_dot + (v2 - x5) / Tq2_;
        f[X6]  = -x6_dot + (v3 - x6) / Tq3_;
        f[VSS] = -vss + cut * Math::clamp(v4, Vsmin_, Vsmax_);

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Bpasf<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Bpasf");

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
        Vsmin_   = reader.readReal(Params::Vsmin).value_or(Vsmin_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Bpasf<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::vss, [this]
                      { return y_.getData()[static_cast<size_t>(BpasfInternalVariables::VSS)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Bpasf<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Bpasf: Tqv, Tqs, Tq, Tq1, Tq2, and Tq3 below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Bpasf<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tqv_ < TIME_CONSTANT_MINIMUM || Tqs_ < TIME_CONSTANT_MINIMUM || Tq_ < TIME_CONSTANT_MINIMUM || Tq1_ < TIME_CONSTANT_MINIMUM || Tq2_ < TIME_CONSTANT_MINIMUM || Tq3_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tqv_ = std::max(Tqv_, TIME_CONSTANT_MINIMUM);
        Tqs_ = std::max(Tqs_, TIME_CONSTANT_MINIMUM);
        Tq_  = std::max(Tq_, TIME_CONSTANT_MINIMUM);
        Tq1_ = std::max(Tq1_, TIME_CONSTANT_MINIMUM);
        Tq2_ = std::max(Tq2_, TIME_CONSTANT_MINIMUM);
        Tq3_ = std::max(Tq3_, TIME_CONSTANT_MINIMUM);

        tq_on_  = static_cast<RealT>(Tq_ > TIME_CONSTANT_MINIMUM);
        cut_on_ = static_cast<RealT>(Vcutoff_ > ZERO<RealT>);
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Bpasf<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Bpasf<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
