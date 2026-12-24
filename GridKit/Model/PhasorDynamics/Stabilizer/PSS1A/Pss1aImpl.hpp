/**
 * @file Pss1aImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the PSS1A stabilizer model.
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
#include <GridKit/Model/PhasorDynamics/Stabilizer/PSS1A/Pss1a.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/PSS1A/Pss1aData.hpp>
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
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Pss1aInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Pss1a<scalar_type, index_type>::~Pss1a()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Pss1a<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Pss1a<scalar_type, index_type>::allocate()
      {
        const auto VSS = static_cast<size_t>(Pss1aInternalVariables::VSS);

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

        const auto signal_size = Utilities::enum_size<Pss1aExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Pss1aSignalOutputs::output>())
        {
          port.link(&y[VSS], &(this->getVariableIndex(static_cast<IdxT>(VSS))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the PSS1A configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Pss1a<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Pss1a");

        bus_ports_.verify(checks);

        checks.check(A2_ == ZERO<RealT> || A1_ > ZERO<RealT>, "A1 must be positive when A2 is nonzero");
        checks.check(Lsmin_ <= ZERO<RealT> && Lsmax_ >= ZERO<RealT>, "Lsmin must be nonpositive and Lsmax nonnegative");
        checks.check(Vcu_ == ZERO<RealT> || Vcl_ < Vcu_, "Vcl must be less than Vcu");
        checks.check(ports_.in.template get<Pss1aSignalInputs::input>().connected(), "input input signal must be assigned");

        auto check_attached_signal = [&]<Pss1aSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Pss1aSignalInputs::input>("input");
        check_attached_signal.template operator()<Pss1aSignalInputs::vct>("vct");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the input signals
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Pss1a<scalar_type, index_type>::initialize()
      {
        const auto X1  = static_cast<size_t>(Pss1aInternalVariables::X1);
        const auto X2  = static_cast<size_t>(Pss1aInternalVariables::X2);
        const auto X3  = static_cast<size_t>(Pss1aInternalVariables::X3);
        const auto X4  = static_cast<size_t>(Pss1aInternalVariables::X4);
        const auto X5  = static_cast<size_t>(Pss1aInternalVariables::X5);
        const auto X6  = static_cast<size_t>(Pss1aInternalVariables::X6);
        const auto VSS = static_cast<size_t>(Pss1aInternalVariables::VSS);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Pss1a: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT ec = static_cast<RealT>(std::sqrt(Vr() * Vr() + Vi() * Vi()));

        if (auto port = ports_.in.template get<Pss1aSignalInputs::input>())
        {
          input_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Pss1aSignalInputs::vct>())
        {
          vct_set_ = static_cast<RealT>(port.readSignal());
          vct_on_  = ONE<RealT>;
        }

        const RealT input = static_cast<RealT>(input_set_);
        const RealT vct   = static_cast<RealT>(vct_set_);

        ret = std::isfinite(ec) && std::isfinite(input) && std::isfinite(vct);
        if (!ret)
        {
          Log::error() << "Pss1a: initial values must be finite\n";
          return 1;
        }

        ret = ec > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Pss1a: initial bus voltage must be nonzero\n";
          return 1;
        }

        const RealT x1  = input;
        const RealT x2  = Ks_ * x1;
        const RealT x3  = ZERO<RealT>;
        const RealT x4  = x2 - wo_on_ * x2;
        const RealT x5  = x4;
        const RealT x6  = x4;
        const RealT vc  = ec + vct_on_ * (vct - ec);
        const RealT cu  = ONE<RealT> + cu_on_ * (Math::below(vc, Vcu_) - ONE<RealT>);
        const RealT cl  = ONE<RealT> + cl_on_ * (Math::above(vc, Vcl_) - ONE<RealT>);
        const RealT vss = cu * cl * Math::clamp(x6, Lsmin_, Lsmax_);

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
      int Pss1a<scalar_type, index_type>::tagDifferentiable()
      {
        const auto X1 = static_cast<size_t>(Pss1aInternalVariables::X1);
        const auto X2 = static_cast<size_t>(Pss1aInternalVariables::X2);
        const auto X3 = static_cast<size_t>(Pss1aInternalVariables::X3);
        const auto X4 = static_cast<size_t>(Pss1aInternalVariables::X4);
        const auto X5 = static_cast<size_t>(Pss1aInternalVariables::X5);
        const auto X6 = static_cast<size_t>(Pss1aInternalVariables::X6);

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
      int Pss1a<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Pss1a<scalar_type, index_type>::setSignalIndices()
      {
        const auto INPUT = static_cast<size_t>(Pss1aExternalVariables::INPUT);
        const auto VCT   = static_cast<size_t>(Pss1aExternalVariables::VCT);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Pss1aSignalInputs::input>())
        {
          ws_indices_[INPUT] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Pss1aSignalInputs::vct>())
        {
          ws_indices_[VCT] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Pss1a<scalar_type, index_type>::evaluateResidual()
      {
        const auto INPUT = static_cast<size_t>(Pss1aExternalVariables::INPUT);
        const auto VCT   = static_cast<size_t>(Pss1aExternalVariables::VCT);

        auto* ws = ws_.getData();

        ws[INPUT] = input_set_;
        ws[VCT]   = vct_set_;

        if (auto port = ports_.in.template get<Pss1aSignalInputs::input>())
        {
          ws[INPUT] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Pss1aSignalInputs::vct>())
        {
          ws[VCT] = port.readSignal();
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
      const Model::VariableMonitorBase* Pss1a<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Pss1a<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto X1  = static_cast<size_t>(Pss1aInternalVariables::X1);
        const auto X2  = static_cast<size_t>(Pss1aInternalVariables::X2);
        const auto X3  = static_cast<size_t>(Pss1aInternalVariables::X3);
        const auto X4  = static_cast<size_t>(Pss1aInternalVariables::X4);
        const auto X5  = static_cast<size_t>(Pss1aInternalVariables::X5);
        const auto X6  = static_cast<size_t>(Pss1aInternalVariables::X6);
        const auto VSS = static_cast<size_t>(Pss1aInternalVariables::VSS);

        const auto INPUT = static_cast<size_t>(Pss1aExternalVariables::INPUT);
        const auto VCT   = static_cast<size_t>(Pss1aExternalVariables::VCT);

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
        const ScalarT vct   = ws[VCT];

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);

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
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Pss1a<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Pss1a");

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
                      { return y_.getData()[static_cast<size_t>(Pss1aInternalVariables::VSS)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Pss1a<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Pss1a: T2, T4, T5, and T6 below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Pss1a<scalar_type, index_type>::setDerivedParameters()
      {
        if (T2_ < TIME_CONSTANT_MINIMUM || T4_ < TIME_CONSTANT_MINIMUM || T5_ < TIME_CONSTANT_MINIMUM || T6_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        T2_ = std::max(T2_, TIME_CONSTANT_MINIMUM);
        T4_ = std::max(T4_, TIME_CONSTANT_MINIMUM);
        T5_ = std::max(T5_, TIME_CONSTANT_MINIMUM);
        T6_ = std::max(T6_, TIME_CONSTANT_MINIMUM);

        wo_on_ = static_cast<RealT>(T5_ > TIME_CONSTANT_MINIMUM);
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

      template <typename scalar_type, typename index_type>
      scalar_type& Pss1a<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Pss1a<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
