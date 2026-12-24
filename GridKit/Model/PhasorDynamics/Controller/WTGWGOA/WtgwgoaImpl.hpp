/**
 * @file WtgwgoaImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the WTGWGOA controller model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WTGWGOA/Wtgwgoa.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WTGWGOA/WtgwgoaData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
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
       * @brief Construct a WTGWGOA controller from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Wtgwgoa<scalar_type, index_type>::Wtgwgoa(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<WtgwgoaInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Wtgwgoa<scalar_type, index_type>::~Wtgwgoa()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Wtgwgoa<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Wtgwgoa<scalar_type, index_type>::allocate()
      {
        const auto PREF = static_cast<size_t>(WtgwgoaInternalVariables::PREF);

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

        const auto signal_size = Utilities::enum_size<WtgwgoaExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<WtgwgoaSignalOutputs::pref>())
        {
          port.link(&y[PREF], &(this->getVariableIndex(static_cast<IdxT>(PREF))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the WTGWGOA configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Wtgwgoa<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Wtgwgoa");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Vwgo_ > ZERO<RealT>, "Vwgo must be positive");
        checks.check(rpw1_ > ZERO<RealT> && rpw2_ > ZERO<RealT>, "rpw1 and rpw2 must be positive");
        checks.check(Pwgo2_ >= Pwgo1_, "Pwgo2 must be at least Pwgo1");
        checks.check(ports_.out.template get<WtgwgoaSignalOutputs::pref>().connected(), "pref output signal must be assigned");

        auto check_attached_signal = [&]<WtgwgoaSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<WtgwgoaSignalInputs::pref0>("pref0");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Wtgwgoa<scalar_type, index_type>::initialize()
      {
        const auto VTF  = static_cast<size_t>(WtgwgoaInternalVariables::VTF);
        const auto XT   = static_cast<size_t>(WtgwgoaInternalVariables::XT);
        const auto PW   = static_cast<size_t>(WtgwgoaInternalVariables::PW);
        const auto PREF = static_cast<size_t>(WtgwgoaInternalVariables::PREF);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Wtgwgoa: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT pref = static_cast<RealT>(y[PREF]);
        const RealT ec   = static_cast<RealT>(std::sqrt(Vr() * Vr() + Vi() * Vi()));

        ret = std::isfinite(pref) && std::isfinite(ec);
        if (!ret)
        {
          Log::error() << "Wtgwgoa: initial values must be finite\n";
          return 1;
        }

        ret = ec > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Wtgwgoa: initial bus voltage must be nonzero\n";
          return 1;
        }

        const RealT vtf = ec;
        const RealT low = Math::sigmoid(sharp_ * (Vwgo_ - vtf));
        const RealT rec = Math::sigmoid(sharp_ * (vtf - Vwgo_ - eps_));

        ret = low < static_cast<RealT>(1.0e-9);
        if (!ret)
        {
          Log::error() << "Wtgwgoa: initial voltage is at or below Vwgo\n";
          return 1;
        }

        const RealT xt = Trest_ + Tau_ * rec;
        const RealT pw = Pend_;

        ret = this->toComponentBase(pref) < Pwgo2_ + static_cast<RealT>(5.0);
        if (!ret)
        {
          Log::error() << "Wtgwgoa: initial power reference is out of range\n";
          return 1;
        }

        y[VTF] = vtf;
        y[XT]  = xt;
        y[PW]  = pw;

        pref0_set_ = this->toSystemBase(this->toComponentBase(pref));
        if (auto port = ports_.in.template get<WtgwgoaSignalInputs::pref0>())
        {
          port.writeValue(pref0_set_);
        }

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
      int Wtgwgoa<scalar_type, index_type>::tagDifferentiable()
      {
        const auto VTF = static_cast<size_t>(WtgwgoaInternalVariables::VTF);
        const auto XT  = static_cast<size_t>(WtgwgoaInternalVariables::XT);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VTF] = true;
        tag_[XT]  = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Wtgwgoa<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Wtgwgoa<scalar_type, index_type>::setSignalIndices()
      {
        const auto PREF0 = static_cast<size_t>(WtgwgoaExternalVariables::PREF0);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<WtgwgoaSignalInputs::pref0>())
        {
          ws_indices_[PREF0] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Wtgwgoa<scalar_type, index_type>::evaluateResidual()
      {
        const auto PREF0 = static_cast<size_t>(WtgwgoaExternalVariables::PREF0);

        auto* ws = ws_.getData();

        ws[PREF0] = pref0_set_;

        if (auto port = ports_.in.template get<WtgwgoaSignalInputs::pref0>())
        {
          ws[PREF0] = port.readSignal();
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
      const Model::VariableMonitorBase* Wtgwgoa<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Wtgwgoa<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto VTF  = static_cast<size_t>(WtgwgoaInternalVariables::VTF);
        const auto XT   = static_cast<size_t>(WtgwgoaInternalVariables::XT);
        const auto PW   = static_cast<size_t>(WtgwgoaInternalVariables::PW);
        const auto PREF = static_cast<size_t>(WtgwgoaInternalVariables::PREF);

        const auto PREF0 = static_cast<size_t>(WtgwgoaExternalVariables::PREF0);

        const ScalarT vtf  = y[VTF];
        const ScalarT xt   = y[XT];
        const ScalarT pw   = y[PW];
        const ScalarT pref = y[PREF];

        const ScalarT vtf_dot = yp[VTF];
        const ScalarT xt_dot  = yp[XT];

        const ScalarT pref0 = this->toComponentBase(ws[PREF0]);

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);

        const ScalarT low  = Math::sigmoid(sharp_ * (Vwgo_ - vtf));
        const ScalarT rec  = Math::sigmoid(sharp_ * (vtf - Vwgo_ - eps_));
        const ScalarT done = Math::sigmoid(pw - pref0);

        f[VTF]  = -vtf_dot + (ec - vtf) / Tfltr_;
        f[XT]   = -xt_dot + (ONE<RealT> - low) * (rec + done * (Trest_ - xt) / Tau_) - low * xt / Tau_;
        f[PW]   = -pw + Pwgo1_ + (ONE<RealT> - low) * (rpw1_ * (Math::ramp(xt) - Math::ramp(xt - T1_)) + rpw2_ * (Math::ramp(xt - T2_) - Math::ramp(xt - Tend_)));
        f[PREF] = -this->toComponentBase(pref) + Math::min(pw, pref0);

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
      void Wtgwgoa<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Wtgwgoa");

        mva_   = reader.readReal(Params::mva).value_or(mva_);
        Vwgo_  = reader.readReal(Params::Vwgo).value_or(Vwgo_);
        Pwgo1_ = reader.readNonNegative(Params::Pwgo1).value_or(Pwgo1_);
        rpw1_  = reader.readReal(Params::rpw1).value_or(rpw1_);
        Pwgo2_ = reader.readNonNegative(Params::Pwgo2).value_or(Pwgo2_);
        rpw2_  = reader.readReal(Params::rpw2).value_or(rpw2_);
        Thold_ = reader.readNonNegative(Params::Thold).value_or(Thold_);
        eps_   = reader.readNonNegative(Params::eps).value_or(eps_);
        Tfltr_ = reader.readNonNegative(Params::Tfltr).value_or(Tfltr_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Wtgwgoa<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pref, [this]
                      { return y_.getData()[static_cast<size_t>(WtgwgoaInternalVariables::PREF)]; });
        monitor_->set(Variable::pwgo, [this]
                      { return y_.getData()[static_cast<size_t>(WtgwgoaInternalVariables::PW)]; });
        monitor_->set(Variable::vtfilt, [this]
                      { return y_.getData()[static_cast<size_t>(WtgwgoaInternalVariables::VTF)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Wtgwgoa<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Wtgwgoa: Tfltr below " << TIME_CONSTANT_MINIMUM << " s is raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Wtgwgoa<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tfltr_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tfltr_ = std::max(Tfltr_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        T1_    = (Pwgo2_ - Pwgo1_) / rpw1_;
        T2_    = T1_ + Thold_;
        Pend_  = Pwgo2_ + static_cast<RealT>(10.0);
        Tend_  = T2_ + static_cast<RealT>(10.0) / rpw2_;
        Trest_ = Tend_ + static_cast<RealT>(0.2);
        Tau_   = static_cast<RealT>(5.0e-3);
        sharp_ = static_cast<RealT>(15.0);
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Wtgwgoa<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Wtgwgoa<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
