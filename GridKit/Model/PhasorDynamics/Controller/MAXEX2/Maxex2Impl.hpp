/**
 * @file Maxex2Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the MAXEX2 limiter model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/MAXEX2/Maxex2.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/MAXEX2/Maxex2Data.hpp>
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
       * @brief Construct a MAXEX2 limiter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Maxex2<scalar_type, index_type>::Maxex2(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Maxex2InternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Maxex2<scalar_type, index_type>::~Maxex2()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Maxex2<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Maxex2<scalar_type, index_type>::allocate()
      {
        const auto VOEL = static_cast<size_t>(Maxex2InternalVariables::VOEL);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<Maxex2ExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Maxex2SignalOutputs::voel>())
        {
          port.link(&y[VOEL], &(this->getVariableIndex(static_cast<IdxT>(VOEL))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the MAXEX2 configuration
       *
       * Operating-point feasibility is checked by initialize().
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

        auto check_attached_signal = [&]<Maxex2SignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Maxex2SignalInputs::efd>("efd");
        check_attached_signal.template operator()<Maxex2SignalInputs::ifd>("ifd");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the input signals
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Maxex2<scalar_type, index_type>::initialize()
      {
        const auto VOEL = static_cast<size_t>(Maxex2InternalVariables::VOEL);
        const auto XT   = static_cast<size_t>(Maxex2InternalVariables::XT);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Maxex2: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        if (auto port = ports_.in.template get<Maxex2SignalInputs::efd>())
        {
          efd_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Maxex2SignalInputs::ifd>())
        {
          ifd_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT efd = static_cast<RealT>(efd_set_);
        const RealT ifd = static_cast<RealT>(ifd_set_);

        ret = std::isfinite(efd) && std::isfinite(ifd);
        if (!ret)
        {
          Log::error() << "Maxex2: initial values must be finite\n";
          return 1;
        }

        const RealT uf     = ((ONE<RealT> - ifd_on_) * efd + ifd_on_ * ifd) / FieldRated_;
        const RealT tallow = Time1_ + Math::linseg(uf, Field1_, Field2_, Time2_ - Time1_) + Math::linseg(uf, Field2_, Field3_, Time3_ - Time2_);
        const RealT over   = Math::above(uf, Field1_);
        const RealT xt     = over * Time1_ / (tallow * (ONE<RealT> - over));

        ret = xt < HALF<RealT>;
        if (!ret)
        {
          Log::error() << "Maxex2: initial field exceeds the first point of the characteristic\n";
          return 1;
        }

        const RealT voel = ZERO<RealT>;

        y[VOEL] = voel;
        y[XT]   = xt;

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
        const auto VOEL = static_cast<size_t>(Maxex2InternalVariables::VOEL);
        const auto XT   = static_cast<size_t>(Maxex2InternalVariables::XT);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VOEL] = true;
        tag_[XT]   = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Maxex2<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Maxex2<scalar_type, index_type>::setSignalIndices()
      {
        const auto EFD = static_cast<size_t>(Maxex2ExternalVariables::EFD);
        const auto IFD = static_cast<size_t>(Maxex2ExternalVariables::IFD);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Maxex2SignalInputs::efd>())
        {
          ws_indices_[EFD] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Maxex2SignalInputs::ifd>())
        {
          ws_indices_[IFD] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Maxex2<scalar_type, index_type>::evaluateResidual()
      {
        const auto EFD = static_cast<size_t>(Maxex2ExternalVariables::EFD);
        const auto IFD = static_cast<size_t>(Maxex2ExternalVariables::IFD);

        auto* ws = ws_.getData();

        ws[EFD] = efd_set_;
        ws[IFD] = ifd_set_;

        if (auto port = ports_.in.template get<Maxex2SignalInputs::efd>())
        {
          ws[EFD] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Maxex2SignalInputs::ifd>())
        {
          ws[IFD] = port.readSignal();
        }

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();

        evaluateInternalResidual(y, yp, nullptr, ws, f);
        f_.setDataUpdated();

        return 0;
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Maxex2<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Maxex2<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto VOEL = static_cast<size_t>(Maxex2InternalVariables::VOEL);
        const auto XT   = static_cast<size_t>(Maxex2InternalVariables::XT);

        const auto EFD = static_cast<size_t>(Maxex2ExternalVariables::EFD);
        const auto IFD = static_cast<size_t>(Maxex2ExternalVariables::IFD);

        const ScalarT voel = y[VOEL];
        const ScalarT xt   = y[XT];

        const ScalarT voel_dot = yp[VOEL];
        const ScalarT xt_dot   = yp[XT];

        const ScalarT efd = ws[EFD];
        const ScalarT ifd = ws[IFD];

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
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Maxex2<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Maxex2");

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
                      { return y_.getData()[static_cast<size_t>(Maxex2InternalVariables::VOEL)]; });
        monitor_->set(Variable::timer, [this]
                      { return y_.getData()[static_cast<size_t>(Maxex2InternalVariables::XT)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Maxex2<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Maxex2: Time1, Time2, and Time3 below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Maxex2<scalar_type, index_type>::setDerivedParameters()
      {
        if (Time1_ < TIME_CONSTANT_MINIMUM || Time2_ < TIME_CONSTANT_MINIMUM || Time3_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Time1_ = std::max(Time1_, TIME_CONSTANT_MINIMUM);
        Time2_ = std::max(Time2_, TIME_CONSTANT_MINIMUM);
        Time3_ = std::max(Time3_, TIME_CONSTANT_MINIMUM);

        if (EorIField_)
        {
          ifd_on_ = ONE<RealT>;
        }
      }
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
