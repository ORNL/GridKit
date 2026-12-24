/**
 * @file Oel1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the OEL1 limiter model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/OEL1/Oel1.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/OEL1/Oel1Data.hpp>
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
       * @brief Construct a OEL1 limiter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Oel1<scalar_type, index_type>::Oel1(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Oel1InternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Oel1<scalar_type, index_type>::~Oel1()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Oel1<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Oel1<scalar_type, index_type>::allocate()
      {
        const auto VOEL  = static_cast<size_t>(Oel1InternalVariables::VOEL);
        const auto VHARD = static_cast<size_t>(Oel1InternalVariables::VHARD);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<Oel1ExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Oel1SignalOutputs::voel>())
        {
          port.link(&y[VOEL], &(this->getVariableIndex(static_cast<IdxT>(VOEL))));
        }
        if (auto port = ports_.out.template get<Oel1SignalOutputs::vhard>())
        {
          port.link(&y[VHARD], &(this->getVariableIndex(static_cast<IdxT>(VHARD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the OEL1 configuration
       *
       * Operating-point feasibility is checked by initialize().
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

        auto check_attached_signal = [&]<Oel1SignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Oel1SignalInputs::ifd>("ifd");
        check_attached_signal.template operator()<Oel1SignalInputs::efd>("efd");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the input signals
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Oel1<scalar_type, index_type>::initialize()
      {
        const auto XT    = static_cast<size_t>(Oel1InternalVariables::XT);
        const auto VOEL  = static_cast<size_t>(Oel1InternalVariables::VOEL);
        const auto VHARD = static_cast<size_t>(Oel1InternalVariables::VHARD);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Oel1: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        if (auto port = ports_.in.template get<Oel1SignalInputs::ifd>())
        {
          ifd_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Oel1SignalInputs::efd>())
        {
          efd_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT ifd = static_cast<RealT>(ifd_set_);
        const RealT efd = static_cast<RealT>(efd_set_);

        ret = std::isfinite(ifd) && std::isfinite(efd);
        if (!ret)
        {
          Log::error() << "Oel1: initial values must be finite\n";
          return 1;
        }

        const RealT uf = (ONE<RealT> - efd_in_) * ifd + efd_in_ * efd;

        ret = uf < Ifdset_;
        if (!ret)
        {
          Log::error() << "Oel1: initial field signal is at or above the pickup level\n";
          return 1;
        }

        const RealT xt    = ZERO<RealT>;
        const RealT voel  = ZERO<RealT>;
        const RealT vhard = Vopen_ + act_on_ * Math::above(ifd, Ifdmax_) * (Ihard_ - Vopen_);

        y[XT]    = xt;
        y[VOEL]  = voel;
        y[VHARD] = vhard;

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
        const auto XT    = static_cast<size_t>(Oel1InternalVariables::XT);
        const auto VOEL  = static_cast<size_t>(Oel1InternalVariables::VOEL);
        const auto VHARD = static_cast<size_t>(Oel1InternalVariables::VHARD);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XT]    = true;
        tag_[VOEL]  = true;
        tag_[VHARD] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Oel1<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Oel1<scalar_type, index_type>::setSignalIndices()
      {
        const auto IFD = static_cast<size_t>(Oel1ExternalVariables::IFD);
        const auto EFD = static_cast<size_t>(Oel1ExternalVariables::EFD);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Oel1SignalInputs::ifd>())
        {
          ws_indices_[IFD] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Oel1SignalInputs::efd>())
        {
          ws_indices_[EFD] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Oel1<scalar_type, index_type>::evaluateResidual()
      {
        const auto IFD = static_cast<size_t>(Oel1ExternalVariables::IFD);
        const auto EFD = static_cast<size_t>(Oel1ExternalVariables::EFD);

        auto* ws = ws_.getData();

        ws[IFD] = ifd_set_;
        ws[EFD] = efd_set_;

        if (auto port = ports_.in.template get<Oel1SignalInputs::ifd>())
        {
          ws[IFD] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Oel1SignalInputs::efd>())
        {
          ws[EFD] = port.readSignal();
        }

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();

        evaluateInternalResidual(y, yp, nullptr, ws, f);
        f_.setDataUpdated();

        return 0;
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Oel1<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Oel1<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto XT    = static_cast<size_t>(Oel1InternalVariables::XT);
        const auto VOEL  = static_cast<size_t>(Oel1InternalVariables::VOEL);
        const auto VHARD = static_cast<size_t>(Oel1InternalVariables::VHARD);

        const auto IFD = static_cast<size_t>(Oel1ExternalVariables::IFD);
        const auto EFD = static_cast<size_t>(Oel1ExternalVariables::EFD);

        const ScalarT xt    = y[XT];
        const ScalarT voel  = y[VOEL];
        const ScalarT vhard = y[VHARD];

        const ScalarT xt_dot    = yp[XT];
        const ScalarT voel_dot  = yp[VOEL];
        const ScalarT vhard_dot = yp[VHARD];

        const ScalarT ifd = ws[IFD];
        const ScalarT efd = ws[EFD];

        const ScalarT uf      = (ONE<RealT> - efd_in_) * ifd + efd_in_ * efd;
        const ScalarT up      = GI_ * Math::ramp(uf - Ifdset_) + GD_ * Math::above(uf, Ifdset_);
        const ScalarT us      = static_cast<RealT>(15.0) * (uf - Ireset_);
        const ScalarT over    = Math::sigmoid(us);
        const ScalarT xs      = static_cast<RealT>(15.0) * (xt - ONE<RealT>);
        const ScalarT expired = act_on_ * Math::sigmoid(xs);
        const ScalarT sh      = act_on_ * Math::above(ifd, Ifdmax_);
        const ScalarT sc      = cont_on_ * expired;

        f[XT]    = -xt_dot + sharpAntiwindup(xt, up - (ONE<RealT> - over) * xt / Treset_, -ONE<RealT>, static_cast<RealT>(1.05));
        f[VOEL]  = -voel_dot + expired * (GF_ * (RunBack_ - voel) - GR_ * over);
        f[VHARD] = -vhard_dot + (Vopen_ + sc * (Ifcont_ - Vopen_) + (ONE<RealT> - sc) * sh * (Ihard_ - Vopen_) - vhard) / Thard_;

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Smooth anti-windup derivative with a narrow transition
       *
       * Same rule as Math::antiwindup() on arguments scaled by 15.
       *
       * @param[in] x Limited state or output.
       * @param[in] f Unconstrained derivative of @p x.
       * @param[in] lower Lower limit.
       * @param[in] upper Upper limit.
       * @return Anti-windup-limited derivative.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Oel1<scalar_type, index_type>::sharpAntiwindup(ScalarT x, ScalarT f, RealT lower, RealT upper)
      {
        const RealT   sharp = static_cast<RealT>(15.0);
        const ScalarT xs    = sharp * x;
        const ScalarT fs    = sharp * f;
        return Math::antiwindup(xs, fs, sharp * lower, sharp * upper) / sharp;
      }

      /**
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Oel1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Oel1");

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
                      { return y_.getData()[static_cast<size_t>(Oel1InternalVariables::VOEL)]; });
        monitor_->set(Variable::vhard, [this]
                      { return y_.getData()[static_cast<size_t>(Oel1InternalVariables::VHARD)]; });
        monitor_->set(Variable::timer, [this]
                      { return y_.getData()[static_cast<size_t>(Oel1InternalVariables::XT)]; });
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
