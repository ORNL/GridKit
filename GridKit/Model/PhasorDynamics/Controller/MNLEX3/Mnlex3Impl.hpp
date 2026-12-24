/**
 * @file Mnlex3Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the MNLEX3 limiter model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/MNLEX3/Mnlex3.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/MNLEX3/Mnlex3Data.hpp>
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
       * @brief Construct a MNLEX3 limiter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Mnlex3<scalar_type, index_type>::Mnlex3(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Mnlex3InternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Mnlex3<scalar_type, index_type>::~Mnlex3()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Mnlex3<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Mnlex3<scalar_type, index_type>::allocate()
      {
        const auto VUEL = static_cast<size_t>(Mnlex3InternalVariables::VUEL);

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

        const auto signal_size = Utilities::enum_size<Mnlex3ExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Mnlex3SignalOutputs::vuel>())
        {
          port.link(&y[VUEL], &(this->getVariableIndex(static_cast<IdxT>(VUEL))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the MNLEX3 configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Mnlex3<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Mnlex3");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Km_ > ZERO<RealT>, "Km must be positive");
        checks.check(Melmax_ > ZERO<RealT>, "Melmax must be positive");
        checks.check(Kf2_ == ZERO<RealT> || ports_.in.template get<Mnlex3SignalInputs::efd>().connected(), "efd signal is required when Kf2 is nonzero");
        checks.check(ports_.out.template get<Mnlex3SignalOutputs::vuel>().connected(), "vuel output signal must be assigned");
        checks.check(ports_.in.template get<Mnlex3SignalInputs::ir>().connected(), "ir input signal must be assigned");
        checks.check(ports_.in.template get<Mnlex3SignalInputs::ii>().connected(), "ii input signal must be assigned");

        auto check_attached_signal = [&]<Mnlex3SignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Mnlex3SignalInputs::ir>("ir");
        check_attached_signal.template operator()<Mnlex3SignalInputs::ii>("ii");
        check_attached_signal.template operator()<Mnlex3SignalInputs::efd>("efd");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the input signals
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Mnlex3<scalar_type, index_type>::initialize()
      {
        const auto XM   = static_cast<size_t>(Mnlex3InternalVariables::XM);
        const auto XF   = static_cast<size_t>(Mnlex3InternalVariables::XF);
        const auto EU   = static_cast<size_t>(Mnlex3InternalVariables::EU);
        const auto VUEL = static_cast<size_t>(Mnlex3InternalVariables::VUEL);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Mnlex3: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT vtr = static_cast<RealT>(Vr());
        const RealT vti = static_cast<RealT>(Vi());
        const RealT ec  = std::sqrt(vtr * vtr + vti * vti);

        if (auto port = ports_.in.template get<Mnlex3SignalInputs::ir>())
        {
          ir_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Mnlex3SignalInputs::ii>())
        {
          ii_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Mnlex3SignalInputs::efd>())
        {
          efd_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT ir  = this->toComponentBase(static_cast<RealT>(ir_set_));
        const RealT ii  = this->toComponentBase(static_cast<RealT>(ii_set_));
        const RealT efd = static_cast<RealT>(efd_set_);

        ret = std::isfinite(ec) && std::isfinite(ir) && std::isfinite(ii) && std::isfinite(efd);
        if (!ret)
        {
          Log::error() << "Mnlex3: initial values must be finite\n";
          return 1;
        }

        ret = ec > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Mnlex3: initial bus voltage must be nonzero\n";
          return 1;
        }

        const RealT ip     = (vtr * ir + vti * ii) / ec;
        const RealT iq     = (vti * ir - vtr * ii) / ec;
        const RealT eu     = Qo_ + B_ * ip - iq;
        // Distance beyond a limit at which the smooth limiter is closed to rounding
        const RealT closed = static_cast<RealT>(36.0) / Math::MU<RealT>;
        const RealT margin = closed * (ONE<RealT> + Tm_);
        RealT       state  = Km_ * eu;
        if (state < -margin)
        {
          state = -closed;
        }
        else if (state > Melmax_ + margin)
        {
          state = Melmax_ + closed;
        }
        const RealT xm   = state;
        const RealT xf   = efd;
        const RealT vuel = Math::clamp(xm, ZERO<RealT>, Melmax_);

        y[XM]   = xm;
        y[XF]   = xf;
        y[EU]   = eu;
        y[VUEL] = vuel;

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
      int Mnlex3<scalar_type, index_type>::tagDifferentiable()
      {
        const auto XM = static_cast<size_t>(Mnlex3InternalVariables::XM);
        const auto XF = static_cast<size_t>(Mnlex3InternalVariables::XF);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XM] = true;
        tag_[XF] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Mnlex3<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Mnlex3<scalar_type, index_type>::setSignalIndices()
      {
        const auto IR  = static_cast<size_t>(Mnlex3ExternalVariables::IR);
        const auto II  = static_cast<size_t>(Mnlex3ExternalVariables::II);
        const auto EFD = static_cast<size_t>(Mnlex3ExternalVariables::EFD);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Mnlex3SignalInputs::ir>())
        {
          ws_indices_[IR] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Mnlex3SignalInputs::ii>())
        {
          ws_indices_[II] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Mnlex3SignalInputs::efd>())
        {
          ws_indices_[EFD] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Mnlex3<scalar_type, index_type>::evaluateResidual()
      {
        const auto IR  = static_cast<size_t>(Mnlex3ExternalVariables::IR);
        const auto II  = static_cast<size_t>(Mnlex3ExternalVariables::II);
        const auto EFD = static_cast<size_t>(Mnlex3ExternalVariables::EFD);

        auto* ws = ws_.getData();

        ws[IR]  = ir_set_;
        ws[II]  = ii_set_;
        ws[EFD] = efd_set_;

        if (auto port = ports_.in.template get<Mnlex3SignalInputs::ir>())
        {
          ws[IR] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Mnlex3SignalInputs::ii>())
        {
          ws[II] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Mnlex3SignalInputs::efd>())
        {
          ws[EFD] = port.readSignal();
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
      const Model::VariableMonitorBase* Mnlex3<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Mnlex3<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto XM   = static_cast<size_t>(Mnlex3InternalVariables::XM);
        const auto XF   = static_cast<size_t>(Mnlex3InternalVariables::XF);
        const auto EU   = static_cast<size_t>(Mnlex3InternalVariables::EU);
        const auto VUEL = static_cast<size_t>(Mnlex3InternalVariables::VUEL);

        const auto IR  = static_cast<size_t>(Mnlex3ExternalVariables::IR);
        const auto II  = static_cast<size_t>(Mnlex3ExternalVariables::II);
        const auto EFD = static_cast<size_t>(Mnlex3ExternalVariables::EFD);

        const ScalarT xm   = y[XM];
        const ScalarT xf   = y[XF];
        const ScalarT eu   = y[EU];
        const ScalarT vuel = y[VUEL];

        const ScalarT xm_dot = yp[XM];
        const ScalarT xf_dot = yp[XF];

        const ScalarT ir  = this->toComponentBase(ws[IR]);
        const ScalarT ii  = this->toComponentBase(ws[II]);
        const ScalarT efd = ws[EFD];

        const ScalarT ec  = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);
        const ScalarT vtr = wb[0];
        const ScalarT vti = wb[1];

        const ScalarT ip = (vtr * ir + vti * ii) / ec;
        const ScalarT iq = (vti * ir - vtr * ii) / ec;
        const ScalarT vf = Kf2_ / Tf2_ * (efd - xf);

        f[XM]   = -xm_dot + Math::antiwindup(xm, (Km_ * (eu - vf) - xm) / Tm_, ZERO<RealT>, Melmax_);
        f[XF]   = -xf_dot + (efd - xf) / Tf2_;
        f[EU]   = -eu + Qo_ + B_ * ip - iq;
        f[VUEL] = -vuel + Math::clamp(xm, ZERO<RealT>, Melmax_);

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
      void Mnlex3<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Mnlex3");

        mva_    = reader.readReal(Params::mva).value_or(mva_);
        Kf2_    = reader.readNonNegative(Params::Kf2).value_or(Kf2_);
        Tf2_    = reader.readNonNegative(Params::Tf2).value_or(Tf2_);
        Km_     = reader.readReal(Params::Km).value_or(Km_);
        Tm_     = reader.readNonNegative(Params::Tm).value_or(Tm_);
        Melmax_ = reader.readReal(Params::Melmax).value_or(Melmax_);
        Qo_     = reader.readReal(Params::Qo).value_or(Qo_);
        B_      = reader.readReal(Params::B).value_or(B_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Mnlex3<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::vuel, [this]
                      { return y_.getData()[static_cast<size_t>(Mnlex3InternalVariables::VUEL)]; });
        monitor_->set(Variable::eu, [this]
                      { return y_.getData()[static_cast<size_t>(Mnlex3InternalVariables::EU)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Mnlex3<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Mnlex3: Tf2 and Tm below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Mnlex3<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tf2_ < TIME_CONSTANT_MINIMUM || Tm_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tf2_ = std::max(Tf2_, TIME_CONSTANT_MINIMUM);
        Tm_  = std::max(Tm_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Mnlex3<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Mnlex3<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
