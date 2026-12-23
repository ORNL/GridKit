/**
 * @file Oel3cImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the OEL3C limiter model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/OEL3C/Oel3c.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/OEL3C/Oel3cData.hpp>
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
       * @brief Construct a OEL3C limiter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Oel3c<scalar_type, index_type>::Oel3c(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Oel3cInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Oel3c<scalar_type, index_type>::~Oel3c()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Oel3c<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Oel3c<scalar_type, index_type>::allocate()
      {
        const auto VOEL = static_cast<size_t>(Oel3cInternalVariables::VOEL);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<Oel3cExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Oel3cSignalOutputs::voel>())
        {
          port.link(&y[VOEL], &(this->getVariableIndex(static_cast<IdxT>(VOEL))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the OEL3C configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Oel3c<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Oel3c");

        checks.check(OELInput_ >= static_cast<IdxT>(0) && OELInput_ <= static_cast<IdxT>(2), "OELInput must be 0, 1, or 2");
        checks.check(K1_ >= static_cast<IdxT>(1) && K1_ <= static_cast<IdxT>(4), "K1 must be 1, 2, 3, or 4");
        checks.check(ITFpu_ > ZERO<RealT> && Kscale_ > ZERO<RealT> && Koel_ > ZERO<RealT>, "ITFpu, Kscale, and Koel must be positive");
        checks.check(VOELmin1_ < ZERO<RealT> && VOELmin2_ < ZERO<RealT>, "VOELmin1 and VOELmin2 must be negative");
        checks.check(OELInput_ != static_cast<IdxT>(0) || ports_.in.template get<Oel3cSignalInputs::ifd>().connected(), "ifd signal is required when OELInput is 0");
        checks.check(OELInput_ != static_cast<IdxT>(1) || ports_.in.template get<Oel3cSignalInputs::efd>().connected(), "efd signal is required when OELInput is 1");
        checks.check(OELInput_ != static_cast<IdxT>(2) || ports_.in.template get<Oel3cSignalInputs::vfe>().connected(), "vfe signal is required when OELInput is 2");
        checks.check(ports_.out.template get<Oel3cSignalOutputs::voel>().connected(), "voel output signal must be assigned");

        auto check_attached_signal = [&]<Oel3cSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Oel3cSignalInputs::ifd>("ifd");
        check_attached_signal.template operator()<Oel3cSignalInputs::efd>("efd");
        check_attached_signal.template operator()<Oel3cSignalInputs::vfe>("vfe");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the input signals
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Oel3c<scalar_type, index_type>::initialize()
      {
        const auto XTF   = static_cast<size_t>(Oel3cInternalVariables::XTF);
        const auto VIOEL = static_cast<size_t>(Oel3cInternalVariables::VIOEL);
        const auto EF    = static_cast<size_t>(Oel3cInternalVariables::EF);
        const auto VOEL  = static_cast<size_t>(Oel3cInternalVariables::VOEL);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Oel3c: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        if (auto port = ports_.in.template get<Oel3cSignalInputs::ifd>())
        {
          ifd_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Oel3cSignalInputs::efd>())
        {
          efd_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Oel3cSignalInputs::vfe>())
        {
          vfe_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT ifd = static_cast<RealT>(ifd_set_);
        const RealT efd = static_cast<RealT>(efd_set_);
        const RealT vfe = static_cast<RealT>(vfe_set_);

        ret = std::isfinite(ifd) && std::isfinite(efd) && std::isfinite(vfe);
        if (!ret)
        {
          Log::error() << "Oel3c: initial values must be finite\n";
          return 1;
        }

        const RealT xtf = Kscale_ * (ifd_on_ * ifd + efd_on_ * efd + vfe_on_ * vfe);
        const RealT ef  = Koel_ * static_cast<RealT>(powerK1(static_cast<ScalarT>(ITFpu_)) - powerK1(static_cast<ScalarT>(xtf)));

        ret = ef > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Oel3c: initial field signal is at or above the pickup level\n";
          return 1;
        }

        // Distance beyond a limit at which the smooth limiter is closed to rounding
        const RealT closed = static_cast<RealT>(36.0) / Math::MU<RealT>;
        const RealT vioel  = VOELmax1_ + closed;
        const RealT vi     = vioel + cap_on_ * (Math::min(vioel, VOELmax1_) - vioel);
        const RealT voel   = Math::clamp(vi, VOELmin2_, VOELmax2_);

        y[XTF]   = xtf;
        y[VIOEL] = vioel;
        y[EF]    = ef;
        y[VOEL]  = voel;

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
      int Oel3c<scalar_type, index_type>::tagDifferentiable()
      {
        const auto XTF   = static_cast<size_t>(Oel3cInternalVariables::XTF);
        const auto VIOEL = static_cast<size_t>(Oel3cInternalVariables::VIOEL);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XTF]   = true;
        tag_[VIOEL] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Oel3c<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Oel3c<scalar_type, index_type>::setSignalIndices()
      {
        const auto IFD = static_cast<size_t>(Oel3cExternalVariables::IFD);
        const auto EFD = static_cast<size_t>(Oel3cExternalVariables::EFD);
        const auto VFE = static_cast<size_t>(Oel3cExternalVariables::VFE);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Oel3cSignalInputs::ifd>())
        {
          ws_indices_[IFD] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Oel3cSignalInputs::efd>())
        {
          ws_indices_[EFD] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Oel3cSignalInputs::vfe>())
        {
          ws_indices_[VFE] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Oel3c<scalar_type, index_type>::evaluateResidual()
      {
        const auto IFD = static_cast<size_t>(Oel3cExternalVariables::IFD);
        const auto EFD = static_cast<size_t>(Oel3cExternalVariables::EFD);
        const auto VFE = static_cast<size_t>(Oel3cExternalVariables::VFE);

        auto* ws = ws_.getData();

        ws[IFD] = ifd_set_;
        ws[EFD] = efd_set_;
        ws[VFE] = vfe_set_;

        if (auto port = ports_.in.template get<Oel3cSignalInputs::ifd>())
        {
          ws[IFD] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Oel3cSignalInputs::efd>())
        {
          ws[EFD] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Oel3cSignalInputs::vfe>())
        {
          ws[VFE] = port.readSignal();
        }

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();

        evaluateInternalResidual(y, yp, nullptr, ws, f);
        f_.setDataUpdated();

        return 0;
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Oel3c<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Oel3c<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto XTF   = static_cast<size_t>(Oel3cInternalVariables::XTF);
        const auto VIOEL = static_cast<size_t>(Oel3cInternalVariables::VIOEL);
        const auto EF    = static_cast<size_t>(Oel3cInternalVariables::EF);
        const auto VOEL  = static_cast<size_t>(Oel3cInternalVariables::VOEL);

        const auto IFD = static_cast<size_t>(Oel3cExternalVariables::IFD);
        const auto EFD = static_cast<size_t>(Oel3cExternalVariables::EFD);
        const auto VFE = static_cast<size_t>(Oel3cExternalVariables::VFE);

        const ScalarT xtf   = y[XTF];
        const ScalarT vioel = y[VIOEL];
        const ScalarT ef    = y[EF];
        const ScalarT voel  = y[VOEL];

        const ScalarT xtf_dot   = yp[XTF];
        const ScalarT vioel_dot = yp[VIOEL];

        const ScalarT ifd = ws[IFD];
        const ScalarT efd = ws[EFD];
        const ScalarT vfe = ws[VFE];

        const ScalarT uf  = ifd_on_ * ifd + efd_on_ * efd + vfe_on_ * vfe;
        const ScalarT sw1 = Math::below(vioel, ZERO<RealT>);
        const ScalarT vi  = vioel + cap_on_ * (Math::min(vioel, VOELmax1_) - vioel);

        f[XTF]   = -xtf_dot + (Kscale_ * uf - xtf) / TF_;
        f[VIOEL] = -vioel_dot + Math::antiwindup(vioel, ef, VOELmin1_, VOELmax1_) / Toel_;
        f[EF]    = -ef + Koel_ * (powerK1(static_cast<ScalarT>(ITFpu_)) - powerK1(xtf));
        f[VOEL]  = -voel + Math::clamp(vi + KPoel_ * sw1 * ef, VOELmin2_, VOELmax2_);

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Raise a signal to the integer exponent K1
       *
       * @param[in] u Signal.
       * @return Signal to the power K1.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Oel3c<scalar_type, index_type>::powerK1(ScalarT u) const
      {
        const ScalarT du = u - ONE<RealT>;
        return u * (ONE<RealT> + k2_ * du) * (ONE<RealT> + k3_ * du) * (ONE<RealT> + k4_ * du);
      }

      /**
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Oel3c<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Oel3c");

        OELInput_ = reader.readInteger(Params::OELInput).value_or(OELInput_);
        ITFpu_    = reader.readReal(Params::ITFpu).value_or(ITFpu_);
        Kscale_   = reader.readReal(Params::Kscale).value_or(Kscale_);
        TF_       = reader.readNonNegative(Params::TF).value_or(TF_);
        K1_       = reader.readInteger(Params::K1).value_or(K1_);
        Koel_     = reader.readReal(Params::Koel).value_or(Koel_);
        Toel_     = reader.readNonNegative(Params::Toel).value_or(Toel_);
        KPoel_    = reader.readNonNegative(Params::KPoel).value_or(KPoel_);
        VOELmax1_ = reader.readNonNegative(Params::VOELmax1).value_or(VOELmax1_);
        VOELmin1_ = reader.readReal(Params::VOELmin1).value_or(VOELmin1_);
        VOELmax2_ = reader.readNonNegative(Params::VOELmax2).value_or(VOELmax2_);
        VOELmin2_ = reader.readReal(Params::VOELmin2).value_or(VOELmin2_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Oel3c<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::voel, [this]
                      { return y_.getData()[static_cast<size_t>(Oel3cInternalVariables::VOEL)]; });
        monitor_->set(Variable::vioel, [this]
                      { return y_.getData()[static_cast<size_t>(Oel3cInternalVariables::VIOEL)]; });
        monitor_->set(Variable::ef, [this]
                      { return y_.getData()[static_cast<size_t>(Oel3cInternalVariables::EF)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Oel3c<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Oel3c: TF and Toel below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Oel3c<scalar_type, index_type>::setDerivedParameters()
      {
        if (TF_ < TIME_CONSTANT_MINIMUM || Toel_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        TF_   = std::max(TF_, TIME_CONSTANT_MINIMUM);
        Toel_ = std::max(Toel_, TIME_CONSTANT_MINIMUM);

        if (OELInput_ == static_cast<IdxT>(0))
        {
          ifd_on_ = ONE<RealT>;
        }
        if (OELInput_ == static_cast<IdxT>(1))
        {
          efd_on_ = ONE<RealT>;
        }
        if (OELInput_ == static_cast<IdxT>(2))
        {
          vfe_on_ = ONE<RealT>;
        }
        if (K1_ >= static_cast<IdxT>(2))
        {
          k2_ = ONE<RealT>;
        }
        if (K1_ >= static_cast<IdxT>(3))
        {
          k3_ = ONE<RealT>;
        }
        if (K1_ >= static_cast<IdxT>(4))
        {
          k4_ = ONE<RealT>;
        }
        if (VOELmax1_ < VOELmax2_)
        {
          cap_on_ = ONE<RealT>;
        }
      }
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
