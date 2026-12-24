/**
 * @file Ieet1aImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the IEET1A exciter model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/IEET1A/Ieet1a.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/IEET1A/Ieet1aData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Construct a IEET1A exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Ieet1a<scalar_type, index_type>::Ieet1a(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Ieet1aInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Ieet1a<scalar_type, index_type>::~Ieet1a()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Ieet1a<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Ieet1a<scalar_type, index_type>::allocate()
      {
        const auto EFD = static_cast<size_t>(Ieet1aInternalVariables::EFD);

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

        const auto signal_size = Utilities::enum_size<Ieet1aExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Ieet1aSignalOutputs::efd>())
        {
          port.link(&y[EFD], &(this->getVariableIndex(static_cast<IdxT>(EFD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the IEET1A configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Ieet1a<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Ieet1a");

        bus_ports_.verify(checks);

        checks.check(Ka_ > ZERO<RealT>, "Ka must be positive");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(Efdmin_ < Efdmax_, "Efdmin must be less than Efdmax");

        const bool sb_disabled = SE1_ == ZERO<RealT> && SE2_ == ZERO<RealT>;
        const bool sb_ordered  = (Efdmax_ > E1_ && SE2_ > SE1_) || (Efdmax_ < E1_ && SE2_ < SE1_);
        checks.check(SE1_ >= ZERO<RealT> && SE2_ >= ZERO<RealT>, "SE1 and SE2 must be non-negative");
        checks.check(sb_disabled || (E1_ > ZERO<RealT> && Efdmax_ > ZERO<RealT> && sb_ordered), "E1/Efdmax must be positive and ordered consistently with SE1/SE2");
        checks.check(ports_.out.template get<Ieet1aSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        auto check_attached_signal = [&]<Ieet1aSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Ieet1aSignalInputs::vref>("vref");
        check_attached_signal.template operator()<Ieet1aSignalInputs::vs>("vs");
        check_attached_signal.template operator()<Ieet1aSignalInputs::vuel>("vuel");
        check_attached_signal.template operator()<Ieet1aSignalInputs::voel>("voel");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Ieet1a<scalar_type, index_type>::initialize()
      {
        const auto EFDP = static_cast<size_t>(Ieet1aInternalVariables::EFDP);
        const auto VR   = static_cast<size_t>(Ieet1aInternalVariables::VR);
        const auto XF   = static_cast<size_t>(Ieet1aInternalVariables::XF);
        const auto EV   = static_cast<size_t>(Ieet1aInternalVariables::EV);
        const auto VFE  = static_cast<size_t>(Ieet1aInternalVariables::VFE);
        const auto EFD  = static_cast<size_t>(Ieet1aInternalVariables::EFD);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Ieet1a: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT efd = static_cast<RealT>(y[EFD]);
        const RealT ec  = static_cast<RealT>(std::sqrt(Vr() * Vr() + Vi() * Vi()));

        if (auto port = ports_.in.template get<Ieet1aSignalInputs::vs>())
        {
          vs_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Ieet1aSignalInputs::vuel>())
        {
          vuel_set_ = static_cast<RealT>(port.readSignal());
          vuel_on_  = ONE<RealT>;
        }

        if (auto port = ports_.in.template get<Ieet1aSignalInputs::voel>())
        {
          voel_set_ = static_cast<RealT>(port.readSignal());
          voel_on_  = ONE<RealT>;
        }

        const RealT vs   = static_cast<RealT>(vs_set_);
        const RealT vuel = static_cast<RealT>(vuel_set_);
        const RealT voel = static_cast<RealT>(voel_set_);

        ret = std::isfinite(efd) && std::isfinite(ec) && std::isfinite(vs) && std::isfinite(vuel) && std::isfinite(voel);
        if (!ret)
        {
          Log::error() << "Ieet1a: initial values must be finite\n";
          return 1;
        }

        ret = ec > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Ieet1a: initial bus voltage must be nonzero\n";
          return 1;
        }

        ret = efd > Efdmin_ && efd < Efdmax_;
        if (!ret)
        {
          Log::error() << "Ieet1a: initial field voltage is outside the limits\n";
          return 1;
        }

        const RealT efdp = inverseClamp(efd, Efdmin_, Efdmax_);

        ret = Ke_ != ZERO<RealT> || efdp > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Ieet1a: initial field voltage must be positive when Ke is zero\n";
          return 1;
        }

        const RealT saturation = SB_ * Math::qramp(efdp - SA_);
        Keff_                  = Ke_;
        if (Ke_ == ZERO<RealT>)
        {
          Keff_ = (Vrmax_ / static_cast<RealT>(10.0) - saturation) / efdp;
        }
        const RealT vfe = Keff_ * efdp + saturation;
        const RealT vr  = vfe;

        ret = vr >= Vrmin_ && vr <= Vrmax_;
        if (!ret)
        {
          Log::error() << "Ieet1a: initial voltage-regulator output is outside the limits\n";
          return 1;
        }

        const RealT ev = vr / Ka_;
        const RealT xf = vfe;

        y[EFDP] = efdp;
        y[VR]   = vr;
        y[XF]   = xf;
        y[EV]   = ev;
        y[VFE]  = vfe;

        vref_set_ = ev + ec - vs - vuel - voel;
        if (auto port = ports_.in.template get<Ieet1aSignalInputs::vref>())
        {
          port.writeValue(vref_set_);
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
      int Ieet1a<scalar_type, index_type>::tagDifferentiable()
      {
        const auto EFDP = static_cast<size_t>(Ieet1aInternalVariables::EFDP);
        const auto VR   = static_cast<size_t>(Ieet1aInternalVariables::VR);
        const auto XF   = static_cast<size_t>(Ieet1aInternalVariables::XF);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[EFDP] = true;
        tag_[VR]   = true;
        tag_[XF]   = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Ieet1a<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Ieet1a<scalar_type, index_type>::setSignalIndices()
      {
        const auto VREF = static_cast<size_t>(Ieet1aExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Ieet1aExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(Ieet1aExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(Ieet1aExternalVariables::VOEL);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Ieet1aSignalInputs::vref>())
        {
          ws_indices_[VREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ieet1aSignalInputs::vs>())
        {
          ws_indices_[VS] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ieet1aSignalInputs::vuel>())
        {
          ws_indices_[VUEL] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ieet1aSignalInputs::voel>())
        {
          ws_indices_[VOEL] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Ieet1a<scalar_type, index_type>::evaluateResidual()
      {
        const auto VREF = static_cast<size_t>(Ieet1aExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Ieet1aExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(Ieet1aExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(Ieet1aExternalVariables::VOEL);

        auto* ws = ws_.getData();

        ws[VREF] = vref_set_;
        ws[VS]   = vs_set_;
        ws[VUEL] = vuel_set_;
        ws[VOEL] = voel_set_;

        if (auto port = ports_.in.template get<Ieet1aSignalInputs::vref>())
        {
          ws[VREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ieet1aSignalInputs::vs>())
        {
          ws[VS] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ieet1aSignalInputs::vuel>())
        {
          ws[VUEL] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ieet1aSignalInputs::voel>())
        {
          ws[VOEL] = port.readSignal();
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
      const Model::VariableMonitorBase* Ieet1a<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Ieet1a<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto EFDP = static_cast<size_t>(Ieet1aInternalVariables::EFDP);
        const auto VR   = static_cast<size_t>(Ieet1aInternalVariables::VR);
        const auto XF   = static_cast<size_t>(Ieet1aInternalVariables::XF);
        const auto EV   = static_cast<size_t>(Ieet1aInternalVariables::EV);
        const auto VFE  = static_cast<size_t>(Ieet1aInternalVariables::VFE);
        const auto EFD  = static_cast<size_t>(Ieet1aInternalVariables::EFD);

        const auto VREF = static_cast<size_t>(Ieet1aExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Ieet1aExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(Ieet1aExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(Ieet1aExternalVariables::VOEL);

        const ScalarT efdp = y[EFDP];
        const ScalarT vr   = y[VR];
        const ScalarT xf   = y[XF];
        const ScalarT ev   = y[EV];
        const ScalarT vfe  = y[VFE];
        const ScalarT efd  = y[EFD];

        const ScalarT efdp_dot = yp[EFDP];
        const ScalarT vr_dot   = yp[VR];
        const ScalarT xf_dot   = yp[XF];

        const ScalarT vref = ws[VREF];
        const ScalarT vs   = ws[VS];
        const ScalarT vuel = ws[VUEL];
        const ScalarT voel = ws[VOEL];

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);

        const ScalarT vf = Kf_ / Tf_ * (vfe - xf);

        f[EFDP] = -efdp_dot + (vr - vfe) / Te_;
        f[VR]   = -vr_dot + Math::antiwindup(vr, (Ka_ * ev - vr) / Ta_, Vrmin_, Vrmax_);
        f[XF]   = -xf_dot + (vfe - xf) / Tf_;
        f[EV]   = -ev + vref + vs + vuel_on_ * vuel + voel_on_ * voel - ec - vf;
        f[VFE]  = -vfe + Keff_ * efdp + SB_ * Math::qramp(efdp - SA_);
        f[EFD]  = -efd + Math::clamp(efdp, Efdmin_, Efdmax_);

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Invert the smooth clamp strictly inside its limits
       *
       * Used only by initialize().
       *
       * @param[in] value Smooth-clamp output strictly between the limits.
       * @param[in] lower Lower limit.
       * @param[in] upper Upper limit.
       * @return Input whose smooth-clamp output equals @p value.
       */
      template <typename scalar_type, typename index_type>
      typename Ieet1a<scalar_type, index_type>::RealT Ieet1a<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
      {
        const RealT mu = Math::MU<RealT>;
        return value + (std::log(-std::expm1(-mu * (value - lower))) - std::log(-std::expm1(-mu * (upper - value)))) / mu;
      }

      /**
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Ieet1a<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Ieet1a");

        Ka_     = reader.readReal(Params::Ka).value_or(Ka_);
        Ta_     = reader.readNonNegative(Params::Ta).value_or(Ta_);
        Vrmax_  = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_  = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Ke_     = reader.readReal(Params::Ke).value_or(Ke_);
        Te_     = reader.readNonNegative(Params::Te).value_or(Te_);
        Kf_     = reader.readReal(Params::Kf).value_or(Kf_);
        Tf_     = reader.readNonNegative(Params::Tf).value_or(Tf_);
        Efdmin_ = reader.readReal(Params::Efdmin).value_or(Efdmin_);
        E1_     = reader.readReal(Params::E1).value_or(E1_);
        SE1_    = reader.readReal(Params::SE1).value_or(SE1_);
        Efdmax_ = reader.readReal(Params::Efdmax).value_or(Efdmax_);
        SE2_    = reader.readReal(Params::SE2).value_or(SE2_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Ieet1a<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[static_cast<size_t>(Ieet1aInternalVariables::EFD)]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[static_cast<size_t>(Ieet1aInternalVariables::VR)]; });
        monitor_->set(Variable::vfe, [this]
                      { return y_.getData()[static_cast<size_t>(Ieet1aInternalVariables::VFE)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Ieet1a<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Ieet1a: Ta, Te, and Tf below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Ieet1a<scalar_type, index_type>::setDerivedParameters()
      {
        if (Ta_ < TIME_CONSTANT_MINIMUM || Te_ < TIME_CONSTANT_MINIMUM || Tf_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Ta_ = std::max(Ta_, TIME_CONSTANT_MINIMUM);
        Te_ = std::max(Te_, TIME_CONSTANT_MINIMUM);
        Tf_ = std::max(Tf_, TIME_CONSTANT_MINIMUM);

        // E S(E) = SB qramp(E - SA) through both points; zero when disabled or rejected by verify()
        if (SE1_ == ZERO<RealT> && Efdmax_ != E1_)
        {
          SA_ = E1_;
          SB_ = SE2_ * Efdmax_ / ((Efdmax_ - E1_) * (Efdmax_ - E1_));
        }
        else if (SE2_ == ZERO<RealT> && Efdmax_ != E1_)
        {
          SA_ = Efdmax_;
          SB_ = SE1_ * E1_ / ((Efdmax_ - E1_) * (Efdmax_ - E1_));
        }
        else if (SE1_ * E1_ > ZERO<RealT> && SE2_ * Efdmax_ > ZERO<RealT> && SE1_ * E1_ != SE2_ * Efdmax_)
        {
          const RealT ratio = std::sqrt(SE2_ * Efdmax_ / (SE1_ * E1_));
          SA_               = (ratio * E1_ - Efdmax_) / (ratio - ONE<RealT>);
          SB_               = SE1_ * E1_ / ((E1_ - SA_) * (E1_ - SA_));
        }
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Ieet1a<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Ieet1a<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
