/**
 * @file BpaebImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the BPAEB exciter model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/BPAEB/Bpaeb.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/BPAEB/BpaebData.hpp>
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
       * @brief Construct a BPAEB exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Bpaeb<scalar_type, index_type>::Bpaeb(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<BpaebInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Bpaeb<scalar_type, index_type>::~Bpaeb()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Bpaeb<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Bpaeb<scalar_type, index_type>::allocate()
      {
        const auto EFD = static_cast<size_t>(BpaebInternalVariables::EFD);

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

        const auto signal_size = Utilities::enum_size<BpaebExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<BpaebSignalOutputs::efd>())
        {
          port.link(&y[EFD], &(this->getVariableIndex(static_cast<IdxT>(EFD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the BPAEB configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Bpaeb<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Bpaeb");

        bus_ports_.verify(checks);

        checks.check(Ka_ > ZERO<RealT>, "Ka must be positive");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(Efdmax_ > ZERO<RealT>, "Efdmax must be positive");

        const bool sb_disabled = SE1_ == ZERO<RealT> && SE2_ == ZERO<RealT>;
        const bool sb_ordered  = (E2_ > E1_ && SE2_ > SE1_) || (E2_ < E1_ && SE2_ < SE1_);
        checks.check(SE1_ >= ZERO<RealT> && SE2_ >= ZERO<RealT>, "SE1 and SE2 must be non-negative");
        checks.check(sb_disabled || (E1_ > ZERO<RealT> && E2_ > ZERO<RealT> && sb_ordered), "E1/E2 must be positive and ordered consistently with SE1/SE2");
        checks.check(ports_.out.template get<BpaebSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        auto check_attached_signal = [&]<BpaebSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<BpaebSignalInputs::vref>("vref");
        check_attached_signal.template operator()<BpaebSignalInputs::vs>("vs");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Bpaeb<scalar_type, index_type>::initialize()
      {
        const auto EFDP = static_cast<size_t>(BpaebInternalVariables::EFDP);
        const auto VC   = static_cast<size_t>(BpaebInternalVariables::VC);
        const auto VA   = static_cast<size_t>(BpaebInternalVariables::VA);
        const auto VR   = static_cast<size_t>(BpaebInternalVariables::VR);
        const auto XF   = static_cast<size_t>(BpaebInternalVariables::XF);
        const auto XF1  = static_cast<size_t>(BpaebInternalVariables::XF1);
        const auto EV   = static_cast<size_t>(BpaebInternalVariables::EV);
        const auto VFE  = static_cast<size_t>(BpaebInternalVariables::VFE);
        const auto EFD  = static_cast<size_t>(BpaebInternalVariables::EFD);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Bpaeb: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT efd = static_cast<RealT>(y[EFD]);
        const RealT ec  = static_cast<RealT>(std::sqrt(Vr() * Vr() + Vi() * Vi()));

        if (auto port = ports_.in.template get<BpaebSignalInputs::vs>())
        {
          vs_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT vs = static_cast<RealT>(vs_set_);

        ret = std::isfinite(efd) && std::isfinite(ec) && std::isfinite(vs);
        if (!ret)
        {
          Log::error() << "Bpaeb: initial values must be finite\n";
          return 1;
        }

        ret = ec > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Bpaeb: initial bus voltage must be nonzero\n";
          return 1;
        }

        ret = efd > ZERO<RealT> && efd < Efdmax_;
        if (!ret)
        {
          Log::error() << "Bpaeb: initial field voltage is outside the limits\n";
          return 1;
        }

        const RealT efdp = inverseClamp(efd, ZERO<RealT>, Efdmax_);
        const RealT vfe  = Ke_ * efdp + SB_ * Math::qramp(efdp - SA_);
        const RealT vr   = vfe;

        ret = vr >= Vrmin_ && vr <= Vrmax_;
        if (!ret)
        {
          Log::error() << "Bpaeb: initial voltage-regulator output is outside the limits\n";
          return 1;
        }

        const RealT va  = vr;
        const RealT ev  = va / Ka_;
        const RealT xf1 = vr;
        const RealT xf  = vr;
        const RealT vc  = ec;

        y[EFDP] = efdp;
        y[VC]   = vc;
        y[VA]   = va;
        y[VR]   = vr;
        y[XF]   = xf;
        y[XF1]  = xf1;
        y[EV]   = ev;
        y[VFE]  = vfe;

        vref_set_ = ev + vc - vs;
        if (auto port = ports_.in.template get<BpaebSignalInputs::vref>())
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
      int Bpaeb<scalar_type, index_type>::tagDifferentiable()
      {
        const auto EFDP = static_cast<size_t>(BpaebInternalVariables::EFDP);
        const auto VC   = static_cast<size_t>(BpaebInternalVariables::VC);
        const auto VA   = static_cast<size_t>(BpaebInternalVariables::VA);
        const auto VR   = static_cast<size_t>(BpaebInternalVariables::VR);
        const auto XF   = static_cast<size_t>(BpaebInternalVariables::XF);
        const auto XF1  = static_cast<size_t>(BpaebInternalVariables::XF1);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[EFDP] = true;
        tag_[VC]   = true;
        tag_[VA]   = true;
        tag_[VR]   = true;
        tag_[XF]   = true;
        tag_[XF1]  = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Bpaeb<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Bpaeb<scalar_type, index_type>::setSignalIndices()
      {
        const auto VREF = static_cast<size_t>(BpaebExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(BpaebExternalVariables::VS);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<BpaebSignalInputs::vref>())
        {
          ws_indices_[VREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<BpaebSignalInputs::vs>())
        {
          ws_indices_[VS] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Bpaeb<scalar_type, index_type>::evaluateResidual()
      {
        const auto VREF = static_cast<size_t>(BpaebExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(BpaebExternalVariables::VS);

        auto* ws = ws_.getData();

        ws[VREF] = vref_set_;
        ws[VS]   = vs_set_;

        if (auto port = ports_.in.template get<BpaebSignalInputs::vref>())
        {
          ws[VREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<BpaebSignalInputs::vs>())
        {
          ws[VS] = port.readSignal();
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
      const Model::VariableMonitorBase* Bpaeb<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Bpaeb<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto EFDP = static_cast<size_t>(BpaebInternalVariables::EFDP);
        const auto VC   = static_cast<size_t>(BpaebInternalVariables::VC);
        const auto VA   = static_cast<size_t>(BpaebInternalVariables::VA);
        const auto VR   = static_cast<size_t>(BpaebInternalVariables::VR);
        const auto XF   = static_cast<size_t>(BpaebInternalVariables::XF);
        const auto XF1  = static_cast<size_t>(BpaebInternalVariables::XF1);
        const auto EV   = static_cast<size_t>(BpaebInternalVariables::EV);
        const auto VFE  = static_cast<size_t>(BpaebInternalVariables::VFE);
        const auto EFD  = static_cast<size_t>(BpaebInternalVariables::EFD);

        const auto VREF = static_cast<size_t>(BpaebExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(BpaebExternalVariables::VS);

        const ScalarT efdp = y[EFDP];
        const ScalarT vc   = y[VC];
        const ScalarT va   = y[VA];
        const ScalarT vr   = y[VR];
        const ScalarT xf   = y[XF];
        const ScalarT xf1  = y[XF1];
        const ScalarT ev   = y[EV];
        const ScalarT vfe  = y[VFE];
        const ScalarT efd  = y[EFD];

        const ScalarT efdp_dot = yp[EFDP];
        const ScalarT vc_dot   = yp[VC];
        const ScalarT va_dot   = yp[VA];
        const ScalarT vr_dot   = yp[VR];
        const ScalarT xf_dot   = yp[XF];
        const ScalarT xf1_dot  = yp[XF1];

        const ScalarT vref = ws[VREF];
        const ScalarT vs   = ws[VS];

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);

        const ScalarT vf = Kf_ / Tf_ * (xf1 - xf);

        f[EFDP] = -efdp_dot + (vr - vfe) / Te_;
        f[VC]   = -vc_dot + (ec - vc) / Tr_;
        f[VA]   = -va_dot + (Ka_ * ev - va) / Ta_;
        f[VR]   = -vr_dot + Math::antiwindup(vr, (va - vr) / Ta1_, Vrmin_, Vrmax_);
        f[XF]   = -xf_dot + (xf1 - xf) / Tf_;
        f[XF1]  = -xf1_dot + (vr - xf1) / Tf1_;
        f[EV]   = -ev + vref + vs - vc - vf;
        f[VFE]  = -vfe + Ke_ * efdp + SB_ * Math::qramp(efdp - SA_);
        f[EFD]  = -efd + Math::clamp(efdp, ZERO<RealT>, Efdmax_);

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
      typename Bpaeb<scalar_type, index_type>::RealT Bpaeb<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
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
      void Bpaeb<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Bpaeb");

        Tr_     = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Ka_     = reader.readReal(Params::Ka).value_or(Ka_);
        Ta_     = reader.readNonNegative(Params::Ta).value_or(Ta_);
        Ta1_    = reader.readNonNegative(Params::Ta1).value_or(Ta1_);
        Vrmax_  = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_  = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Ke_     = reader.readReal(Params::Ke).value_or(Ke_);
        Te_     = reader.readNonNegative(Params::Te).value_or(Te_);
        E1_     = reader.readReal(Params::E1).value_or(E1_);
        SE1_    = reader.readReal(Params::SE1).value_or(SE1_);
        E2_     = reader.readReal(Params::E2).value_or(E2_);
        SE2_    = reader.readReal(Params::SE2).value_or(SE2_);
        Efdmax_ = reader.readReal(Params::Efdmax).value_or(Efdmax_);
        Kf_     = reader.readReal(Params::Kf).value_or(Kf_);
        Tf_     = reader.readNonNegative(Params::Tf).value_or(Tf_);
        Tf1_    = reader.readNonNegative(Params::Tf1).value_or(Tf1_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Bpaeb<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[static_cast<size_t>(BpaebInternalVariables::EFD)]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[static_cast<size_t>(BpaebInternalVariables::VR)]; });
        monitor_->set(Variable::vfe, [this]
                      { return y_.getData()[static_cast<size_t>(BpaebInternalVariables::VFE)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Bpaeb<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Bpaeb: Tr, Ta, Ta1, Te, Tf, and Tf1 below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Bpaeb<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tr_ < TIME_CONSTANT_MINIMUM || Ta_ < TIME_CONSTANT_MINIMUM || Ta1_ < TIME_CONSTANT_MINIMUM || Te_ < TIME_CONSTANT_MINIMUM || Tf_ < TIME_CONSTANT_MINIMUM || Tf1_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tr_  = std::max(Tr_, TIME_CONSTANT_MINIMUM);
        Ta_  = std::max(Ta_, TIME_CONSTANT_MINIMUM);
        Ta1_ = std::max(Ta1_, TIME_CONSTANT_MINIMUM);
        Te_  = std::max(Te_, TIME_CONSTANT_MINIMUM);
        Tf_  = std::max(Tf_, TIME_CONSTANT_MINIMUM);
        Tf1_ = std::max(Tf1_, TIME_CONSTANT_MINIMUM);

        // E S(E) = SB qramp(E - SA) through both points; zero when disabled or rejected by verify()
        if (SE1_ == ZERO<RealT> && E2_ != E1_)
        {
          SA_ = E1_;
          SB_ = SE2_ * E2_ / ((E2_ - E1_) * (E2_ - E1_));
        }
        else if (SE2_ == ZERO<RealT> && E2_ != E1_)
        {
          SA_ = E2_;
          SB_ = SE1_ * E1_ / ((E2_ - E1_) * (E2_ - E1_));
        }
        else if (SE1_ * E1_ > ZERO<RealT> && SE2_ * E2_ > ZERO<RealT> && SE1_ * E1_ != SE2_ * E2_)
        {
          const RealT ratio = std::sqrt(SE2_ * E2_ / (SE1_ * E1_));
          SA_               = (ratio * E1_ - E2_) / (ratio - ONE<RealT>);
          SB_               = SE1_ * E1_ / ((E1_ - SA_) * (E1_ - SA_));
        }
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Bpaeb<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Bpaeb<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
