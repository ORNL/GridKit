/**
 * @file BpafeImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the BPAFE exciter model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/BPAFE/Bpafe.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/BPAFE/BpafeData.hpp>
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
       * @brief Construct a BPAFE exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Bpafe<scalar_type, index_type>::Bpafe(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<BpafeInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Bpafe<scalar_type, index_type>::~Bpafe()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Bpafe<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Bpafe<scalar_type, index_type>::allocate()
      {
        const auto EFD = static_cast<size_t>(BpafeInternalVariables::EFD);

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

        const auto signal_size = Utilities::enum_size<BpafeExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<BpafeSignalOutputs::efd>())
        {
          port.link(&y[EFD], &(this->getVariableIndex(static_cast<IdxT>(EFD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the BPAFE configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Bpafe<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Bpafe");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Trh_ > ZERO<RealT>, "Trh must be positive");
        checks.check(Kv_ > ZERO<RealT>, "Kv must be positive");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check((Rc_ == ZERO<RealT> && Xc_ == ZERO<RealT>) || (ports_.in.template get<BpafeSignalInputs::ir>().connected() && ports_.in.template get<BpafeSignalInputs::ii>().connected()), "ir and ii signals are required when Rc or Xc is nonzero");

        const bool sb_disabled = SE1_ == ZERO<RealT> && SE2_ == ZERO<RealT>;
        const bool sb_ordered  = (E2_ > E1_ && SE2_ > SE1_) || (E2_ < E1_ && SE2_ < SE1_);
        checks.check(SE1_ >= ZERO<RealT> && SE2_ >= ZERO<RealT>, "SE1 and SE2 must be non-negative");
        checks.check(sb_disabled || (E1_ > ZERO<RealT> && E2_ > ZERO<RealT> && sb_ordered), "E1/E2 must be positive and ordered consistently with SE1/SE2");
        checks.check(ports_.out.template get<BpafeSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        auto check_attached_signal = [&]<BpafeSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<BpafeSignalInputs::ir>("ir");
        check_attached_signal.template operator()<BpafeSignalInputs::ii>("ii");
        check_attached_signal.template operator()<BpafeSignalInputs::vref>("vref");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Bpafe<scalar_type, index_type>::initialize()
      {
        const auto EFD = static_cast<size_t>(BpafeInternalVariables::EFD);
        const auto VC  = static_cast<size_t>(BpafeInternalVariables::VC);
        const auto VRH = static_cast<size_t>(BpafeInternalVariables::VRH);
        const auto VL  = static_cast<size_t>(BpafeInternalVariables::VL);
        const auto VR  = static_cast<size_t>(BpafeInternalVariables::VR);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Bpafe: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT efd = static_cast<RealT>(y[EFD]);
        const RealT vtr = static_cast<RealT>(Vr());
        const RealT vti = static_cast<RealT>(Vi());

        if (auto port = ports_.in.template get<BpafeSignalInputs::ir>())
        {
          ir_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<BpafeSignalInputs::ii>())
        {
          ii_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT ir = this->toComponentBase(static_cast<RealT>(ir_set_));
        const RealT ii = this->toComponentBase(static_cast<RealT>(ii_set_));

        ret = std::isfinite(efd) && std::isfinite(ir) && std::isfinite(ii);
        if (!ret)
        {
          Log::error() << "Bpafe: initial values must be finite\n";
          return 1;
        }

        const RealT vr      = Ke_ * efd + SB_ * Math::qramp(efd - SA_);
        const RealT contact = Math::sigmoid(-Kv_);
        const RealT vl      = (vr - contact * Vrmax_) / (ONE<RealT> - contact);
        const RealT vrh     = (vl - contact * Vrmin_) / (ONE<RealT> - contact);

        ret = vrh >= Vrmin_ && vrh <= Vrmax_;
        if (!ret)
        {
          Log::error() << "Bpafe: initial rheostat setting is outside the limits\n";
          return 1;
        }

        const RealT ev    = ZERO<RealT>;
        const RealT vcmpr = vtr + Rc_ * ir - Xc_ * ii;
        const RealT vcmpi = vti + Rc_ * ii + Xc_ * ir;
        const RealT vcmp  = std::sqrt(vcmpr * vcmpr + vcmpi * vcmpi);
        const RealT vc    = vcmp;

        y[VC]  = vc;
        y[VRH] = vrh;
        y[VL]  = vl;
        y[VR]  = vr;

        vref_set_ = ev + vc;
        if (auto port = ports_.in.template get<BpafeSignalInputs::vref>())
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
      int Bpafe<scalar_type, index_type>::tagDifferentiable()
      {
        const auto EFD = static_cast<size_t>(BpafeInternalVariables::EFD);
        const auto VC  = static_cast<size_t>(BpafeInternalVariables::VC);
        const auto VRH = static_cast<size_t>(BpafeInternalVariables::VRH);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[EFD] = true;
        tag_[VC]  = true;
        tag_[VRH] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Bpafe<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Bpafe<scalar_type, index_type>::setSignalIndices()
      {
        const auto IR   = static_cast<size_t>(BpafeExternalVariables::IR);
        const auto II   = static_cast<size_t>(BpafeExternalVariables::II);
        const auto VREF = static_cast<size_t>(BpafeExternalVariables::VREF);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<BpafeSignalInputs::ir>())
        {
          ws_indices_[IR] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<BpafeSignalInputs::ii>())
        {
          ws_indices_[II] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<BpafeSignalInputs::vref>())
        {
          ws_indices_[VREF] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Bpafe<scalar_type, index_type>::evaluateResidual()
      {
        const auto IR   = static_cast<size_t>(BpafeExternalVariables::IR);
        const auto II   = static_cast<size_t>(BpafeExternalVariables::II);
        const auto VREF = static_cast<size_t>(BpafeExternalVariables::VREF);

        auto* ws = ws_.getData();

        ws[IR]   = ir_set_;
        ws[II]   = ii_set_;
        ws[VREF] = vref_set_;

        if (auto port = ports_.in.template get<BpafeSignalInputs::ir>())
        {
          ws[IR] = port.readSignal();
        }
        if (auto port = ports_.in.template get<BpafeSignalInputs::ii>())
        {
          ws[II] = port.readSignal();
        }
        if (auto port = ports_.in.template get<BpafeSignalInputs::vref>())
        {
          ws[VREF] = port.readSignal();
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
      const Model::VariableMonitorBase* Bpafe<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Bpafe<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto EFD = static_cast<size_t>(BpafeInternalVariables::EFD);
        const auto VC  = static_cast<size_t>(BpafeInternalVariables::VC);
        const auto VRH = static_cast<size_t>(BpafeInternalVariables::VRH);
        const auto VL  = static_cast<size_t>(BpafeInternalVariables::VL);
        const auto VR  = static_cast<size_t>(BpafeInternalVariables::VR);

        const auto IR   = static_cast<size_t>(BpafeExternalVariables::IR);
        const auto II   = static_cast<size_t>(BpafeExternalVariables::II);
        const auto VREF = static_cast<size_t>(BpafeExternalVariables::VREF);

        const ScalarT efd = y[EFD];
        const ScalarT vc  = y[VC];
        const ScalarT vrh = y[VRH];
        const ScalarT vl  = y[VL];
        const ScalarT vr  = y[VR];

        const ScalarT efd_dot = yp[EFD];
        const ScalarT vc_dot  = yp[VC];
        const ScalarT vrh_dot = yp[VRH];

        const ScalarT ir   = this->toComponentBase(ws[IR]);
        const ScalarT ii   = this->toComponentBase(ws[II]);
        const ScalarT vref = ws[VREF];

        const ScalarT vtr = wb[0];
        const ScalarT vti = wb[1];

        const ScalarT vcmpr = vtr + Rc_ * ir - Xc_ * ii;
        const ScalarT vcmpi = vti + Rc_ * ii + Xc_ * ir;
        const ScalarT vcmp  = std::sqrt(vcmpr * vcmpr + vcmpi * vcmpi);
        const ScalarT ev    = vref - vc;
        const ScalarT raise = Math::above(ev, Kv_);
        const ScalarT lower = Math::below(ev, -Kv_);

        f[EFD] = -efd_dot + (vr - Ke_ * efd - SB_ * Math::qramp(efd - SA_)) / Te_;
        f[VC]  = -vc_dot + (vcmp - vc) / Tr_;
        f[VRH] = -vrh_dot + Math::antiwindup(vrh, (Vrmax_ - Vrmin_) / (Kv_ * Trh_) * Math::clamp(ev, -Kv_, Kv_), Vrmin_, Vrmax_);
        f[VL]  = -vl + vrh + lower * (Vrmin_ - vrh);
        f[VR]  = -vr + vl + raise * (Vrmax_ - vl);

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
      void Bpafe<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Bpafe");

        mva_   = reader.readReal(Params::mva).value_or(mva_);
        Rc_    = reader.readReal(Params::Rc).value_or(Rc_);
        Xc_    = reader.readReal(Params::Xc).value_or(Xc_);
        Tr_    = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Kv_    = reader.readReal(Params::Kv).value_or(Kv_);
        Trh_   = reader.readReal(Params::Trh).value_or(Trh_);
        Vrmax_ = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_ = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Te_    = reader.readNonNegative(Params::Te).value_or(Te_);
        Ke_    = reader.readReal(Params::Ke).value_or(Ke_);
        E1_    = reader.readReal(Params::E1).value_or(E1_);
        SE1_   = reader.readReal(Params::SE1).value_or(SE1_);
        E2_    = reader.readReal(Params::E2).value_or(E2_);
        SE2_   = reader.readReal(Params::SE2).value_or(SE2_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Bpafe<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[static_cast<size_t>(BpafeInternalVariables::EFD)]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[static_cast<size_t>(BpafeInternalVariables::VR)]; });
        monitor_->set(Variable::vrh, [this]
                      { return y_.getData()[static_cast<size_t>(BpafeInternalVariables::VRH)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Bpafe<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Bpafe: Tr and Te below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Bpafe<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tr_ < TIME_CONSTANT_MINIMUM || Te_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tr_ = std::max(Tr_, TIME_CONSTANT_MINIMUM);
        Te_ = std::max(Te_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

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
      scalar_type& Bpafe<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Bpafe<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
