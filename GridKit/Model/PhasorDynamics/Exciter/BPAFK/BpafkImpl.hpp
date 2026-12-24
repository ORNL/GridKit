/**
 * @file BpafkImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the BPAFK exciter model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/BPAFK/Bpafk.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/BPAFK/BpafkData.hpp>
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
       * @brief Construct a BPAFK exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Bpafk<scalar_type, index_type>::Bpafk(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<BpafkInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Bpafk<scalar_type, index_type>::~Bpafk()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Bpafk<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Bpafk<scalar_type, index_type>::allocate()
      {
        const auto EFD = static_cast<size_t>(BpafkInternalVariables::EFD);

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

        const auto signal_size = Utilities::enum_size<BpafkExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<BpafkSignalOutputs::efd>())
        {
          port.link(&y[EFD], &(this->getVariableIndex(static_cast<IdxT>(EFD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the BPAFK configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Bpafk<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Bpafk");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Ka_ > ZERO<RealT>, "Ka must be positive");
        checks.check(ViMin_ < ViMax_, "ViMin must be less than ViMax");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(Kc_ == ZERO<RealT> || ports_.in.template get<BpafkSignalInputs::ifd>().connected(), "ifd signal is required when Kc is nonzero");
        checks.check((Rc_ == ZERO<RealT> && Xc_ == ZERO<RealT>) || (ports_.in.template get<BpafkSignalInputs::ir>().connected() && ports_.in.template get<BpafkSignalInputs::ii>().connected()), "ir and ii signals are required when Rc or Xc is nonzero");
        checks.check(ports_.out.template get<BpafkSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        auto check_attached_signal = [&]<BpafkSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<BpafkSignalInputs::ir>("ir");
        check_attached_signal.template operator()<BpafkSignalInputs::ii>("ii");
        check_attached_signal.template operator()<BpafkSignalInputs::ifd>("ifd");
        check_attached_signal.template operator()<BpafkSignalInputs::vref>("vref");
        check_attached_signal.template operator()<BpafkSignalInputs::vs>("vs");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Bpafk<scalar_type, index_type>::initialize()
      {
        const auto VA  = static_cast<size_t>(BpafkInternalVariables::VA);
        const auto VC  = static_cast<size_t>(BpafkInternalVariables::VC);
        const auto XLL = static_cast<size_t>(BpafkInternalVariables::XLL);
        const auto XF  = static_cast<size_t>(BpafkInternalVariables::XF);
        const auto VI  = static_cast<size_t>(BpafkInternalVariables::VI);
        const auto EFD = static_cast<size_t>(BpafkInternalVariables::EFD);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Bpafk: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT efd = static_cast<RealT>(y[EFD]);
        const RealT vtr = static_cast<RealT>(Vr());
        const RealT vti = static_cast<RealT>(Vi());
        const RealT ec  = std::sqrt(vtr * vtr + vti * vti);

        if (auto port = ports_.in.template get<BpafkSignalInputs::ir>())
        {
          ir_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<BpafkSignalInputs::ii>())
        {
          ii_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<BpafkSignalInputs::ifd>())
        {
          ifd_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<BpafkSignalInputs::vs>())
        {
          vs_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT ir  = this->toComponentBase(static_cast<RealT>(ir_set_));
        const RealT ii  = this->toComponentBase(static_cast<RealT>(ii_set_));
        const RealT ifd = static_cast<RealT>(ifd_set_);
        const RealT vs  = static_cast<RealT>(vs_set_);

        ret = std::isfinite(efd) && std::isfinite(ec) && std::isfinite(ir) && std::isfinite(ii) && std::isfinite(ifd) && std::isfinite(vs);
        if (!ret)
        {
          Log::error() << "Bpafk: initial values must be finite\n";
          return 1;
        }

        ret = ec > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Bpafk: initial bus voltage must be nonzero\n";
          return 1;
        }

        const RealT efd_max = ec * Vrmax_ - Kc_ * ifd;
        const RealT efd_min = ec * Vrmin_ - Kc_ * ifd;

        ret = efd > efd_min && efd < efd_max;
        if (!ret)
        {
          Log::error() << "Bpafk: initial field voltage is outside the limits\n";
          return 1;
        }

        const RealT va = inverseClamp(efd, efd_min, efd_max);
        const RealT vi = va / Ka_;

        ret = vi > ViMin_ && vi < ViMax_;
        if (!ret)
        {
          Log::error() << "Bpafk: initial voltage error is outside the limits\n";
          return 1;
        }

        const RealT xll   = vi;
        const RealT xf    = va;
        const RealT vcmpr = vtr + Rc_ * ir - Xc_ * ii;
        const RealT vcmpi = vti + Rc_ * ii + Xc_ * ir;
        const RealT vcmp  = std::sqrt(vcmpr * vcmpr + vcmpi * vcmpi);
        const RealT vc    = vcmp;

        y[VA]  = va;
        y[VC]  = vc;
        y[XLL] = xll;
        y[XF]  = xf;
        y[VI]  = vi;

        vref_set_ = inverseClamp(vi, ViMin_, ViMax_) + vc - vs;
        if (auto port = ports_.in.template get<BpafkSignalInputs::vref>())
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
      int Bpafk<scalar_type, index_type>::tagDifferentiable()
      {
        const auto VA  = static_cast<size_t>(BpafkInternalVariables::VA);
        const auto VC  = static_cast<size_t>(BpafkInternalVariables::VC);
        const auto XLL = static_cast<size_t>(BpafkInternalVariables::XLL);
        const auto XF  = static_cast<size_t>(BpafkInternalVariables::XF);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VA]  = true;
        tag_[VC]  = true;
        tag_[XLL] = true;
        tag_[XF]  = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Bpafk<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Bpafk<scalar_type, index_type>::setSignalIndices()
      {
        const auto IR   = static_cast<size_t>(BpafkExternalVariables::IR);
        const auto II   = static_cast<size_t>(BpafkExternalVariables::II);
        const auto IFD  = static_cast<size_t>(BpafkExternalVariables::IFD);
        const auto VREF = static_cast<size_t>(BpafkExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(BpafkExternalVariables::VS);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<BpafkSignalInputs::ir>())
        {
          ws_indices_[IR] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<BpafkSignalInputs::ii>())
        {
          ws_indices_[II] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<BpafkSignalInputs::ifd>())
        {
          ws_indices_[IFD] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<BpafkSignalInputs::vref>())
        {
          ws_indices_[VREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<BpafkSignalInputs::vs>())
        {
          ws_indices_[VS] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Bpafk<scalar_type, index_type>::evaluateResidual()
      {
        const auto IR   = static_cast<size_t>(BpafkExternalVariables::IR);
        const auto II   = static_cast<size_t>(BpafkExternalVariables::II);
        const auto IFD  = static_cast<size_t>(BpafkExternalVariables::IFD);
        const auto VREF = static_cast<size_t>(BpafkExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(BpafkExternalVariables::VS);

        auto* ws = ws_.getData();

        ws[IR]   = ir_set_;
        ws[II]   = ii_set_;
        ws[IFD]  = ifd_set_;
        ws[VREF] = vref_set_;
        ws[VS]   = vs_set_;

        if (auto port = ports_.in.template get<BpafkSignalInputs::ir>())
        {
          ws[IR] = port.readSignal();
        }
        if (auto port = ports_.in.template get<BpafkSignalInputs::ii>())
        {
          ws[II] = port.readSignal();
        }
        if (auto port = ports_.in.template get<BpafkSignalInputs::ifd>())
        {
          ws[IFD] = port.readSignal();
        }
        if (auto port = ports_.in.template get<BpafkSignalInputs::vref>())
        {
          ws[VREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<BpafkSignalInputs::vs>())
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
      const Model::VariableMonitorBase* Bpafk<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Bpafk<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto VA  = static_cast<size_t>(BpafkInternalVariables::VA);
        const auto VC  = static_cast<size_t>(BpafkInternalVariables::VC);
        const auto XLL = static_cast<size_t>(BpafkInternalVariables::XLL);
        const auto XF  = static_cast<size_t>(BpafkInternalVariables::XF);
        const auto VI  = static_cast<size_t>(BpafkInternalVariables::VI);
        const auto EFD = static_cast<size_t>(BpafkInternalVariables::EFD);

        const auto IR   = static_cast<size_t>(BpafkExternalVariables::IR);
        const auto II   = static_cast<size_t>(BpafkExternalVariables::II);
        const auto IFD  = static_cast<size_t>(BpafkExternalVariables::IFD);
        const auto VREF = static_cast<size_t>(BpafkExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(BpafkExternalVariables::VS);

        const ScalarT va  = y[VA];
        const ScalarT vc  = y[VC];
        const ScalarT xll = y[XLL];
        const ScalarT xf  = y[XF];
        const ScalarT vi  = y[VI];
        const ScalarT efd = y[EFD];

        const ScalarT va_dot  = yp[VA];
        const ScalarT vc_dot  = yp[VC];
        const ScalarT xll_dot = yp[XLL];
        const ScalarT xf_dot  = yp[XF];

        const ScalarT ir   = this->toComponentBase(ws[IR]);
        const ScalarT ii   = this->toComponentBase(ws[II]);
        const ScalarT ifd  = ws[IFD];
        const ScalarT vref = ws[VREF];
        const ScalarT vs   = ws[VS];

        const ScalarT ec  = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);
        const ScalarT vtr = wb[0];
        const ScalarT vti = wb[1];

        const ScalarT vcmpr = vtr + Rc_ * ir - Xc_ * ii;
        const ScalarT vcmpi = vti + Rc_ * ii + Xc_ * ir;
        const ScalarT vcmp  = std::sqrt(vcmpr * vcmpr + vcmpi * vcmpi);
        const ScalarT vf    = Kf_ / Tf_ * (va - xf);

        f[VA]  = -va_dot + (Ka_ * Math::leadlag(vi, xll, Tc_, Tb_) - va) / Ta_;
        f[VC]  = -vc_dot + (vcmp - vc) / Tr_;
        f[XLL] = -xll_dot + (vi - xll) / Tb_;
        f[XF]  = -xf_dot + (va - xf) / Tf_;
        f[VI]  = -vi + Math::clamp(vref + vs - vc - vf, ViMin_, ViMax_);
        f[EFD] = -efd + Math::clamp(va, ec * Vrmin_ - Kc_ * ifd, ec * Vrmax_ - Kc_ * ifd);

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
      typename Bpafk<scalar_type, index_type>::RealT Bpafk<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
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
      void Bpafk<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Bpafk");

        mva_   = reader.readReal(Params::mva).value_or(mva_);
        Rc_    = reader.readReal(Params::Rc).value_or(Rc_);
        Xc_    = reader.readReal(Params::Xc).value_or(Xc_);
        Tr_    = reader.readNonNegative(Params::Tr).value_or(Tr_);
        ViMax_ = reader.readReal(Params::ViMax).value_or(ViMax_);
        ViMin_ = reader.readReal(Params::ViMin).value_or(ViMin_);
        Tb_    = reader.readNonNegative(Params::Tb).value_or(Tb_);
        Tc_    = reader.readNonNegative(Params::Tc).value_or(Tc_);
        Ka_    = reader.readReal(Params::Ka).value_or(Ka_);
        Ta_    = reader.readNonNegative(Params::Ta).value_or(Ta_);
        Vrmax_ = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_ = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Kc_    = reader.readNonNegative(Params::Kc).value_or(Kc_);
        Kf_    = reader.readReal(Params::Kf).value_or(Kf_);
        Tf_    = reader.readNonNegative(Params::Tf).value_or(Tf_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Bpafk<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[static_cast<size_t>(BpafkInternalVariables::EFD)]; });
        monitor_->set(Variable::va, [this]
                      { return y_.getData()[static_cast<size_t>(BpafkInternalVariables::VA)]; });
        monitor_->set(Variable::vi, [this]
                      { return y_.getData()[static_cast<size_t>(BpafkInternalVariables::VI)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Bpafk<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Bpafk: Tr, Tb, Ta, and Tf below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Bpafk<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tr_ < TIME_CONSTANT_MINIMUM || Tb_ < TIME_CONSTANT_MINIMUM || Ta_ < TIME_CONSTANT_MINIMUM || Tf_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tr_ = std::max(Tr_, TIME_CONSTANT_MINIMUM);
        Tb_ = std::max(Tb_, TIME_CONSTANT_MINIMUM);
        Ta_ = std::max(Ta_, TIME_CONSTANT_MINIMUM);
        Tf_ = std::max(Tf_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Bpafk<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Bpafk<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
