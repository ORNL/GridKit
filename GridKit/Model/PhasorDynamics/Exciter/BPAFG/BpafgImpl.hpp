/**
 * @file BpafgImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the BPAFG exciter model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/BPAFG/Bpafg.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/BPAFG/BpafgData.hpp>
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
       * @brief Construct a BPAFG exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Bpafg<scalar_type, index_type>::Bpafg(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<BpafgInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Bpafg<scalar_type, index_type>::~Bpafg()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Bpafg<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Bpafg<scalar_type, index_type>::allocate()
      {
        const auto EFD = static_cast<size_t>(BpafgInternalVariables::EFD);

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

        const auto signal_size = Utilities::enum_size<BpafgExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<BpafgSignalOutputs::efd>())
        {
          port.link(&y[EFD], &(this->getVariableIndex(static_cast<IdxT>(EFD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the BPAFG configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Bpafg<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Bpafg");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Ka_ > ZERO<RealT>, "Ka must be positive");
        checks.check(ViMin_ < ViMax_, "ViMin must be less than ViMax");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(Kc_ == ZERO<RealT> || ports_.in.template get<BpafgSignalInputs::ifd>().connected(), "ifd signal is required when Kc is nonzero");
        checks.check((Rc_ == ZERO<RealT> && Xc_ == ZERO<RealT>) || (ports_.in.template get<BpafgSignalInputs::ir>().connected() && ports_.in.template get<BpafgSignalInputs::ii>().connected()), "ir and ii signals are required when Rc or Xc is nonzero");
        checks.check(ports_.out.template get<BpafgSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        auto check_attached_signal = [&]<BpafgSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<BpafgSignalInputs::ir>("ir");
        check_attached_signal.template operator()<BpafgSignalInputs::ii>("ii");
        check_attached_signal.template operator()<BpafgSignalInputs::ifd>("ifd");
        check_attached_signal.template operator()<BpafgSignalInputs::vref>("vref");
        check_attached_signal.template operator()<BpafgSignalInputs::vs>("vs");

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Bpafg<scalar_type, index_type>::initialize()
      {
        const auto VR  = static_cast<size_t>(BpafgInternalVariables::VR);
        const auto VC  = static_cast<size_t>(BpafgInternalVariables::VC);
        const auto XLL = static_cast<size_t>(BpafgInternalVariables::XLL);
        const auto VI  = static_cast<size_t>(BpafgInternalVariables::VI);
        const auto EFD = static_cast<size_t>(BpafgInternalVariables::EFD);

        if (!this->verifyAndLog())
        {
          Log::error() << "Bpafg: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const ScalarT vtr = Vr();
        const ScalarT vti = Vi();
        const ScalarT ir{this->toComponentBase(ir_)};
        const ScalarT ii{this->toComponentBase(ii_)};
        const ScalarT vref{vref_};
        const ScalarT vs{vs_};

        const ScalarT vcmpi = vti + Rc_ * ii + Xc_ * ir;
        const ScalarT vcmpr = vtr + Rc_ * ir - Xc_ * ii;
        const ScalarT vcmp  = std::sqrt(vcmpr * vcmpr + vcmpi * vcmpi);
        const ScalarT vi    = Math::clamp(vref + vs - vcmp, ViMin_, ViMax_);

        y[VR]  = Ka_ * vi;
        y[VC]  = vcmp;
        y[XLL] = vi;
        y[VI]  = vi;
        y[EFD] = efd_;

        ports_.in.template get<BpafgSignalInputs::ir>().writeValue(ScalarT{ir_});
        ports_.in.template get<BpafgSignalInputs::ii>().writeValue(ScalarT{ii_});
        ports_.in.template get<BpafgSignalInputs::ifd>().writeValue(ScalarT{ifd_});
        ports_.in.template get<BpafgSignalInputs::vref>().writeValue(ScalarT{vref_});
        ports_.in.template get<BpafgSignalInputs::vs>().writeValue(ScalarT{vs_});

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
      int Bpafg<scalar_type, index_type>::tagDifferentiable()
      {
        const auto VR  = static_cast<size_t>(BpafgInternalVariables::VR);
        const auto VC  = static_cast<size_t>(BpafgInternalVariables::VC);
        const auto XLL = static_cast<size_t>(BpafgInternalVariables::XLL);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VR]  = true;
        tag_[VC]  = true;
        tag_[XLL] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Bpafg<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Bpafg<scalar_type, index_type>::setSignalIndices()
      {
        const auto IR   = static_cast<size_t>(BpafgExternalVariables::IR);
        const auto II   = static_cast<size_t>(BpafgExternalVariables::II);
        const auto IFD  = static_cast<size_t>(BpafgExternalVariables::IFD);
        const auto VREF = static_cast<size_t>(BpafgExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(BpafgExternalVariables::VS);

        ws_indices_[IR]   = ports_.in.template get<BpafgSignalInputs::ir>().signalVariableIndex();
        ws_indices_[II]   = ports_.in.template get<BpafgSignalInputs::ii>().signalVariableIndex();
        ws_indices_[IFD]  = ports_.in.template get<BpafgSignalInputs::ifd>().signalVariableIndex();
        ws_indices_[VREF] = ports_.in.template get<BpafgSignalInputs::vref>().signalVariableIndex();
        ws_indices_[VS]   = ports_.in.template get<BpafgSignalInputs::vs>().signalVariableIndex();

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Bpafg<scalar_type, index_type>::evaluateResidual()
      {
        const auto IR   = static_cast<size_t>(BpafgExternalVariables::IR);
        const auto II   = static_cast<size_t>(BpafgExternalVariables::II);
        const auto IFD  = static_cast<size_t>(BpafgExternalVariables::IFD);
        const auto VREF = static_cast<size_t>(BpafgExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(BpafgExternalVariables::VS);

        auto* ws = ws_.getData();

        ws[IR]   = ports_.in.template get<BpafgSignalInputs::ir>().readSignal();
        ws[II]   = ports_.in.template get<BpafgSignalInputs::ii>().readSignal();
        ws[IFD]  = ports_.in.template get<BpafgSignalInputs::ifd>().readSignal();
        ws[VREF] = ports_.in.template get<BpafgSignalInputs::vref>().readSignal();
        ws[VS]   = ports_.in.template get<BpafgSignalInputs::vs>().readSignal();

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
      const Model::VariableMonitorBase* Bpafg<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Bpafg<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto VR  = static_cast<size_t>(BpafgInternalVariables::VR);
        const auto VC  = static_cast<size_t>(BpafgInternalVariables::VC);
        const auto XLL = static_cast<size_t>(BpafgInternalVariables::XLL);
        const auto VI  = static_cast<size_t>(BpafgInternalVariables::VI);
        const auto EFD = static_cast<size_t>(BpafgInternalVariables::EFD);

        const auto IR   = static_cast<size_t>(BpafgExternalVariables::IR);
        const auto II   = static_cast<size_t>(BpafgExternalVariables::II);
        const auto IFD  = static_cast<size_t>(BpafgExternalVariables::IFD);
        const auto VREF = static_cast<size_t>(BpafgExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(BpafgExternalVariables::VS);

        const ScalarT vr  = y[VR];
        const ScalarT vc  = y[VC];
        const ScalarT xll = y[XLL];
        const ScalarT vi  = y[VI];
        const ScalarT efd = y[EFD];

        const ScalarT vr_dot  = yp[VR];
        const ScalarT vc_dot  = yp[VC];
        const ScalarT xll_dot = yp[XLL];

        const ScalarT ir   = this->toComponentBase(ws[IR]);
        const ScalarT ii   = this->toComponentBase(ws[II]);
        const ScalarT ifd  = ws[IFD];
        const ScalarT vref = ws[VREF];
        const ScalarT vs   = ws[VS];

        const ScalarT vtr = wb[0];
        const ScalarT vti = wb[1];

        const ScalarT vcmpr = vtr + Rc_ * ir - Xc_ * ii;
        const ScalarT vcmpi = vti + Rc_ * ii + Xc_ * ir;
        const ScalarT vcmp  = std::sqrt(vcmpr * vcmpr + vcmpi * vcmpi);

        f[VR]  = -vr_dot + (Ka_ * Math::leadlag(vi, xll, Tc_, Tb_) - vr) / Ta_;
        f[VC]  = -vc_dot + (vcmp - vc) / Tr_;
        f[XLL] = -xll_dot + (vi - xll) / Tb_;
        f[VI]  = -vi + Math::clamp(vref + vs - vc, ViMin_, ViMax_);
        f[EFD] = -efd + Math::clamp(vr, Vrmin_ - Kc_ * ifd, Vrmax_ - Kc_ * ifd);

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Bpafg<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Bpafg");
        const Model::ParameterReader    reader(data, "Bpafg");

        efd_  = initial_values.readReal(InitialValue::efd).value_or(efd_);
        ir_   = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_   = initial_values.readReal(InitialValue::ii).value_or(ii_);
        ifd_  = initial_values.readReal(InitialValue::ifd).value_or(ifd_);
        vref_ = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vs_   = initial_values.readReal(InitialValue::vs).value_or(vs_);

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

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Bpafg<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[static_cast<size_t>(BpafgInternalVariables::EFD)]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[static_cast<size_t>(BpafgInternalVariables::VR)]; });
        monitor_->set(Variable::vi, [this]
                      { return y_.getData()[static_cast<size_t>(BpafgInternalVariables::VI)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Bpafg<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Bpafg: Tr, Tb, and Ta below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Bpafg<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tr_ < TIME_CONSTANT_MINIMUM || Tb_ < TIME_CONSTANT_MINIMUM || Ta_ < TIME_CONSTANT_MINIMUM)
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

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Bpafg<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Bpafg<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
