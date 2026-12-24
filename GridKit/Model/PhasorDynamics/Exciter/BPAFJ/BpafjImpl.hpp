/**
 * @file BpafjImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the BPAFJ exciter model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/BPAFJ/Bpafj.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/BPAFJ/BpafjData.hpp>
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
       * @brief Construct a BPAFJ exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Bpafj<scalar_type, index_type>::Bpafj(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<BpafjInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Bpafj<scalar_type, index_type>::~Bpafj()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Bpafj<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Bpafj<scalar_type, index_type>::allocate()
      {
        const auto EFD = static_cast<size_t>(BpafjInternalVariables::EFD);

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

        const auto signal_size = Utilities::enum_size<BpafjExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<BpafjSignalOutputs::efd>())
        {
          port.link(&y[EFD], &(this->getVariableIndex(static_cast<IdxT>(EFD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the BPAFJ configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Bpafj<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Bpafj");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Ka_ > ZERO<RealT>, "Ka must be positive");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(Efdmin_ < Efdmax_, "Efdmin must be less than Efdmax");
        checks.check(Kc_ == ZERO<RealT> || ports_.in.template get<BpafjSignalInputs::ifd>().connected(), "ifd signal is required when Kc is nonzero");
        checks.check((Rc_ == ZERO<RealT> && Xc_ == ZERO<RealT>) || (ports_.in.template get<BpafjSignalInputs::ir>().connected() && ports_.in.template get<BpafjSignalInputs::ii>().connected()), "ir and ii signals are required when Rc or Xc is nonzero");
        checks.check(ports_.out.template get<BpafjSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        auto check_attached_signal = [&]<BpafjSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<BpafjSignalInputs::ir>("ir");
        check_attached_signal.template operator()<BpafjSignalInputs::ii>("ii");
        check_attached_signal.template operator()<BpafjSignalInputs::ifd>("ifd");
        check_attached_signal.template operator()<BpafjSignalInputs::vref>("vref");
        check_attached_signal.template operator()<BpafjSignalInputs::vs>("vs");

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Bpafj<scalar_type, index_type>::initialize()
      {
        const auto VR  = static_cast<size_t>(BpafjInternalVariables::VR);
        const auto VC  = static_cast<size_t>(BpafjInternalVariables::VC);
        const auto XLL = static_cast<size_t>(BpafjInternalVariables::XLL);
        const auto XF  = static_cast<size_t>(BpafjInternalVariables::XF);
        const auto EV  = static_cast<size_t>(BpafjInternalVariables::EV);
        const auto EFD = static_cast<size_t>(BpafjInternalVariables::EFD);

        if (!this->verifyAndLog())
        {
          Log::error() << "Bpafj: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const ScalarT vtr = Vr();
        const ScalarT vti = Vi();
        const ScalarT efd{efd_};
        const ScalarT ir{this->toComponentBase(ir_)};
        const ScalarT ii{this->toComponentBase(ii_)};
        const ScalarT vref{vref_};
        const ScalarT vs{vs_};

        const ScalarT vcmpi = vti + Rc_ * ii + Xc_ * ir;
        const ScalarT vcmpr = vtr + Rc_ * ir - Xc_ * ii;
        const ScalarT vcmp  = std::sqrt(vcmpr * vcmpr + vcmpi * vcmpi);
        const ScalarT ev    = vref + vs - vcmp;

        y[VR]  = efd;
        y[VC]  = vcmp;
        y[XLL] = ev;
        y[XF]  = efd;
        y[EV]  = ev;
        y[EFD] = efd_;

        ports_.in.template get<BpafjSignalInputs::ir>().writeValue(ScalarT{ir_});
        ports_.in.template get<BpafjSignalInputs::ii>().writeValue(ScalarT{ii_});
        ports_.in.template get<BpafjSignalInputs::ifd>().writeValue(ScalarT{ifd_});
        ports_.in.template get<BpafjSignalInputs::vref>().writeValue(ScalarT{vref_});
        ports_.in.template get<BpafjSignalInputs::vs>().writeValue(ScalarT{vs_});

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
      int Bpafj<scalar_type, index_type>::tagDifferentiable()
      {
        const auto VR  = static_cast<size_t>(BpafjInternalVariables::VR);
        const auto VC  = static_cast<size_t>(BpafjInternalVariables::VC);
        const auto XLL = static_cast<size_t>(BpafjInternalVariables::XLL);
        const auto XF  = static_cast<size_t>(BpafjInternalVariables::XF);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VR]  = true;
        tag_[VC]  = true;
        tag_[XLL] = true;
        tag_[XF]  = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Bpafj<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Bpafj<scalar_type, index_type>::setSignalIndices()
      {
        const auto IR   = static_cast<size_t>(BpafjExternalVariables::IR);
        const auto II   = static_cast<size_t>(BpafjExternalVariables::II);
        const auto IFD  = static_cast<size_t>(BpafjExternalVariables::IFD);
        const auto VREF = static_cast<size_t>(BpafjExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(BpafjExternalVariables::VS);

        ws_indices_[IR]   = ports_.in.template get<BpafjSignalInputs::ir>().signalVariableIndex();
        ws_indices_[II]   = ports_.in.template get<BpafjSignalInputs::ii>().signalVariableIndex();
        ws_indices_[IFD]  = ports_.in.template get<BpafjSignalInputs::ifd>().signalVariableIndex();
        ws_indices_[VREF] = ports_.in.template get<BpafjSignalInputs::vref>().signalVariableIndex();
        ws_indices_[VS]   = ports_.in.template get<BpafjSignalInputs::vs>().signalVariableIndex();

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Bpafj<scalar_type, index_type>::evaluateResidual()
      {
        const auto IR   = static_cast<size_t>(BpafjExternalVariables::IR);
        const auto II   = static_cast<size_t>(BpafjExternalVariables::II);
        const auto IFD  = static_cast<size_t>(BpafjExternalVariables::IFD);
        const auto VREF = static_cast<size_t>(BpafjExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(BpafjExternalVariables::VS);

        auto* ws = ws_.getData();

        ws[IR]   = ports_.in.template get<BpafjSignalInputs::ir>().readSignal();
        ws[II]   = ports_.in.template get<BpafjSignalInputs::ii>().readSignal();
        ws[IFD]  = ports_.in.template get<BpafjSignalInputs::ifd>().readSignal();
        ws[VREF] = ports_.in.template get<BpafjSignalInputs::vref>().readSignal();
        ws[VS]   = ports_.in.template get<BpafjSignalInputs::vs>().readSignal();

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
      const Model::VariableMonitorBase* Bpafj<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Bpafj<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto VR  = static_cast<size_t>(BpafjInternalVariables::VR);
        const auto VC  = static_cast<size_t>(BpafjInternalVariables::VC);
        const auto XLL = static_cast<size_t>(BpafjInternalVariables::XLL);
        const auto XF  = static_cast<size_t>(BpafjInternalVariables::XF);
        const auto EV  = static_cast<size_t>(BpafjInternalVariables::EV);
        const auto EFD = static_cast<size_t>(BpafjInternalVariables::EFD);

        const auto IR   = static_cast<size_t>(BpafjExternalVariables::IR);
        const auto II   = static_cast<size_t>(BpafjExternalVariables::II);
        const auto IFD  = static_cast<size_t>(BpafjExternalVariables::IFD);
        const auto VREF = static_cast<size_t>(BpafjExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(BpafjExternalVariables::VS);

        const ScalarT vr  = y[VR];
        const ScalarT vc  = y[VC];
        const ScalarT xll = y[XLL];
        const ScalarT xf  = y[XF];
        const ScalarT ev  = y[EV];
        const ScalarT efd = y[EFD];

        const ScalarT vr_dot  = yp[VR];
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
        const ScalarT vf    = Kf_ / Tf_ * (vr - xf);

        f[VR]  = -vr_dot + Math::antiwindup(vr, (Ka_ * Math::leadlag(ev, xll, Tc_, Tb_) - vr) / Ta_, Vrmin_, Vrmax_);
        f[VC]  = -vc_dot + (vcmp - vc) / Tr_;
        f[XLL] = -xll_dot + (ev - xll) / Tb_;
        f[XF]  = -xf_dot + (vr - xf) / Tf_;
        f[EV]  = -ev + vref + vs - vc - vf;
        f[EFD] = -efd + Math::clamp(vr, ec * Efdmin_ - Kc_ * ifd, ec * Efdmax_ - Kc_ * ifd);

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
      void Bpafj<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Bpafj");
        const Model::ParameterReader    reader(data, "Bpafj");

        efd_  = initial_values.readReal(InitialValue::efd).value_or(efd_);
        ir_   = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_   = initial_values.readReal(InitialValue::ii).value_or(ii_);
        ifd_  = initial_values.readReal(InitialValue::ifd).value_or(ifd_);
        vref_ = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vs_   = initial_values.readReal(InitialValue::vs).value_or(vs_);

        mva_    = reader.readReal(Params::mva).value_or(mva_);
        Rc_     = reader.readReal(Params::Rc).value_or(Rc_);
        Xc_     = reader.readReal(Params::Xc).value_or(Xc_);
        Tr_     = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Tb_     = reader.readNonNegative(Params::Tb).value_or(Tb_);
        Tc_     = reader.readNonNegative(Params::Tc).value_or(Tc_);
        Ka_     = reader.readReal(Params::Ka).value_or(Ka_);
        Ta_     = reader.readNonNegative(Params::Ta).value_or(Ta_);
        Vrmax_  = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_  = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Efdmax_ = reader.readReal(Params::Efdmax).value_or(Efdmax_);
        Efdmin_ = reader.readReal(Params::Efdmin).value_or(Efdmin_);
        Kc_     = reader.readNonNegative(Params::Kc).value_or(Kc_);
        Kf_     = reader.readReal(Params::Kf).value_or(Kf_);
        Tf_     = reader.readNonNegative(Params::Tf).value_or(Tf_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Bpafj<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[static_cast<size_t>(BpafjInternalVariables::EFD)]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[static_cast<size_t>(BpafjInternalVariables::VR)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Bpafj<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Bpafj: Tr, Tb, Ta, and Tf below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Bpafj<scalar_type, index_type>::setDerivedParameters()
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
      scalar_type& Bpafj<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Bpafj<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
