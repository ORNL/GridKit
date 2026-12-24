/**
 * @file Ieet1bImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the IEET1B exciter model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>
#include <limits>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/IEET1B/Ieet1b.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/IEET1B/Ieet1bData.hpp>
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
       * @brief Construct a IEET1B exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Ieet1b<scalar_type, index_type>::Ieet1b(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Ieet1bInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Ieet1b<scalar_type, index_type>::~Ieet1b()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Ieet1b<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Ieet1b<scalar_type, index_type>::allocate()
      {
        const auto EFD = static_cast<size_t>(Ieet1bInternalVariables::EFD);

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

        const auto signal_size = Utilities::enum_size<Ieet1bExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Ieet1bSignalOutputs::efd>())
        {
          port.link(&y[EFD], &(this->getVariableIndex(static_cast<IdxT>(EFD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the IEET1B configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Ieet1b<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Ieet1b");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Ka_ > ZERO<RealT>, "Ka must be positive");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(Vsmin_ < ZERO<RealT> && Vsmax_ > ZERO<RealT>, "Vsmin must be negative and Vsmax positive");
        checks.check(Switch_ == static_cast<IdxT>(0) || Switch_ == static_cast<IdxT>(1), "Switch must be 0 or 1");
        checks.check(Xe_ == ZERO<RealT> || (ports_.in.template get<Ieet1bSignalInputs::ir>().connected() && ports_.in.template get<Ieet1bSignalInputs::ii>().connected()), "ir and ii signals are required when Xe is nonzero");

        const bool sb_disabled = SE1_ == ZERO<RealT> && SE2_ == ZERO<RealT>;
        const bool sb_ordered  = (E2_ > E1_ && SE2_ > SE1_) || (E2_ < E1_ && SE2_ < SE1_);
        checks.check(SE1_ >= ZERO<RealT> && SE2_ >= ZERO<RealT>, "SE1 and SE2 must be non-negative");
        checks.check(sb_disabled || (E1_ > ZERO<RealT> && E2_ > ZERO<RealT> && sb_ordered), "E1/E2 must be positive and ordered consistently with SE1/SE2");
        checks.check(ports_.out.template get<Ieet1bSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        auto check_attached_signal = [&]<Ieet1bSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Ieet1bSignalInputs::ir>("ir");
        check_attached_signal.template operator()<Ieet1bSignalInputs::ii>("ii");
        check_attached_signal.template operator()<Ieet1bSignalInputs::vref>("vref");
        check_attached_signal.template operator()<Ieet1bSignalInputs::bias>("bias");
        check_attached_signal.template operator()<Ieet1bSignalInputs::vs>("vs");

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Ieet1b<scalar_type, index_type>::initialize()
      {
        const auto EFD  = static_cast<size_t>(Ieet1bInternalVariables::EFD);
        const auto VT   = static_cast<size_t>(Ieet1bInternalVariables::VT);
        const auto VR   = static_cast<size_t>(Ieet1bInternalVariables::VR);
        const auto VREG = static_cast<size_t>(Ieet1bInternalVariables::VREG);
        const auto XF   = static_cast<size_t>(Ieet1bInternalVariables::XF);
        const auto EV   = static_cast<size_t>(Ieet1bInternalVariables::EV);
        const auto VFE  = static_cast<size_t>(Ieet1bInternalVariables::VFE);

        if (!this->verifyAndLog())
        {
          Log::error() << "Ieet1b: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const ScalarT ec = std::sqrt(Vr() * Vr() + Vi() * Vi());
        const ScalarT efd{efd_};
        const ScalarT ir{this->toComponentBase(ir_)};
        const ScalarT ii{this->toComponentBase(ii_)};
        const ScalarT vref{vref_};

        const ScalarT imag       = std::sqrt(ir * ir + ii * ii + std::numeric_limits<RealT>::epsilon());
        const ScalarT vt         = ec + Xe_ * imag;
        const ScalarT saturation = SB_ * Math::qramp(efd - SA_);

        Keff_ = Ke_;
        if (Ke_ == ZERO<RealT>)
        {
          Keff_ = static_cast<RealT>((Vrmax_ / static_cast<RealT>(10.0) - saturation) / efd);
        }

        const ScalarT vfe    = Keff_ * efd + SB_ * Math::qramp(efd - SA_);
        const ScalarT source = vfe + sw_on_ * (efd - vfe);

        y[EFD]  = efd_;
        y[VT]   = vt;
        y[VR]   = vfe;
        y[VREG] = vfe;
        y[XF]   = source;
        y[EV]   = Math::clamp(vref - vt, Vsmin_, Vsmax_);
        y[VFE]  = vfe;

        ports_.in.template get<Ieet1bSignalInputs::ir>().writeValue(ScalarT{ir_});
        ports_.in.template get<Ieet1bSignalInputs::ii>().writeValue(ScalarT{ii_});
        ports_.in.template get<Ieet1bSignalInputs::vref>().writeValue(ScalarT{vref_});
        ports_.in.template get<Ieet1bSignalInputs::bias>().writeValue(ScalarT{bias_});
        ports_.in.template get<Ieet1bSignalInputs::vs>().writeValue(ScalarT{vs_});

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
      int Ieet1b<scalar_type, index_type>::tagDifferentiable()
      {
        const auto EFD  = static_cast<size_t>(Ieet1bInternalVariables::EFD);
        const auto VT   = static_cast<size_t>(Ieet1bInternalVariables::VT);
        const auto VR   = static_cast<size_t>(Ieet1bInternalVariables::VR);
        const auto VREG = static_cast<size_t>(Ieet1bInternalVariables::VREG);
        const auto XF   = static_cast<size_t>(Ieet1bInternalVariables::XF);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[EFD]  = true;
        tag_[VT]   = true;
        tag_[VR]   = true;
        tag_[VREG] = true;
        tag_[XF]   = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Ieet1b<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Ieet1b<scalar_type, index_type>::setSignalIndices()
      {
        const auto IR   = static_cast<size_t>(Ieet1bExternalVariables::IR);
        const auto II   = static_cast<size_t>(Ieet1bExternalVariables::II);
        const auto VREF = static_cast<size_t>(Ieet1bExternalVariables::VREF);
        const auto BIAS = static_cast<size_t>(Ieet1bExternalVariables::BIAS);
        const auto VS   = static_cast<size_t>(Ieet1bExternalVariables::VS);

        ws_indices_[IR]   = ports_.in.template get<Ieet1bSignalInputs::ir>().signalVariableIndex();
        ws_indices_[II]   = ports_.in.template get<Ieet1bSignalInputs::ii>().signalVariableIndex();
        ws_indices_[VREF] = ports_.in.template get<Ieet1bSignalInputs::vref>().signalVariableIndex();
        ws_indices_[BIAS] = ports_.in.template get<Ieet1bSignalInputs::bias>().signalVariableIndex();
        ws_indices_[VS]   = ports_.in.template get<Ieet1bSignalInputs::vs>().signalVariableIndex();

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Ieet1b<scalar_type, index_type>::evaluateResidual()
      {
        const auto IR   = static_cast<size_t>(Ieet1bExternalVariables::IR);
        const auto II   = static_cast<size_t>(Ieet1bExternalVariables::II);
        const auto VREF = static_cast<size_t>(Ieet1bExternalVariables::VREF);
        const auto BIAS = static_cast<size_t>(Ieet1bExternalVariables::BIAS);
        const auto VS   = static_cast<size_t>(Ieet1bExternalVariables::VS);

        auto* ws = ws_.getData();

        ws[IR]   = ports_.in.template get<Ieet1bSignalInputs::ir>().readSignal();
        ws[II]   = ports_.in.template get<Ieet1bSignalInputs::ii>().readSignal();
        ws[VREF] = ports_.in.template get<Ieet1bSignalInputs::vref>().readSignal();
        ws[BIAS] = ports_.in.template get<Ieet1bSignalInputs::bias>().readSignal();
        ws[VS]   = ports_.in.template get<Ieet1bSignalInputs::vs>().readSignal();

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
      const Model::VariableMonitorBase* Ieet1b<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Ieet1b<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto EFD  = static_cast<size_t>(Ieet1bInternalVariables::EFD);
        const auto VT   = static_cast<size_t>(Ieet1bInternalVariables::VT);
        const auto VR   = static_cast<size_t>(Ieet1bInternalVariables::VR);
        const auto VREG = static_cast<size_t>(Ieet1bInternalVariables::VREG);
        const auto XF   = static_cast<size_t>(Ieet1bInternalVariables::XF);
        const auto EV   = static_cast<size_t>(Ieet1bInternalVariables::EV);
        const auto VFE  = static_cast<size_t>(Ieet1bInternalVariables::VFE);

        const auto IR   = static_cast<size_t>(Ieet1bExternalVariables::IR);
        const auto II   = static_cast<size_t>(Ieet1bExternalVariables::II);
        const auto VREF = static_cast<size_t>(Ieet1bExternalVariables::VREF);
        const auto BIAS = static_cast<size_t>(Ieet1bExternalVariables::BIAS);
        const auto VS   = static_cast<size_t>(Ieet1bExternalVariables::VS);

        const ScalarT efd  = y[EFD];
        const ScalarT vt   = y[VT];
        const ScalarT vr   = y[VR];
        const ScalarT vreg = y[VREG];
        const ScalarT xf   = y[XF];
        const ScalarT ev   = y[EV];
        const ScalarT vfe  = y[VFE];

        const ScalarT efd_dot  = yp[EFD];
        const ScalarT vt_dot   = yp[VT];
        const ScalarT vr_dot   = yp[VR];
        const ScalarT vreg_dot = yp[VREG];
        const ScalarT xf_dot   = yp[XF];

        const ScalarT ir   = this->toComponentBase(ws[IR]);
        const ScalarT ii   = this->toComponentBase(ws[II]);
        const ScalarT vref = ws[VREF];
        const ScalarT bias = ws[BIAS];
        const ScalarT vs   = ws[VS];

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);

        const ScalarT imag   = std::sqrt(ir * ir + ii * ii + std::numeric_limits<RealT>::epsilon());
        const ScalarT source = vreg + sw_on_ * (efd - vreg);
        const ScalarT vf     = KF1_ / Tf1_ * (source - xf);

        f[EFD]  = -efd_dot + (vreg - vfe) / Te_;
        f[VT]   = -vt_dot + (ec + Xe_ * imag - vt) / Tr_;
        f[VR]   = -vr_dot + Math::antiwindup(vr, (Ka_ * (ev + bias + vs - vf) - vr) / Ta1_, Vrmin_, Vrmax_);
        f[VREG] = -vreg_dot + (vr - vreg) / Ta2_;
        f[XF]   = -xf_dot + (source - xf) / Tf1_;
        f[EV]   = -ev + Math::clamp(vref - vt, Vsmin_, Vsmax_);
        f[VFE]  = -vfe + Keff_ * efd + SB_ * Math::qramp(efd - SA_);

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
      void Ieet1b<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Ieet1b");
        const Model::ParameterReader    reader(data, "Ieet1b");

        efd_  = initial_values.readReal(InitialValue::efd).value_or(efd_);
        ir_   = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_   = initial_values.readReal(InitialValue::ii).value_or(ii_);
        vref_ = initial_values.readReal(InitialValue::vref).value_or(vref_);
        bias_ = initial_values.readReal(InitialValue::bias).value_or(bias_);
        vs_   = initial_values.readReal(InitialValue::vs).value_or(vs_);

        mva_    = reader.readReal(Params::mva).value_or(mva_);
        Tr_     = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Vsmax_  = reader.readReal(Params::Vsmax).value_or(Vsmax_);
        Vsmin_  = reader.readReal(Params::Vsmin).value_or(Vsmin_);
        Ka_     = reader.readReal(Params::Ka).value_or(Ka_);
        Ta1_    = reader.readNonNegative(Params::Ta1).value_or(Ta1_);
        Vrmax_  = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_  = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Ta2_    = reader.readNonNegative(Params::Ta2).value_or(Ta2_);
        KF1_    = reader.readReal(Params::KF1).value_or(KF1_);
        Tf1_    = reader.readNonNegative(Params::Tf1).value_or(Tf1_);
        Ke_     = reader.readReal(Params::Ke).value_or(Ke_);
        Te_     = reader.readNonNegative(Params::Te).value_or(Te_);
        E1_     = reader.readReal(Params::E1).value_or(E1_);
        SE1_    = reader.readReal(Params::SE1).value_or(SE1_);
        E2_     = reader.readReal(Params::E2).value_or(E2_);
        SE2_    = reader.readReal(Params::SE2).value_or(SE2_);
        Switch_ = reader.readInteger(Params::Switch).value_or(Switch_);
        Xe_     = reader.readNonNegative(Params::Xe).value_or(Xe_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Ieet1b<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[static_cast<size_t>(Ieet1bInternalVariables::EFD)]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[static_cast<size_t>(Ieet1bInternalVariables::VR)]; });
        monitor_->set(Variable::ev, [this]
                      { return y_.getData()[static_cast<size_t>(Ieet1bInternalVariables::EV)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Ieet1b<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Ieet1b: Tr, Ta1, Ta2, Tf1, and Te below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Ieet1b<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tr_ < TIME_CONSTANT_MINIMUM || Ta1_ < TIME_CONSTANT_MINIMUM || Ta2_ < TIME_CONSTANT_MINIMUM || Tf1_ < TIME_CONSTANT_MINIMUM || Te_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tr_  = std::max(Tr_, TIME_CONSTANT_MINIMUM);
        Ta1_ = std::max(Ta1_, TIME_CONSTANT_MINIMUM);
        Ta2_ = std::max(Ta2_, TIME_CONSTANT_MINIMUM);
        Tf1_ = std::max(Tf1_, TIME_CONSTANT_MINIMUM);
        Te_  = std::max(Te_, TIME_CONSTANT_MINIMUM);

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

        if (Switch_ == static_cast<IdxT>(1))
        {
          sw_on_ = ONE<RealT>;
        }
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Ieet1b<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Ieet1b<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
