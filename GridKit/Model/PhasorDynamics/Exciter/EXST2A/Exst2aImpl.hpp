/**
 * @file Exst2aImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the EXST2A exciter model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>
#include <numbers>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXST2A/Exst2a.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXST2A/Exst2aData.hpp>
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
       * @brief Construct a EXST2A exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Exst2a<scalar_type, index_type>::Exst2a(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Exst2aInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Exst2a<scalar_type, index_type>::~Exst2a()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Exst2a<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Exst2a<scalar_type, index_type>::allocate()
      {
        const auto EFD = static_cast<size_t>(Exst2aInternalVariables::EFD);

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

        const auto signal_size = Utilities::enum_size<Exst2aExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Exst2aSignalOutputs::efd>())
        {
          port.link(&y[EFD], &(this->getVariableIndex(static_cast<IdxT>(EFD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the EXST2A configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Exst2a<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Exst2a");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Ka_ > ZERO<RealT>, "Ka must be positive");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(Efdmax_ > ZERO<RealT>, "Efdmax must be positive");
        checks.check(src_on_ * Kc_ == ZERO<RealT> || ports_.in.template get<Exst2aSignalInputs::ifd>().connected(), "ifd signal is required when Kc is nonzero");
        checks.check(Ki_ == ZERO<RealT> || (ports_.in.template get<Exst2aSignalInputs::ir>().connected() && ports_.in.template get<Exst2aSignalInputs::ii>().connected()), "ir and ii signals are required when Ki is nonzero");
        checks.check(ports_.out.template get<Exst2aSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        auto check_attached_signal = [&]<Exst2aSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Exst2aSignalInputs::ir>("ir");
        check_attached_signal.template operator()<Exst2aSignalInputs::ii>("ii");
        check_attached_signal.template operator()<Exst2aSignalInputs::ifd>("ifd");
        check_attached_signal.template operator()<Exst2aSignalInputs::vref>("vref");
        check_attached_signal.template operator()<Exst2aSignalInputs::vs>("vs");
        check_attached_signal.template operator()<Exst2aSignalInputs::vuel>("vuel");
        check_attached_signal.template operator()<Exst2aSignalInputs::voel>("voel");

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Exst2a<scalar_type, index_type>::initialize()
      {
        const auto EFD = static_cast<size_t>(Exst2aInternalVariables::EFD);
        const auto VC  = static_cast<size_t>(Exst2aInternalVariables::VC);
        const auto VR  = static_cast<size_t>(Exst2aInternalVariables::VR);
        const auto XF  = static_cast<size_t>(Exst2aInternalVariables::XF);
        const auto XLL = static_cast<size_t>(Exst2aInternalVariables::XLL);
        const auto EV  = static_cast<size_t>(Exst2aInternalVariables::EV);
        const auto VB  = static_cast<size_t>(Exst2aInternalVariables::VB);

        if (!this->verifyAndLog())
        {
          Log::error() << "Exst2a: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const ScalarT vtr = Vr();
        const ScalarT vti = Vi();
        const ScalarT ec  = std::sqrt(vtr * vtr + vti * vti);
        const ScalarT efd{efd_};
        const ScalarT ir{this->toComponentBase(ir_)};
        const ScalarT ii{this->toComponentBase(ii_)};
        const ScalarT ifd{ifd_};
        const ScalarT vref{vref_};
        const ScalarT vs{vs_};
        const ScalarT vuel{vuel_};
        const ScalarT voel{voel_};

        if (ports_.in.template get<Exst2aSignalInputs::vuel>().connected())
        {
          vuel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Exst2aSignalInputs::voel>().connected())
        {
          voel_on_ = ONE<RealT>;
        }

        const ScalarT vei = Kp_ * vti + Ki_ * ir;
        const ScalarT ver = Kp_ * vtr - Ki_ * ii;
        const ScalarT ve  = std::sqrt(ver * ver + vei * vei + ONE<RealT> - src_on_);
        const ScalarT ev  = vref + vs + vuel_on_ * vuel + voel_on_ * voel - ec;

        y[EFD] = efd_;
        y[VC]  = ec;
        y[VR]  = std::clamp(static_cast<RealT>(Ka_ * ev), Vrmin_, Vrmax_);
        y[XF]  = efd;
        y[XLL] = ev;
        y[EV]  = ev;
        y[VB]  = src_on_ * ve * rectifier(Kc_ * ifd / ve) + ONE<RealT> - src_on_;

        ports_.in.template get<Exst2aSignalInputs::ir>().writeValue(ScalarT{ir_});
        ports_.in.template get<Exst2aSignalInputs::ii>().writeValue(ScalarT{ii_});
        ports_.in.template get<Exst2aSignalInputs::ifd>().writeValue(ScalarT{ifd_});
        ports_.in.template get<Exst2aSignalInputs::vref>().writeValue(ScalarT{vref_});
        ports_.in.template get<Exst2aSignalInputs::vs>().writeValue(ScalarT{vs_});
        ports_.in.template get<Exst2aSignalInputs::vuel>().writeValue(ScalarT{vuel_});
        ports_.in.template get<Exst2aSignalInputs::voel>().writeValue(ScalarT{voel_});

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
      int Exst2a<scalar_type, index_type>::tagDifferentiable()
      {
        const auto EFD = static_cast<size_t>(Exst2aInternalVariables::EFD);
        const auto VC  = static_cast<size_t>(Exst2aInternalVariables::VC);
        const auto VR  = static_cast<size_t>(Exst2aInternalVariables::VR);
        const auto XF  = static_cast<size_t>(Exst2aInternalVariables::XF);
        const auto XLL = static_cast<size_t>(Exst2aInternalVariables::XLL);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[EFD] = true;
        tag_[VC]  = true;
        tag_[VR]  = true;
        tag_[XF]  = true;
        tag_[XLL] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Exst2a<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Exst2a<scalar_type, index_type>::setSignalIndices()
      {
        const auto IR   = static_cast<size_t>(Exst2aExternalVariables::IR);
        const auto II   = static_cast<size_t>(Exst2aExternalVariables::II);
        const auto IFD  = static_cast<size_t>(Exst2aExternalVariables::IFD);
        const auto VREF = static_cast<size_t>(Exst2aExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Exst2aExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(Exst2aExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(Exst2aExternalVariables::VOEL);

        ws_indices_[IR]   = ports_.in.template get<Exst2aSignalInputs::ir>().signalVariableIndex();
        ws_indices_[II]   = ports_.in.template get<Exst2aSignalInputs::ii>().signalVariableIndex();
        ws_indices_[IFD]  = ports_.in.template get<Exst2aSignalInputs::ifd>().signalVariableIndex();
        ws_indices_[VREF] = ports_.in.template get<Exst2aSignalInputs::vref>().signalVariableIndex();
        ws_indices_[VS]   = ports_.in.template get<Exst2aSignalInputs::vs>().signalVariableIndex();
        ws_indices_[VUEL] = ports_.in.template get<Exst2aSignalInputs::vuel>().signalVariableIndex();
        ws_indices_[VOEL] = ports_.in.template get<Exst2aSignalInputs::voel>().signalVariableIndex();

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Exst2a<scalar_type, index_type>::evaluateResidual()
      {
        const auto IR   = static_cast<size_t>(Exst2aExternalVariables::IR);
        const auto II   = static_cast<size_t>(Exst2aExternalVariables::II);
        const auto IFD  = static_cast<size_t>(Exst2aExternalVariables::IFD);
        const auto VREF = static_cast<size_t>(Exst2aExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Exst2aExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(Exst2aExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(Exst2aExternalVariables::VOEL);

        auto* ws = ws_.getData();

        ws[IR]   = ports_.in.template get<Exst2aSignalInputs::ir>().readSignal();
        ws[II]   = ports_.in.template get<Exst2aSignalInputs::ii>().readSignal();
        ws[IFD]  = ports_.in.template get<Exst2aSignalInputs::ifd>().readSignal();
        ws[VREF] = ports_.in.template get<Exst2aSignalInputs::vref>().readSignal();
        ws[VS]   = ports_.in.template get<Exst2aSignalInputs::vs>().readSignal();
        ws[VUEL] = ports_.in.template get<Exst2aSignalInputs::vuel>().readSignal();
        ws[VOEL] = ports_.in.template get<Exst2aSignalInputs::voel>().readSignal();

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
      const Model::VariableMonitorBase* Exst2a<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Exst2a<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto EFD = static_cast<size_t>(Exst2aInternalVariables::EFD);
        const auto VC  = static_cast<size_t>(Exst2aInternalVariables::VC);
        const auto VR  = static_cast<size_t>(Exst2aInternalVariables::VR);
        const auto XF  = static_cast<size_t>(Exst2aInternalVariables::XF);
        const auto XLL = static_cast<size_t>(Exst2aInternalVariables::XLL);
        const auto EV  = static_cast<size_t>(Exst2aInternalVariables::EV);
        const auto VB  = static_cast<size_t>(Exst2aInternalVariables::VB);

        const auto IR   = static_cast<size_t>(Exst2aExternalVariables::IR);
        const auto II   = static_cast<size_t>(Exst2aExternalVariables::II);
        const auto IFD  = static_cast<size_t>(Exst2aExternalVariables::IFD);
        const auto VREF = static_cast<size_t>(Exst2aExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Exst2aExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(Exst2aExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(Exst2aExternalVariables::VOEL);

        const ScalarT efd = y[EFD];
        const ScalarT vc  = y[VC];
        const ScalarT vr  = y[VR];
        const ScalarT xf  = y[XF];
        const ScalarT xll = y[XLL];
        const ScalarT ev  = y[EV];
        const ScalarT vb  = y[VB];

        const ScalarT efd_dot = yp[EFD];
        const ScalarT vc_dot  = yp[VC];
        const ScalarT vr_dot  = yp[VR];
        const ScalarT xf_dot  = yp[XF];
        const ScalarT xll_dot = yp[XLL];

        const ScalarT ir   = this->toComponentBase(ws[IR]);
        const ScalarT ii   = this->toComponentBase(ws[II]);
        const ScalarT ifd  = ws[IFD];
        const ScalarT vref = ws[VREF];
        const ScalarT vs   = ws[VS];
        const ScalarT vuel = ws[VUEL];
        const ScalarT voel = ws[VOEL];

        const ScalarT ec  = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);
        const ScalarT vtr = wb[0];
        const ScalarT vti = wb[1];

        const ScalarT vf  = Kf_ / Tf_ * (efd - xf);
        const ScalarT ver = Kp_ * vtr - Ki_ * ii;
        const ScalarT vei = Kp_ * vti + Ki_ * ir;
        const ScalarT ve  = std::sqrt(ver * ver + vei * vei + ONE<RealT> - src_on_);

        f[EFD] = -efd_dot + Math::antiwindup(efd, (vr * vb - Ke_ * efd) / Te_, ZERO<RealT>, Efdmax_);
        f[VC]  = -vc_dot + (ec - vc) / Tr_;
        f[VR]  = -vr_dot + Math::antiwindup(vr, (Ka_ * Math::leadlag(ev, xll, Tc_, Tb_) - vr) / Ta_, Vrmin_, Vrmax_);
        f[XF]  = -xf_dot + (efd - xf) / Tf_;
        f[XLL] = -xll_dot + (ev - xll) / Tb_;
        f[EV]  = -ev + vref + vs + vuel_on_ * vuel + voel_on_ * voel - vc - vf;
        f[VB]  = -vb + src_on_ * ve * rectifier(Kc_ * ifd / ve) + ONE<RealT> - src_on_;

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Rectifier loading factor
       *
       * Smooth form of the three-mode commutation characteristic. Its pieces meet at the mode boundaries.
       *
       * @param[in] in Normalized field current.
       * @return Rectifier loading factor.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Exst2a<scalar_type, index_type>::rectifier(ScalarT in)
      {
        const RealT   sqrt3 = std::numbers::sqrt3_v<RealT>;
        const RealT   in1   = static_cast<RealT>(0.25) * sqrt3;
        const RealT   in2   = static_cast<RealT>(0.75);
        const ScalarT mode1 = Math::clamp(in, ZERO<RealT>, in1);
        const ScalarT mode2 = Math::clamp(in, in1, in2);
        const ScalarT mode3 = Math::clamp(in, in2, ONE<RealT>);
        return ONE<RealT> - mode1 / sqrt3 + std::sqrt(in2 - mode2 * mode2) - in2 - sqrt3 * (mode3 - in2);
      }

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Exst2a<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Exst2a");
        const Model::ParameterReader    reader(data, "Exst2a");

        efd_  = initial_values.readReal(InitialValue::efd).value_or(efd_);
        ir_   = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_   = initial_values.readReal(InitialValue::ii).value_or(ii_);
        ifd_  = initial_values.readReal(InitialValue::ifd).value_or(ifd_);
        vref_ = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vs_   = initial_values.readReal(InitialValue::vs).value_or(vs_);
        vuel_ = initial_values.readReal(InitialValue::vuel).value_or(vuel_);
        voel_ = initial_values.readReal(InitialValue::voel).value_or(voel_);

        mva_    = reader.readReal(Params::mva).value_or(mva_);
        Tr_     = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Ka_     = reader.readReal(Params::Ka).value_or(Ka_);
        Ta_     = reader.readNonNegative(Params::Ta).value_or(Ta_);
        Vrmax_  = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_  = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Ke_     = reader.readReal(Params::Ke).value_or(Ke_);
        Te_     = reader.readNonNegative(Params::Te).value_or(Te_);
        Kf_     = reader.readReal(Params::Kf).value_or(Kf_);
        Tf_     = reader.readNonNegative(Params::Tf).value_or(Tf_);
        Kp_     = reader.readNonNegative(Params::Kp).value_or(Kp_);
        Ki_     = reader.readNonNegative(Params::Ki).value_or(Ki_);
        Kc_     = reader.readNonNegative(Params::Kc).value_or(Kc_);
        Efdmax_ = reader.readReal(Params::Efdmax).value_or(Efdmax_);
        Tb_     = reader.readNonNegative(Params::Tb).value_or(Tb_);
        Tc_     = reader.readNonNegative(Params::Tc).value_or(Tc_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Exst2a<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[static_cast<size_t>(Exst2aInternalVariables::EFD)]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[static_cast<size_t>(Exst2aInternalVariables::VR)]; });
        monitor_->set(Variable::vb, [this]
                      { return y_.getData()[static_cast<size_t>(Exst2aInternalVariables::VB)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Exst2a<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Exst2a: Tr, Ta, Te, Tf, and Tb below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Exst2a<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tr_ < TIME_CONSTANT_MINIMUM || Ta_ < TIME_CONSTANT_MINIMUM || Te_ < TIME_CONSTANT_MINIMUM || Tf_ < TIME_CONSTANT_MINIMUM || Tb_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tr_ = std::max(Tr_, TIME_CONSTANT_MINIMUM);
        Ta_ = std::max(Ta_, TIME_CONSTANT_MINIMUM);
        Te_ = std::max(Te_, TIME_CONSTANT_MINIMUM);
        Tf_ = std::max(Tf_, TIME_CONSTANT_MINIMUM);
        Tb_ = std::max(Tb_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        if (Kp_ != ZERO<RealT> || Ki_ != ZERO<RealT>)
        {
          src_on_ = ONE<RealT>;
        }
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Exst2a<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Exst2a<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
