/**
 * @file Ieeet3Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the IEEET3 exciter model.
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
#include <GridKit/Model/PhasorDynamics/Exciter/IEEET3/Ieeet3.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/IEEET3/Ieeet3Data.hpp>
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
       * @brief Construct a IEEET3 exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Ieeet3<scalar_type, index_type>::Ieeet3(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Ieeet3InternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Ieeet3<scalar_type, index_type>::~Ieeet3()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Ieeet3<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Ieeet3<scalar_type, index_type>::allocate()
      {
        const auto EFD = static_cast<size_t>(Ieeet3InternalVariables::EFD);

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

        const auto signal_size = Utilities::enum_size<Ieeet3ExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Ieeet3SignalOutputs::efd>())
        {
          port.link(&y[EFD], &(this->getVariableIndex(static_cast<IdxT>(EFD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the IEEET3 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Ieeet3<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Ieeet3");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Ka_ > ZERO<RealT>, "Ka must be positive");
        checks.check(Ke_ > ZERO<RealT>, "Ke must be positive");
        checks.check(VbMax_ > ZERO<RealT>, "VbMax must be positive");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(Ki_ == ZERO<RealT> || (ports_.in.template get<Ieeet3SignalInputs::ir>().connected() && ports_.in.template get<Ieeet3SignalInputs::ii>().connected()), "ir and ii signals are required when Ki is nonzero");
        checks.check(ports_.out.template get<Ieeet3SignalOutputs::efd>().connected(), "efd output signal must be assigned");
        checks.check(ports_.in.template get<Ieeet3SignalInputs::ifd>().connected(), "ifd input signal must be assigned");

        auto check_attached_signal = [&]<Ieeet3SignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Ieeet3SignalInputs::ir>("ir");
        check_attached_signal.template operator()<Ieeet3SignalInputs::ii>("ii");
        check_attached_signal.template operator()<Ieeet3SignalInputs::ifd>("ifd");
        check_attached_signal.template operator()<Ieeet3SignalInputs::vref>("vref");
        check_attached_signal.template operator()<Ieeet3SignalInputs::vs>("vs");
        check_attached_signal.template operator()<Ieeet3SignalInputs::vuel>("vuel");
        check_attached_signal.template operator()<Ieeet3SignalInputs::voel>("voel");

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Ieeet3<scalar_type, index_type>::initialize()
      {
        const auto EFD = static_cast<size_t>(Ieeet3InternalVariables::EFD);
        const auto VC  = static_cast<size_t>(Ieeet3InternalVariables::VC);
        const auto VR  = static_cast<size_t>(Ieeet3InternalVariables::VR);
        const auto XF  = static_cast<size_t>(Ieeet3InternalVariables::XF);
        const auto EV  = static_cast<size_t>(Ieeet3InternalVariables::EV);
        const auto VX  = static_cast<size_t>(Ieeet3InternalVariables::VX);
        const auto VB  = static_cast<size_t>(Ieeet3InternalVariables::VB);

        if (!this->verifyAndLog())
        {
          Log::error() << "Ieeet3: cannot initialize with invalid configuration\n";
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

        if (ports_.in.template get<Ieeet3SignalInputs::vuel>().connected())
        {
          vuel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Ieeet3SignalInputs::voel>().connected())
        {
          voel_on_ = ONE<RealT>;
        }

        const ScalarT vdrop{static_cast<RealT>(0.78) * ifd};
        const ScalarT vthi = Kp_ * vti + Ki_ * ir;
        const ScalarT vthr = Kp_ * vtr - Ki_ * ii;
        const ScalarT vx   = std::sqrt(Math::ramp(vthr * vthr + vthi * vthi - vdrop * vdrop) + std::numeric_limits<RealT>::epsilon());
        const ScalarT ev   = vref + vs + vuel_on_ * vuel + voel_on_ * voel - ec;
        const ScalarT vr{std::clamp(static_cast<RealT>(Ka_ * ev), Vrmin_, Vrmax_)};

        y[EFD] = efd_;
        y[VC]  = ec;
        y[VR]  = vr;
        y[XF]  = efd;
        y[EV]  = ev;
        y[VX]  = vx;
        y[VB]  = Math::clamp(vr + vx, ZERO<RealT>, VbMax_);

        ports_.in.template get<Ieeet3SignalInputs::ir>().writeValue(ScalarT{ir_});
        ports_.in.template get<Ieeet3SignalInputs::ii>().writeValue(ScalarT{ii_});
        ports_.in.template get<Ieeet3SignalInputs::ifd>().writeValue(ScalarT{ifd_});
        ports_.in.template get<Ieeet3SignalInputs::vref>().writeValue(ScalarT{vref_});
        ports_.in.template get<Ieeet3SignalInputs::vs>().writeValue(ScalarT{vs_});
        ports_.in.template get<Ieeet3SignalInputs::vuel>().writeValue(ScalarT{vuel_});
        ports_.in.template get<Ieeet3SignalInputs::voel>().writeValue(ScalarT{voel_});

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
      int Ieeet3<scalar_type, index_type>::tagDifferentiable()
      {
        const auto EFD = static_cast<size_t>(Ieeet3InternalVariables::EFD);
        const auto VC  = static_cast<size_t>(Ieeet3InternalVariables::VC);
        const auto VR  = static_cast<size_t>(Ieeet3InternalVariables::VR);
        const auto XF  = static_cast<size_t>(Ieeet3InternalVariables::XF);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[EFD] = true;
        tag_[VC]  = true;
        tag_[VR]  = true;
        tag_[XF]  = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Ieeet3<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Ieeet3<scalar_type, index_type>::setSignalIndices()
      {
        const auto IR   = static_cast<size_t>(Ieeet3ExternalVariables::IR);
        const auto II   = static_cast<size_t>(Ieeet3ExternalVariables::II);
        const auto IFD  = static_cast<size_t>(Ieeet3ExternalVariables::IFD);
        const auto VREF = static_cast<size_t>(Ieeet3ExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Ieeet3ExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(Ieeet3ExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(Ieeet3ExternalVariables::VOEL);

        ws_indices_[IR]   = ports_.in.template get<Ieeet3SignalInputs::ir>().signalVariableIndex();
        ws_indices_[II]   = ports_.in.template get<Ieeet3SignalInputs::ii>().signalVariableIndex();
        ws_indices_[IFD]  = ports_.in.template get<Ieeet3SignalInputs::ifd>().signalVariableIndex();
        ws_indices_[VREF] = ports_.in.template get<Ieeet3SignalInputs::vref>().signalVariableIndex();
        ws_indices_[VS]   = ports_.in.template get<Ieeet3SignalInputs::vs>().signalVariableIndex();
        ws_indices_[VUEL] = ports_.in.template get<Ieeet3SignalInputs::vuel>().signalVariableIndex();
        ws_indices_[VOEL] = ports_.in.template get<Ieeet3SignalInputs::voel>().signalVariableIndex();

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Ieeet3<scalar_type, index_type>::evaluateResidual()
      {
        const auto IR   = static_cast<size_t>(Ieeet3ExternalVariables::IR);
        const auto II   = static_cast<size_t>(Ieeet3ExternalVariables::II);
        const auto IFD  = static_cast<size_t>(Ieeet3ExternalVariables::IFD);
        const auto VREF = static_cast<size_t>(Ieeet3ExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Ieeet3ExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(Ieeet3ExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(Ieeet3ExternalVariables::VOEL);

        auto* ws = ws_.getData();

        ws[IR]   = ports_.in.template get<Ieeet3SignalInputs::ir>().readSignal();
        ws[II]   = ports_.in.template get<Ieeet3SignalInputs::ii>().readSignal();
        ws[IFD]  = ports_.in.template get<Ieeet3SignalInputs::ifd>().readSignal();
        ws[VREF] = ports_.in.template get<Ieeet3SignalInputs::vref>().readSignal();
        ws[VS]   = ports_.in.template get<Ieeet3SignalInputs::vs>().readSignal();
        ws[VUEL] = ports_.in.template get<Ieeet3SignalInputs::vuel>().readSignal();
        ws[VOEL] = ports_.in.template get<Ieeet3SignalInputs::voel>().readSignal();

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
      const Model::VariableMonitorBase* Ieeet3<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Ieeet3<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto EFD = static_cast<size_t>(Ieeet3InternalVariables::EFD);
        const auto VC  = static_cast<size_t>(Ieeet3InternalVariables::VC);
        const auto VR  = static_cast<size_t>(Ieeet3InternalVariables::VR);
        const auto XF  = static_cast<size_t>(Ieeet3InternalVariables::XF);
        const auto EV  = static_cast<size_t>(Ieeet3InternalVariables::EV);
        const auto VX  = static_cast<size_t>(Ieeet3InternalVariables::VX);
        const auto VB  = static_cast<size_t>(Ieeet3InternalVariables::VB);

        const auto IR   = static_cast<size_t>(Ieeet3ExternalVariables::IR);
        const auto II   = static_cast<size_t>(Ieeet3ExternalVariables::II);
        const auto IFD  = static_cast<size_t>(Ieeet3ExternalVariables::IFD);
        const auto VREF = static_cast<size_t>(Ieeet3ExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Ieeet3ExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(Ieeet3ExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(Ieeet3ExternalVariables::VOEL);

        const ScalarT efd = y[EFD];
        const ScalarT vc  = y[VC];
        const ScalarT vr  = y[VR];
        const ScalarT xf  = y[XF];
        const ScalarT ev  = y[EV];
        const ScalarT vx  = y[VX];
        const ScalarT vb  = y[VB];

        const ScalarT efd_dot = yp[EFD];
        const ScalarT vc_dot  = yp[VC];
        const ScalarT vr_dot  = yp[VR];
        const ScalarT xf_dot  = yp[XF];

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

        const ScalarT vf    = Kf_ / Tf_ * (efd - xf);
        const ScalarT vthr  = Kp_ * vtr - Ki_ * ii;
        const ScalarT vthi  = Kp_ * vti + Ki_ * ir;
        const ScalarT vdrop = static_cast<RealT>(0.78) * ifd;

        f[EFD] = -efd_dot + (vb - Ke_ * efd) / Te_;
        f[VC]  = -vc_dot + (ec - vc) / Tr_;
        f[VR]  = -vr_dot + Math::antiwindup(vr, (Ka_ * ev - vr) / Ta_, Vrmin_, Vrmax_);
        f[XF]  = -xf_dot + (efd - xf) / Tf_;
        f[EV]  = -ev + vref + vs + vuel_on_ * vuel + voel_on_ * voel - vc - vf;
        f[VX]  = -vx + std::sqrt(Math::ramp(vthr * vthr + vthi * vthi - vdrop * vdrop) + std::numeric_limits<RealT>::epsilon());
        f[VB]  = -vb + Math::clamp(vr + vx, ZERO<RealT>, VbMax_);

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
      void Ieeet3<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Ieeet3");
        const Model::ParameterReader    reader(data, "Ieeet3");

        efd_  = initial_values.readReal(InitialValue::efd).value_or(efd_);
        ir_   = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_   = initial_values.readReal(InitialValue::ii).value_or(ii_);
        ifd_  = initial_values.readReal(InitialValue::ifd).value_or(ifd_);
        vref_ = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vs_   = initial_values.readReal(InitialValue::vs).value_or(vs_);
        vuel_ = initial_values.readReal(InitialValue::vuel).value_or(vuel_);
        voel_ = initial_values.readReal(InitialValue::voel).value_or(voel_);

        mva_   = reader.readReal(Params::mva).value_or(mva_);
        Tr_    = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Ka_    = reader.readReal(Params::Ka).value_or(Ka_);
        Ta_    = reader.readNonNegative(Params::Ta).value_or(Ta_);
        Vrmax_ = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_ = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Te_    = reader.readNonNegative(Params::Te).value_or(Te_);
        Kf_    = reader.readReal(Params::Kf).value_or(Kf_);
        Tf_    = reader.readNonNegative(Params::Tf).value_or(Tf_);
        Kp_    = reader.readNonNegative(Params::Kp).value_or(Kp_);
        Ki_    = reader.readNonNegative(Params::Ki).value_or(Ki_);
        VbMax_ = reader.readReal(Params::VbMax).value_or(VbMax_);
        Ke_    = reader.readReal(Params::Ke).value_or(Ke_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Ieeet3<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[static_cast<size_t>(Ieeet3InternalVariables::EFD)]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[static_cast<size_t>(Ieeet3InternalVariables::VR)]; });
        monitor_->set(Variable::vb, [this]
                      { return y_.getData()[static_cast<size_t>(Ieeet3InternalVariables::VB)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Ieeet3<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Ieeet3: Tr, Ta, Te, and Tf below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Ieeet3<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tr_ < TIME_CONSTANT_MINIMUM || Ta_ < TIME_CONSTANT_MINIMUM || Te_ < TIME_CONSTANT_MINIMUM || Tf_ < TIME_CONSTANT_MINIMUM)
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

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Ieeet3<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Ieeet3<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
