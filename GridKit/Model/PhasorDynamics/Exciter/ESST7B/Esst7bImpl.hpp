/**
 * @file Esst7bImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the ESST7B exciter model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESST7B/Esst7b.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESST7B/Esst7bData.hpp>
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
       * @brief Construct a ESST7B exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Esst7b<scalar_type, index_type>::Esst7b(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Esst7bInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Esst7b<scalar_type, index_type>::~Esst7b()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Esst7b<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Esst7b<scalar_type, index_type>::allocate()
      {
        const auto EFD = static_cast<size_t>(Esst7bInternalVariables::EFD);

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

        const auto signal_size = Utilities::enum_size<Esst7bExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Esst7bSignalOutputs::efd>())
        {
          port.link(&y[EFD], &(this->getVariableIndex(static_cast<IdxT>(EFD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the ESST7B configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Esst7b<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Esst7b");

        bus_ports_.verify(checks);

        checks.check(Kpa_ > ZERO<RealT>, "Kpa must be positive");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(Vmin_ < Vmax_, "Vmin must be less than Vmax");
        checks.check(UEL_ >= static_cast<IdxT>(0) && UEL_ <= static_cast<IdxT>(3), "UEL must be 0, 1, 2, or 3");
        checks.check(OEL_ >= static_cast<IdxT>(0) && OEL_ <= static_cast<IdxT>(3), "OEL must be 0, 1, 2, or 3");
        checks.check(ports_.out.template get<Esst7bSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        auto check_attached_signal = [&]<Esst7bSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Esst7bSignalInputs::vref>("vref");
        check_attached_signal.template operator()<Esst7bSignalInputs::vs>("vs");
        check_attached_signal.template operator()<Esst7bSignalInputs::vuel>("vuel");
        check_attached_signal.template operator()<Esst7bSignalInputs::voel>("voel");
        check_attached_signal.template operator()<Esst7bSignalInputs::vscl>("vscl");

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Esst7b<scalar_type, index_type>::initialize()
      {
        const auto EFD = static_cast<size_t>(Esst7bInternalVariables::EFD);
        const auto VC  = static_cast<size_t>(Esst7bInternalVariables::VC);
        const auto XG  = static_cast<size_t>(Esst7bInternalVariables::XG);
        const auto XLL = static_cast<size_t>(Esst7bInternalVariables::XLL);
        const auto XF  = static_cast<size_t>(Esst7bInternalVariables::XF);
        const auto VRF = static_cast<size_t>(Esst7bInternalVariables::VRF);
        const auto VPI = static_cast<size_t>(Esst7bInternalVariables::VPI);
        const auto VR  = static_cast<size_t>(Esst7bInternalVariables::VR);

        if (!this->verifyAndLog())
        {
          Log::error() << "Esst7b: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const ScalarT ec = std::sqrt(Vr() * Vr() + Vi() * Vi());
        const ScalarT efd{efd_};
        const ScalarT vref{vref_};
        const ScalarT vs{vs_};
        const ScalarT vuel{vuel_};
        const ScalarT voel{voel_};
        const ScalarT vscl{vscl_};

        if (ports_.in.template get<Esst7bSignalInputs::vuel>().connected())
        {
          vuel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Esst7bSignalInputs::voel>().connected())
        {
          voel_on_ = ONE<RealT>;
        }

        const ScalarT vsum    = vref + vscl + uel1_ * vuel + oel1_ * voel;
        const ScalarT vlv1    = vsum + oel2_ * voel_on_ * (Math::min(vsum, voel) - vsum);
        const ScalarT vhv1    = vlv1 + uel2_ * vuel_on_ * (Math::max(vlv1, vuel) - vlv1);
        const ScalarT vrf     = Math::clamp(vhv1, Vmin_, Vmax_);
        const ScalarT efd_max = ec * Vrmax_;
        const ScalarT efd_min = ec * Vrmin_;
        const ScalarT vp      = Kpa_ * (vrf + vs - ec);
        const ScalarT xf      = Kia_ * efd;
        const ScalarT vhv     = Math::max(vp, efd_min - Kh_ * xf);
        const ScalarT vlv     = Math::min(vhv, efd_max - Kl_ * xf);

        y[EFD] = efd_;
        y[VC]  = ec;
        y[XG]  = ec;
        y[XLL] = vlv;
        y[XF]  = xf;
        y[VRF] = vrf;
        y[VPI] = vlv + xf;
        y[VR]  = efd;

        ports_.in.template get<Esst7bSignalInputs::vref>().writeValue(ScalarT{vref_});
        ports_.in.template get<Esst7bSignalInputs::vs>().writeValue(ScalarT{vs_});
        ports_.in.template get<Esst7bSignalInputs::vuel>().writeValue(ScalarT{vuel_});
        ports_.in.template get<Esst7bSignalInputs::voel>().writeValue(ScalarT{voel_});
        ports_.in.template get<Esst7bSignalInputs::vscl>().writeValue(ScalarT{vscl_});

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
      int Esst7b<scalar_type, index_type>::tagDifferentiable()
      {
        const auto EFD = static_cast<size_t>(Esst7bInternalVariables::EFD);
        const auto VC  = static_cast<size_t>(Esst7bInternalVariables::VC);
        const auto XG  = static_cast<size_t>(Esst7bInternalVariables::XG);
        const auto XLL = static_cast<size_t>(Esst7bInternalVariables::XLL);
        const auto XF  = static_cast<size_t>(Esst7bInternalVariables::XF);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[EFD] = true;
        tag_[VC]  = true;
        tag_[XG]  = true;
        tag_[XLL] = true;
        tag_[XF]  = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Esst7b<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Esst7b<scalar_type, index_type>::setSignalIndices()
      {
        const auto VREF = static_cast<size_t>(Esst7bExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Esst7bExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(Esst7bExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(Esst7bExternalVariables::VOEL);
        const auto VSCL = static_cast<size_t>(Esst7bExternalVariables::VSCL);

        ws_indices_[VREF] = ports_.in.template get<Esst7bSignalInputs::vref>().signalVariableIndex();
        ws_indices_[VS]   = ports_.in.template get<Esst7bSignalInputs::vs>().signalVariableIndex();
        ws_indices_[VUEL] = ports_.in.template get<Esst7bSignalInputs::vuel>().signalVariableIndex();
        ws_indices_[VOEL] = ports_.in.template get<Esst7bSignalInputs::voel>().signalVariableIndex();
        ws_indices_[VSCL] = ports_.in.template get<Esst7bSignalInputs::vscl>().signalVariableIndex();

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Esst7b<scalar_type, index_type>::evaluateResidual()
      {
        const auto VREF = static_cast<size_t>(Esst7bExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Esst7bExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(Esst7bExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(Esst7bExternalVariables::VOEL);
        const auto VSCL = static_cast<size_t>(Esst7bExternalVariables::VSCL);

        auto* ws = ws_.getData();

        ws[VREF] = ports_.in.template get<Esst7bSignalInputs::vref>().readSignal();
        ws[VS]   = ports_.in.template get<Esst7bSignalInputs::vs>().readSignal();
        ws[VUEL] = ports_.in.template get<Esst7bSignalInputs::vuel>().readSignal();
        ws[VOEL] = ports_.in.template get<Esst7bSignalInputs::voel>().readSignal();
        ws[VSCL] = ports_.in.template get<Esst7bSignalInputs::vscl>().readSignal();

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
      const Model::VariableMonitorBase* Esst7b<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Esst7b<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto EFD = static_cast<size_t>(Esst7bInternalVariables::EFD);
        const auto VC  = static_cast<size_t>(Esst7bInternalVariables::VC);
        const auto XG  = static_cast<size_t>(Esst7bInternalVariables::XG);
        const auto XLL = static_cast<size_t>(Esst7bInternalVariables::XLL);
        const auto XF  = static_cast<size_t>(Esst7bInternalVariables::XF);
        const auto VRF = static_cast<size_t>(Esst7bInternalVariables::VRF);
        const auto VPI = static_cast<size_t>(Esst7bInternalVariables::VPI);
        const auto VR  = static_cast<size_t>(Esst7bInternalVariables::VR);

        const auto VREF = static_cast<size_t>(Esst7bExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Esst7bExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(Esst7bExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(Esst7bExternalVariables::VOEL);
        const auto VSCL = static_cast<size_t>(Esst7bExternalVariables::VSCL);

        const ScalarT efd = y[EFD];
        const ScalarT vc  = y[VC];
        const ScalarT xg  = y[XG];
        const ScalarT xll = y[XLL];
        const ScalarT xf  = y[XF];
        const ScalarT vrf = y[VRF];
        const ScalarT vpi = y[VPI];
        const ScalarT vr  = y[VR];

        const ScalarT efd_dot = yp[EFD];
        const ScalarT vc_dot  = yp[VC];
        const ScalarT xg_dot  = yp[XG];
        const ScalarT xll_dot = yp[XLL];
        const ScalarT xf_dot  = yp[XF];

        const ScalarT vref = ws[VREF];
        const ScalarT vs   = ws[VS];
        const ScalarT vuel = ws[VUEL];
        const ScalarT voel = ws[VOEL];
        const ScalarT vscl = ws[VSCL];

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);

        const ScalarT vsum    = vref + vscl + uel1_ * vuel + oel1_ * voel;
        const ScalarT vlv1    = vsum + oel2_ * voel_on_ * (Math::min(vsum, voel) - vsum);
        const ScalarT vhv1    = vlv1 + uel2_ * vuel_on_ * (Math::max(vlv1, vuel) - vlv1);
        const ScalarT efd_min = ec * Vrmin_;
        const ScalarT efd_max = ec * Vrmax_;
        const ScalarT vp      = Kpa_ * (vrf + vs - Math::leadlag(vc, xg, Tg_, Tf_));
        const ScalarT vhv     = Math::max(vp, efd_min - Kh_ * xf);
        const ScalarT vlv     = Math::min(vhv, efd_max - Kl_ * xf);
        const ScalarT vlv2    = vpi + oel3_ * voel_on_ * (Math::min(vpi, voel) - vpi);
        const ScalarT vhv2    = vlv2 + uel3_ * vuel_on_ * (Math::max(vlv2, vuel) - vlv2);

        f[EFD] = -efd_dot + (vr - efd) / Ts_;
        f[VC]  = -vc_dot + (ec - vc) / Tr_;
        f[XG]  = -xg_dot + (vc - xg) / Tf_;
        f[XLL] = -xll_dot + (vlv - xll) / Tb_;
        f[XF]  = -xf_dot + (Kia_ * vr - xf) / Tia_;
        f[VRF] = -vrf + Math::clamp(vhv1, Vmin_, Vmax_);
        f[VPI] = -vpi + Math::leadlag(vlv, xll, Tc_, Tb_) + xf;
        f[VR]  = -vr + Math::clamp(vhv2, efd_min, efd_max);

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
      void Esst7b<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Esst7b");
        const Model::ParameterReader    reader(data, "Esst7b");

        efd_  = initial_values.readReal(InitialValue::efd).value_or(efd_);
        vref_ = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vs_   = initial_values.readReal(InitialValue::vs).value_or(vs_);
        vuel_ = initial_values.readReal(InitialValue::vuel).value_or(vuel_);
        voel_ = initial_values.readReal(InitialValue::voel).value_or(voel_);
        vscl_ = initial_values.readReal(InitialValue::vscl).value_or(vscl_);

        Tr_    = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Kpa_   = reader.readReal(Params::Kpa).value_or(Kpa_);
        Kia_   = reader.readNonNegative(Params::Kia).value_or(Kia_);
        Tia_   = reader.readNonNegative(Params::Tia).value_or(Tia_);
        Tb_    = reader.readNonNegative(Params::Tb).value_or(Tb_);
        Tc_    = reader.readNonNegative(Params::Tc).value_or(Tc_);
        Tf_    = reader.readNonNegative(Params::Tf).value_or(Tf_);
        Tg_    = reader.readNonNegative(Params::Tg).value_or(Tg_);
        Kl_    = reader.readNonNegative(Params::Kl).value_or(Kl_);
        Kh_    = reader.readNonNegative(Params::Kh).value_or(Kh_);
        Vrmax_ = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_ = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Vmax_  = reader.readReal(Params::Vmax).value_or(Vmax_);
        Vmin_  = reader.readReal(Params::Vmin).value_or(Vmin_);
        UEL_   = reader.readInteger(Params::UEL).value_or(UEL_);
        OEL_   = reader.readInteger(Params::OEL).value_or(OEL_);
        Ts_    = reader.readNonNegative(Params::Ts).value_or(Ts_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Esst7b<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[static_cast<size_t>(Esst7bInternalVariables::EFD)]; });
        monitor_->set(Variable::vrf, [this]
                      { return y_.getData()[static_cast<size_t>(Esst7bInternalVariables::VRF)]; });
        monitor_->set(Variable::vpi, [this]
                      { return y_.getData()[static_cast<size_t>(Esst7bInternalVariables::VPI)]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[static_cast<size_t>(Esst7bInternalVariables::VR)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Esst7b<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Esst7b: Tr, Tia, Tb, Tf, and Ts below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Esst7b<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tr_ < TIME_CONSTANT_MINIMUM || Tia_ < TIME_CONSTANT_MINIMUM || Tb_ < TIME_CONSTANT_MINIMUM || Tf_ < TIME_CONSTANT_MINIMUM || Ts_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tr_  = std::max(Tr_, TIME_CONSTANT_MINIMUM);
        Tia_ = std::max(Tia_, TIME_CONSTANT_MINIMUM);
        Tb_  = std::max(Tb_, TIME_CONSTANT_MINIMUM);
        Tf_  = std::max(Tf_, TIME_CONSTANT_MINIMUM);
        Ts_  = std::max(Ts_, TIME_CONSTANT_MINIMUM);

        if (UEL_ == static_cast<IdxT>(1))
        {
          uel1_ = ONE<RealT>;
        }
        if (UEL_ == static_cast<IdxT>(2))
        {
          uel2_ = ONE<RealT>;
        }
        if (UEL_ == static_cast<IdxT>(3))
        {
          uel3_ = ONE<RealT>;
        }
        if (OEL_ == static_cast<IdxT>(1))
        {
          oel1_ = ONE<RealT>;
        }
        if (OEL_ == static_cast<IdxT>(2))
        {
          oel2_ = ONE<RealT>;
        }
        if (OEL_ == static_cast<IdxT>(3))
        {
          oel3_ = ONE<RealT>;
        }
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Esst7b<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Esst7b<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
