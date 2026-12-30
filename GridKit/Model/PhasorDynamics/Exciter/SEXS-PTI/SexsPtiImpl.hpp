#pragma once

/**
 * @file SexsPtiImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the SEXS-PTI exciter model.
 */

#include <format>
#include <iostream>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/SEXS-PTI/SexsPti.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/SEXS-PTI/SexsPtiData.hpp>
#include <GridKit/Model/Signals/SignalConnector/SignalConnector.hpp>
#include <GridKit/Model/Signals/SignalConnector/SignalConnectorSet.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      using Log = ::GridKit::Utilities::Logger;

      template <typename scalar_type, typename index_type>
      SexsPti<scalar_type, index_type>::SexsPti(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<SexsPtiInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<SexsPtiExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<SexsPtiCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      SexsPti<scalar_type, index_type>::~SexsPti()
      {
      }

      template <typename scalar_type, typename index_type>
      int SexsPti<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int SexsPti<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        w_.setToZero();

        auto* y         = y_.getData();
        auto* y_indices = y_indices_.getData();

        if (auto port = ports_.out.template get<SexsPtiSignalOutputs::efd>())
        {
          port.link(&y[EFD], &y_indices[EFD]);
        }

        return 0;
      }

      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks SexsPti<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("SexsPti");

        bus_ports_.verify(checks, this->parent_);

        if (Ta_ < 0.0)
        {
          checks.fail("Ta must be non-negative");
        }
        if (Tb_ <= 0.0)
        {
          checks.fail("Tb must be positive");
        }
        if (Te_ <= 0.0)
        {
          checks.fail("Te must be positive");
        }
        if (K_ <= 0.0)
        {
          checks.fail("K must be positive");
        }
        if (Efdmin_ >= Efdmax_)
        {
          checks.fail("Efdmin must be less than Efdmax");
        }

        auto efd_port = ports_.out.template get<SexsPtiSignalOutputs::efd>();
        if (!efd_port.connected() || !efd_port.linked())
        {
          checks.fail("required EFD signal is not assigned");
        }

        auto check_attached_signal =
            [&]<SexsPtiSignalInputs input>(const char* name)
        {
          auto port = ports_.in.template get<input>();
          if (port.connected() && !port.linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<SexsPtiSignalInputs::vref>("vref");
        check_attached_signal.template operator()<SexsPtiSignalInputs::vs>("vs");
        check_attached_signal.template operator()<SexsPtiSignalInputs::vuel>("vuel");
        check_attached_signal.template operator()<SexsPtiSignalInputs::voel>("voel");

        return checks;
      }

      template <typename scalar_type, typename index_type>
      int SexsPti<scalar_type, index_type>::initialize()
      {
        ScalarT efd0{0.0};

        auto* y  = y_.getData();
        auto* yp = yp_.getData();

        if (ports_.out.template get<SexsPtiSignalOutputs::efd>())
        {
          efd0 = y[EFD];
        }

        // Setpoint members provide the defaults for unattached signals.
        auto read_signal = [&]<SexsPtiSignalInputs input>(const ScalarT& default_value) -> ScalarT
        {
          if (auto port = ports_.in.template get<input>())
          {
            return port.readSignal();
          }
          return default_value;
        };

        const ScalarT vs   = read_signal.template operator()<SexsPtiSignalInputs::vs>(vs_set_);
        const ScalarT vuel = read_signal.template operator()<SexsPtiSignalInputs::vuel>(vuel_set_);
        const ScalarT voel = read_signal.template operator()<SexsPtiSignalInputs::voel>(voel_set_);

        uel_on_ = ZERO<RealT>;
        if (ports_.in.template get<SexsPtiSignalInputs::vuel>())
        {
          uel_on_ = ONE<RealT>;
        }

        oel_on_ = ZERO<RealT>;
        if (ports_.in.template get<SexsPtiSignalInputs::voel>())
        {
          oel_on_ = ONE<RealT>;
        }

        const auto& bus   = bus_ports_.template get<ModelDataT::Buses::bus>();
        const auto& vreal = bus->Vr();
        const auto& vimag = bus->Vi();
        ScalarT     Ec    = std::sqrt(vreal * vreal + vimag * vimag);
        ScalarT     vtr   = efd0 / K_;
        ScalarT     vref  = Ec + vtr - vs - uel_on_ * vuel - oel_on_ * voel;

        y[XLL] = vtr;
        y[EFD] = efd0;
        y[VTR] = vtr;

        for (IdxT i = 0; i < size_; ++i)
        {
          yp[static_cast<size_t>(i)] = 0.0;
        }

        vref_set_ = static_cast<RealT>(vref);
        vs_set_   = static_cast<RealT>(vs);
        vuel_set_ = static_cast<RealT>(vuel);
        voel_set_ = static_cast<RealT>(voel);

        if (auto vref_port = ports_.in.template get<SexsPtiSignalInputs::vref>())
        {
          vref_port.writeValue(vref_set_);
        }

        y_.setDataUpdated();
        yp_.setDataUpdated();

        // For DependencyTracking::Variable, set variable numbers
        if constexpr (std::is_same_v<scalar_type, DependencyTracking::Variable>)
        {
          this->initializeDependencyTrackingVariableNumbers();
        }

        return 0;
      }

      template <typename scalar_type, typename index_type>
      int SexsPti<scalar_type, index_type>::tagDifferentiable()
      {
        tag_[XLL] = true;
        tag_[EFD] = true;
        tag_[VTR] = false;

        return 0;
      }

      /**
       * @brief Compute the absolute tolerance for each variable in the model
       *
       * @param rel_tol The relative tolerance which can be used to pick the
       *        absolute tolerance.
       * @tparam scalar_type Scalar data type
       * @tparam index_type Index data type
       * @return int 0 if successful, non-zero otherwise.
       *
       * This represents a "noise" level close to zero for which pure relative
       * error cannot be used.
       */
      template <typename scalar_type, typename index_type>
      int SexsPti<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int SexsPti<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        ScalarT xll     = y[XLL];
        ScalarT efd     = y[EFD];
        ScalarT vtr     = y[VTR];
        ScalarT xll_dot = yp[XLL];
        ScalarT efd_dot = yp[EFD];

        const ScalarT vr   = w[VR];
        const ScalarT vi   = w[VI];
        ScalarT       Ec   = std::sqrt(vr * vr + vi * vi);
        ScalarT       vref = w[VREF];
        ScalarT       vs   = w[VS];
        ScalarT       vuel = w[VUEL];
        ScalarT       voel = w[VOEL];

        const ScalarT vll      = Math::leadlag(vtr, xll, Ta_, Tb_);
        const ScalarT efd_rate = (K_ * vll - efd) / Te_;

        f[XLL] = -xll_dot + (vtr - xll) / Tb_;
        f[EFD] = -efd_dot + Math::antiwindup(efd, efd_rate, Efdmin_, Efdmax_);
        f[VTR] = -vtr - Ec + vref + vs + uel_on_ * vuel + oel_on_ * voel;

        return 0;
      }

      /**
       * @brief Map external variables and coupling terms to system indices
       *
       */
      template <typename scalar_type, typename index_type>
      int SexsPti<scalar_type, index_type>::setIndices()
      {
        w_indices_.setToConst(INVALID_INDEX<IdxT>);

        auto* w_indices = w_indices_.getData();

        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VR]);

        if (auto vref_port = ports_.in.template get<SexsPtiSignalInputs::vref>())
        {
          w_indices[VREF] = vref_port.signalVariableIndex();
        }
        if (auto vs_port = ports_.in.template get<SexsPtiSignalInputs::vs>())
        {
          w_indices[VS] = vs_port.signalVariableIndex();
        }
        if (auto vuel_port = ports_.in.template get<SexsPtiSignalInputs::vuel>())
        {
          w_indices[VUEL] = vuel_port.signalVariableIndex();
        }
        if (auto voel_port = ports_.in.template get<SexsPtiSignalInputs::voel>())
        {
          w_indices[VOEL] = voel_port.signalVariableIndex();
        }

        w_indices_.setDataUpdated();

        return 0;
      }

      template <typename scalar_type, typename index_type>
      void SexsPti<scalar_type, index_type>::gather()
      {
        auto* w = w_.getData();

        // Attached signals are read live; unattached ones keep the latched value.
        w[VREF] = vref_set_;
        w[VS]   = vs_set_;
        w[VUEL] = vuel_set_;
        w[VOEL] = voel_set_;

        if (auto vref_port = ports_.in.template get<SexsPtiSignalInputs::vref>())
        {
          w[VREF] = vref_port.readSignal();
        }
        if (auto vs_port = ports_.in.template get<SexsPtiSignalInputs::vs>())
        {
          w[VS] = vs_port.readSignal();
        }
        if (auto vuel_port = ports_.in.template get<SexsPtiSignalInputs::vuel>())
        {
          w[VUEL] = vuel_port.readSignal();
        }
        if (auto voel_port = ports_.in.template get<SexsPtiSignalInputs::voel>())
        {
          w[VOEL] = voel_port.readSignal();
        }

        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();

        w[VR] = bus->Vr();
        w[VI] = bus->Vi();

        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int SexsPti<scalar_type, index_type>::evaluateResidual()
      {
        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        const auto* w  = w_.getData();
        auto*       f  = f_.getData();

        if (const int status = evaluateInternalResidual(y, yp, w, f); status != 0)
        {
          return status;
        }

        f_.setDataUpdated();

        return 0;
      }

      template <typename scalar_type, typename index_type>
      void SexsPti<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "SexsPti");

        Ta_     = reader.readReal(Params::Ta).value_or(Ta_);
        Tb_     = reader.readReal(Params::Tb).value_or(Tb_);
        Te_     = reader.readReal(Params::Te).value_or(Te_);
        K_      = reader.readReal(Params::K).value_or(K_);
        Efdmax_ = reader.readReal(Params::Efdmax).value_or(Efdmax_);
        Efdmin_ = reader.readReal(Params::Efdmin).value_or(Efdmin_);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* SexsPti<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      void SexsPti<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(
            Variable::efd,
            [this]
            {
              const auto* y = y_.getData();
              return y[EFD];
            });
      }

    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
