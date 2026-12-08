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
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNodeSet.hpp>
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
        setInitialValues(data);
        initModelParams(data);
        initializeMonitor();
        size_ = 3;
      }

      template <typename scalar_type, typename index_type>
      void SexsPti<scalar_type, index_type>::setInitialValues(const ModelDataT& data)
      {
        using InitialValue = typename ModelDataT::InitialValues;
        const Model::InitialValueReader reader(data, "SexsPti");
        efd_  = reader.readReal(InitialValue::efd).value_or(ZERO<RealT>);
        vs_   = reader.readReal(InitialValue::vs).value_or(ZERO<RealT>);
        vuel_ = reader.readReal(InitialValue::vuel).value_or(ZERO<RealT>);
        voel_ = reader.readReal(InitialValue::voel).value_or(ZERO<RealT>);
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
        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.resize(size);

        variable_indices_.resize(size);
        residual_indices_.resize(size);

        // Default variable and residual index mapping to local index
        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        wb_.resize(2);

        const auto signal_size = Utilities::enum_size<SexsPtiExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        if (auto efd_port = ports_.out.template get<SexsPtiSignalOutputs::efd>())
        {
          efd_port.link(&y_.getData()[1], &(this->getVariableIndex(1)));
        }

        allocated_ = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks SexsPti<scalar_type, index_type>::verifyParameters() const
      {
        Model::ConfigurationChecks checks("SexsPti");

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

        return checks;
      }

      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks SexsPti<scalar_type, index_type>::verify() const
      {
        auto checks = verifyParameters();
        bus_ports_.verify(checks);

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
        auto*         y  = y_.getData();
        auto*         yp = yp_.getData();
        const ScalarT efd{efd_};
        const ScalarT vs{vs_};
        const ScalarT vuel{vuel_};
        const ScalarT voel{voel_};

        uel_on_ = ZERO<RealT>;
        if (vuel_ != ZERO<RealT> || ports_.in.template get<SexsPtiSignalInputs::vuel>())
        {
          uel_on_ = ONE<RealT>;
        }

        oel_on_ = ZERO<RealT>;
        if (voel_ != ZERO<RealT> || ports_.in.template get<SexsPtiSignalInputs::voel>())
        {
          oel_on_ = ONE<RealT>;
        }

        const auto voltage = bus_ports_.template get<ModelDataT::Buses::bus>()->initialVoltage();
        ScalarT vreal = static_cast<ScalarT>(voltage.real());
        ScalarT vimag = static_cast<ScalarT>(voltage.imag());
        ScalarT Ec    = std::sqrt(vreal * vreal + vimag * vimag);
        ScalarT vtr   = efd / K_;
        ScalarT vref  = referenceVoltage(Ec, efd, vs, uel_on_ * vuel, oel_on_ * voel);

        y[0] = vtr;
        y[1] = efd;
        y[2] = vtr;

        for (IdxT i = 0; i < size_; ++i)
        {
          yp[static_cast<size_t>(i)] = 0.0;
        }

        vref_set_ = static_cast<RealT>(vref);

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
        tag_[0] = true;
        tag_[1] = true;
        tag_[2] = false;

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
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto VREF = static_cast<size_t>(SexsPtiExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(SexsPtiExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(SexsPtiExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(SexsPtiExternalVariables::VOEL);

        ScalarT xll     = y[0];
        ScalarT efd     = y[1];
        ScalarT vtr     = y[2];
        ScalarT xll_dot = yp[0];
        ScalarT efd_dot = yp[1];

        ScalarT Ec   = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);
        ScalarT vref = ws[VREF];
        ScalarT vs   = ws[VS];
        ScalarT vuel = ws[VUEL];
        ScalarT voel = ws[VOEL];

        const ScalarT vll      = Math::leadlag(vtr, xll, Ta_, Tb_);
        const ScalarT efd_rate = (K_ * vll - efd) / Te_;

        f[0] = -xll_dot + (vtr - xll) / Tb_;
        f[1] = -efd_dot + Math::antiwindup(efd, efd_rate, Efdmin_, Efdmax_);
        f[2] = -vtr - Ec + vref + vs + uel_on_ * vuel + oel_on_ * voel;

        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       *
       */
      template <typename scalar_type, typename index_type>
      int SexsPti<scalar_type, index_type>::setSignalIndices()
      {
        const auto VREF = static_cast<size_t>(SexsPtiExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(SexsPtiExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(SexsPtiExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(SexsPtiExternalVariables::VOEL);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto vref_port = ports_.in.template get<SexsPtiSignalInputs::vref>())
        {
          ws_indices_[VREF] = vref_port.signalVariableIndex();
        }
        if (auto vs_port = ports_.in.template get<SexsPtiSignalInputs::vs>())
        {
          ws_indices_[VS] = vs_port.signalVariableIndex();
        }
        if (auto vuel_port = ports_.in.template get<SexsPtiSignalInputs::vuel>())
        {
          ws_indices_[VUEL] = vuel_port.signalVariableIndex();
        }
        if (auto voel_port = ports_.in.template get<SexsPtiSignalInputs::voel>())
        {
          ws_indices_[VOEL] = voel_port.signalVariableIndex();
        }

        return 0;
      }

      template <typename scalar_type, typename index_type>
      int SexsPti<scalar_type, index_type>::evaluateResidual()
      {
        const auto VREF = static_cast<size_t>(SexsPtiExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(SexsPtiExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(SexsPtiExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(SexsPtiExternalVariables::VOEL);

        auto* ws = ws_.getData();

        // Attached signals are read live; unattached ones keep the latched value.
        ws[VREF] = vref_set_;
        ws[VS]   = vs_;
        ws[VUEL] = vuel_;
        ws[VOEL] = voel_;

        if (auto vref_port = ports_.in.template get<SexsPtiSignalInputs::vref>())
        {
          ws[VREF] = vref_port.readSignal();
        }
        if (auto vs_port = ports_.in.template get<SexsPtiSignalInputs::vs>())
        {
          ws[VS] = vs_port.readSignal();
        }
        if (auto vuel_port = ports_.in.template get<SexsPtiSignalInputs::vuel>())
        {
          ws[VUEL] = vuel_port.readSignal();
        }
        if (auto voel_port = ports_.in.template get<SexsPtiSignalInputs::voel>())
        {
          ws[VOEL] = voel_port.readSignal();
        }

        auto* wb  = wb_.getData();
        auto  bus = bus_ports_.template get<ModelDataT::Buses::bus>();

        wb[0] = bus->Vr();
        wb[1] = bus->Vi();

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();
        evaluateInternalResidual(y, yp, wb, ws, f);

        f_.setDataUpdated();

        return 0;
      }

      template <typename scalar_type, typename index_type>
      void SexsPti<scalar_type, index_type>::initModelParams(const ModelDataT& data)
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
        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[1]; });
      }

    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
