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
        if (!data.initial_values.empty())
        {
          setInitialValues(data);
        }
        initModelParams(data);
        initializeMonitor();
        size_ = 3;
      }

      template <typename scalar_type, typename index_type>
      void SexsPti<scalar_type, index_type>::setInitialValues(const ModelDataT& data)
      {
        using InitialValue = typename ModelDataT::InitialValues;
        const Model::InitialValueReader initial_values(data, "SexsPti");

        this->has_initial_values_ = false;
        efd_                      = initial_values.requireReal(InitialValue::efd);
        vs_                       = initial_values.requireReal(InitialValue::vs);
        vuel_                     = initial_values.requireReal(InitialValue::vuel);
        voel_                     = initial_values.requireReal(InitialValue::voel);
        vref_                     = initial_values.requireReal(InitialValue::vref);
        this->has_initial_values_ = true;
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
      Model::ConfigurationChecks SexsPti<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("SexsPti");

        bus_ports_.verify(checks);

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
        if (!this->allocated_ || !this->verifyAndLog())
        {
          return 1;
        }
        if (!this->has_initial_values_)
        {
          Log::error() << "SexsPti: missing initial values\n";
          return 1;
        }

        const auto    bus  = bus_ports_.template get<ModelDataT::Buses::bus>();
        const ScalarT vr   = bus->initialVr();
        const ScalarT vi   = bus->initialVi();
        const ScalarT wb[] = {vr, vi};
        using External     = SexsPtiExternalVariables;
        ScalarT ws[Utilities::enum_size<External>()]{};
        ws[static_cast<size_t>(External::VREF)] = vref_;
        ws[static_cast<size_t>(External::VS)]   = vs_;
        ws[static_cast<size_t>(External::VUEL)] = vuel_;
        ws[static_cast<size_t>(External::VOEL)] = voel_;

        uel_on_ = ports_.in.template get<SexsPtiSignalInputs::vuel>().connected() || vuel_ != ZERO<RealT> ? ONE<RealT> : ZERO<RealT>;
        oel_on_ = ports_.in.template get<SexsPtiSignalInputs::voel>().connected() || voel_ != ZERO<RealT> ? ONE<RealT> : ZERO<RealT>;

        const ScalarT ec  = std::sqrt(vr * vr + vi * vi);
        const ScalarT vtr = vref_ + vs_ + vuel_ + voel_ - ec;

        if (efd_ < Efdmin_ || efd_ > Efdmax_)
        {
          Log::error() << "SexsPti: field voltage outside [Efdmin, Efdmax]\n";
          return 1;
        }
        using Internal = SexsPtiInternalVariables;
        ScalarT y[Utilities::enum_size<Internal>()]{};
        y[static_cast<size_t>(Internal::XLL)] = vtr;
        y[static_cast<size_t>(Internal::EFD)] = efd_;
        y[static_cast<size_t>(Internal::VTR)] = vtr;

        return this->finishInitialization(*this, y, wb, ws);
      }

      template <typename scalar_type, typename index_type>
      template <class State>
      void SexsPti<scalar_type, index_type>::steadyState(State& state) const
      {
        using V             = typename ModelDataT::InitialValues;
        const auto [vr, vi] = state.voltage();
        state.defaultInput(V::vs, 0.0);
        state.defaultInput(V::vuel, 0.0);
        state.requireConnection(V::efd);
        state.defaultInput(V::voel, 0.0);
        state.add("reference", [this](double vref, double vr, double vi, double efd, double vs, double vuel, double voel)
                  { return vref + vs + vuel + voel - std::sqrt(vr * vr + vi * vi) - efd / K_; },
                  V::vref,
                  vr,
                  vi,
                  V::efd,
                  V::vs,
                  V::vuel,
                  V::voel);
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

        // Connected signals override the supplied values during simulation.
        ws[VREF] = vref_;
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
