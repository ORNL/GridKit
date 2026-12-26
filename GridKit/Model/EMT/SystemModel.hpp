/**
 * @file SystemModel.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT system model.
 */

#pragma once

#include <format>
#include <map>
#include <memory>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/EMT/Bus/Bus.hpp>
#include <GridKit/Model/EMT/Component.hpp>
#include <GridKit/Model/EMT/Monitor.hpp>
#include <GridKit/Model/EMT/SystemModelData.hpp>
#include <GridKit/Model/Signal/SignalSet.hpp>
#include <GridKit/Model/VariableMonitorController.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief EMT system of buses and devices
     *
     * Each component owns a contiguous block of the system vectors, in the order
     * of the case with the buses first. A signal input that the case leaves out
     * reads a system input, which is not a variable.
     *
     * @todo Synchronize the residual scatters and the Jacobian refill, which
     * add to entries shared by the devices at a bus.
     */
    template <typename scalar_type, typename index_type>
    class SystemModel : public Component<scalar_type, index_type>
    {
      using ComponentT   = Component<scalar_type, index_type>;
      using ScalarT      = scalar_type;
      using IdxT         = index_type;
      using RealT        = typename ComponentT::RealT;
      using VectorT      = typename ComponentT::VectorT;
      using IndexVectorT = typename ComponentT::IndexVectorT;
      using CsrMatrixT   = typename ComponentT::CsrMatrixT;
      using CooBufferT   = typename ComponentT::CooBuffer;
      using BusT         = typename ComponentT::BusT;
      using SignalT      = typename ComponentT::SignalT;
      using InitialState = typename ComponentT::InitialState;
      using DeviceDataT  = DeviceData<RealT, IdxT>;
      using MonitorT     = Model::VariableMonitorController<ScalarT>;

      using ComponentT::abs_tol_;
      using ComponentT::f_;
      using ComponentT::tag_;
      using ComponentT::y_;
      using ComponentT::yp_;

    public:
      explicit SystemModel(const SystemModelData<RealT, IdxT>& data);

      Model::ConfigurationChecks verify() const override;

      int allocate() override;
      int initialize() override;
      int tagDifferentiable() override;
      int setAbsoluteTolerance(RealT rel_tol) override;
      int evaluateResidual() override;
      int evaluateJacobian() override;

      IdxT        size() override;
      IdxT        nnz() override;
      CsrMatrixT* getCsrJacobian() const override;

      bool monitoring() const override;
      void printMonitoredVariables() const override;
      void startMonitor() override;
      void stopMonitor() override;

      BusT&       bus(const std::string& number) const;
      ComponentT& device(const std::string& id) const;

      /// @throw std::invalid_argument if device `id` is not a `ModelT`
      template <typename ModelT>
      ModelT& device(const std::string& id) const
      {
        auto* model = modelCast<ModelT>(&device(id));
        if (model == nullptr)
        {
          throw std::invalid_argument(std::format("EMT::SystemModel: device {} is not a {}", id, ModelT::CLASS_NAME));
        }
        return *model;
      }

      /// Values of signal input `input` of `component`, which the case leaves out, once the system is allocated
      /// @throw std::invalid_argument if the input is connected
      template <Utilities::SizedEnum InputT>
      std::span<ScalarT> input(const ComponentT& component, InputT input)
      {
        for (const SignalInput& entry : inputs_)
        {
          if (entry.component == &component && entry.input == static_cast<IdxT>(input) && !entry.source)
          {
            return {u_.getData() + entry.first, component.inputSize(input)};
          }
        }
        throw std::invalid_argument(std::format("{}: signal input '{}' is connected", component.id(), Utilities::enum_name(input)));
      }

    protected:
      template <typename ModelT, typename DataT>
      ModelT& addDevice(const DeviceData<RealT, IdxT, DataT>& device, const typename ModelT::ModelDataT& data);

      void connectSignals();

    private:
      /// Component entries of the Jacobian and the CSR entry of each
      struct Assembly
      {
        std::vector<const CooBufferT*> entries;
        IndexVectorT                   map_to_csr;
      };

      /// Signal input of a device and the value that the state gives it
      struct SignalInput
      {
        ComponentT*         component{nullptr};
        IdxT                input{0};
        std::string_view    name;
        IdxT                size{0};
        std::optional<IdxT> source;   ///< Signal number, unless open
        IdxT                first{0}; ///< First system input, unless connected
        InitialValue<RealT> value;
      };

      /// Signal output of a device and the value that the state gives it
      struct SignalOutput
      {
        const ComponentT*   component;
        std::string_view    name;
        InitialValue<RealT> value;
        InitialDerivative   derivative;
      };

      ComponentT& add(const DeviceDataT& device);

      template <typename ModelT>
      ModelT& addComponent(std::unique_ptr<ModelT> component);

      const BusT& connectedBus(const PortData<IdxT>& port);

      int initializeInputs();
      int checkOutputs() const;
      int checkInitialResidual(std::span<const InitialState> state);

      int compose();
      int allocateDerivatives();

      std::unique_ptr<CsrMatrixT> assemble(IdxT rows, IdxT cols, Assembly& assembly) const;
      int                         refill(CsrMatrixT& matrix, const Assembly& assembly) const;

      std::vector<std::unique_ptr<ComponentT>> components_;   ///< Buses, then devices
      std::vector<std::unique_ptr<BusT>>       nodes_;        ///< Phases of buses, each a bus of one phase
      std::map<std::string, BusT*>             system_buses_; ///< Buses by "number" and nodes by "number.phase"
      std::map<std::string, ComponentT*>       devices_;

      Model::SignalSet<IdxT>       signals_;       ///< Signal outputs by signal number
      std::map<IdxT, SignalOutput> outputs_;       ///< Initial values by first system variable, including open outputs
      std::vector<SignalInput>     inputs_;        ///< Signal inputs of every device
      VectorT                      u_;             ///< System inputs, the signal inputs that the case leaves out
      IdxT                         num_inputs_{0}; ///< Number of system inputs

      bool                   has_state_{false};
      Monitor<ScalarT, IdxT> monitored_;

      std::unique_ptr<CsrMatrixT> jacobian_;
      Assembly                    jacobian_assembly_;
      std::unique_ptr<MonitorT>   monitor_;
    };
  } // namespace EMT
} // namespace GridKit
