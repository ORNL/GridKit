/**
 * @file SystemModel.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT system model.
 */

#pragma once

#include <algorithm>
#include <format>
#include <map>
#include <memory>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/EMT/Component.hpp>
#include <GridKit/Model/EMT/Monitor.hpp>
#include <GridKit/Model/EMT/Operators/Reference/Signal/Signal.hpp>
#include <GridKit/Model/EMT/SystemModelData.hpp>
#include <GridKit/Model/VariableMonitorController.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief EMT system of buses, devices and their submodels
     *
     * Each component owns a contiguous block of the system vectors, with
     * parents before their submodels. An input that the case leaves out
     * reads a constant signal, and an input that names an output reads a signal
     * that follows it. The system adds one block of each.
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
      using IndexVectorT = typename ComponentT::IndexVectorT;
      using CsrMatrixT   = typename ComponentT::CsrMatrixT;
      using CooBufferT   = typename ComponentT::CooBuffer;
      using Connection   = typename ComponentT::Connection;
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

      ComponentT& bus(const std::string& number) const;
      ComponentT& device(const std::string& id) const;

      bool hasHistory() const override
      {
        return !histories_.empty();
      }

      void acceptStep(RealT t, bool restart) override
      {
        for (auto* block : histories_)
        {
          block->acceptStep(t, restart);
        }
      }

      RealT nextArrival() const override
      {
        RealT t = std::numeric_limits<RealT>::infinity();
        for (const auto* block : histories_)
        {
          t = std::min(t, block->nextArrival());
        }
        return t;
      }

      bool applyArrival(RealT t) override
      {
        bool jump = false;
        for (auto* block : histories_)
        {
          jump |= block->applyArrival(t);
        }
        return jump;
      }

      /// The variables that the waiting values wait for
      IdxT sizeRoots() override
      {
        return waiting_.size();
      }

      int evaluateRoots(const ScalarT* y, RealT* roots) override
      {
        for (IdxT root = 0; root < waiting_.size(); ++root)
        {
          roots[root] = y[waiting_[root].variable];
        }
        return 0;
      }

      /// Set the waiting values whose variables crossed zero. Such a variable is at its root, so it is zero
      void applyRoots(const std::vector<bool>& crossed) override
      {
        std::vector<Waiting> kept;
        for (size_t root = 0; root < waiting_.size(); ++root)
        {
          if (crossed[root])
          {
            *waiting_[root].signal                = waiting_[root].value;
            y_.getData()[waiting_[root].variable] = ZERO<RealT>;
          }
          else
          {
            kept.push_back(waiting_[root]);
          }
        }
        waiting_ = std::move(kept);
      }

      /**
       * @brief Set `input` of `model`, which the case leaves out.
       *
       * An input with a `ZERO_CROSSING` in the model is set entry by entry,
       * each when the same entry of that variable is zero: now if it is, and
       * otherwise when it crosses zero, which `applyRoots` reports.
       *
       * @return Whether the change requires consistent initial conditions.
       * @throws std::invalid_argument if the case connects the input, or
       *         `values` does not have its size.
       */
      template <typename ModelT>
      bool set(ModelT& model, typename ModelT::InputsT input, const std::vector<RealT>& values)
      {
        const ComponentT&        owner  = model;
        const std::span<ScalarT> signal = this->input(model, input);
        if (values.size() != signal.size())
        {
          throw std::invalid_argument(std::format("{}: '{}' needs {} values", model.id(), Utilities::enum_name(input), signal.size()));
        }
        if constexpr (requires { ModelT::ZERO_CROSSING; })
        {
          if (input == ModelT::ZERO_CROSSING.input)
          {
            const Connection* connection = &owner.inputs_[static_cast<IdxT>(input)];
            const bool        commanded  = std::ranges::any_of(commands_, [&](const Command& command)
                                                       { return command.input == connection; });
            if (commanded)
            {
              throw std::invalid_argument(std::format("{}: input '{}' is connected", model.id(), Utilities::enum_name(input)));
            }

            const IdxT* variable = owner.variable_indices_.data() + owner.offset(ModelT::ZERO_CROSSING.variable);
            bool        closed   = false;
            for (size_t entry = 0; entry < values.size(); ++entry)
            {
              closed |= setAtZero(signal[entry], values[entry], variable[entry]);
            }
            return closed;
          }
        }
        std::ranges::copy(values, signal.begin());
        return true;
      }

      /// A constant signal can also drive inputs other than switch commands.
      /// Only these inputs change immediately when the command is to open.
      bool set(Signal<ScalarT, IdxT>& model, const std::vector<RealT>& values)
      {
        auto s = model.y(SignalInternalVariables::s);
        if (!model.constant() || values.size() != s.size())
        {
          throw std::invalid_argument(std::format("{}: expected a constant signal of size {}", model.id(), s.size()));
        }
        std::ranges::copy(values, s.begin());
        for (const auto* block : blocks_)
        {
          for (const auto& input : block->inputs_)
          {
            if (input.component == &model)
            {
              return true;
            }
          }
        }
        return false;
      }

      /// Set each input that has a `ZERO_CROSSING` to the command the case names for it, as `set` does
      bool applyCommands()
      {
        bool closed = false;
        for (const Command& command : commands_)
        {
          const ScalarT* values   = command.source.component->y_.getData();
          ScalarT*       signals  = constants_->y_.getData();
          const IdxT*    variable = command.model->variable_indices_.data() + command.variable;
          for (size_t entry = 0; entry < command.source.indices.size(); ++entry)
          {
            closed |= setAtZero(signals[command.input->indices[entry]], values[command.source.indices[entry]], variable[entry]);
          }
        }
        return closed;
      }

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

      /// Values of the constant signals that input `input` of `component` reads
      /// @throw std::invalid_argument if the input reads a variable or an output
      template <Utilities::SizedEnum InputT>
      std::span<ScalarT> input(const ComponentT& component, InputT input) const
      {
        const Connection& connection = component.inputs_[static_cast<IdxT>(input)];
        if (constants_ == nullptr || connection.component != constants_)
        {
          throw std::invalid_argument(std::format("{}: input '{}' is connected", component.id(), Utilities::enum_name(input)));
        }
        return {constants_->y_.getData() + connection.indices.front(), connection.indices.size()};
      }

      /// Values of the signal that follows output `output` of `component`
      /// @throw std::invalid_argument if no input reads the output
      template <Utilities::SizedEnum OutputT>
      std::span<ScalarT> output(const ComponentT& component, OutputT output) const
      {
        const Connection& connection = signal(component, output);
        return {signals_->y_.getData() + connection.indices.front(), connection.indices.size()};
      }

      /// Derivatives of the signal that follows output `output` of `component`
      /// @throw std::invalid_argument if no input reads the output
      template <Utilities::SizedEnum OutputT>
      std::span<ScalarT> outputDerivative(const ComponentT& component, OutputT output) const
      {
        const Connection& connection = signal(component, output);
        return {signals_->yp_.getData() + connection.indices.front(), connection.indices.size()};
      }

    private:
      /// Component entries of the Jacobian and the CSR entry of each
      struct Assembly
      {
        std::vector<const CooBufferT*> entries;
        IndexVectorT                   map_to_csr;
      };

      /// Connection of output `output` of `component` to the signal that follows it
      template <Utilities::SizedEnum OutputT>
      const Connection& signal(const ComponentT& component, OutputT output) const
      {
        const Connection& connection = component.outputs_[static_cast<IdxT>(output)];
        if (signals_ == nullptr || connection.component != signals_)
        {
          throw std::invalid_argument(std::format("{}: no input reads output '{}'", component.id(), Utilities::enum_name(output)));
        }
        return connection;
      }

      /**
       * @brief Set `signal` to `value` when system variable `variable` is
       *        zero: now if it is, and otherwise when it crosses zero.
       *
       * The model keeps the variable at zero where the signal is not, so the
       * solution there is zero only to round-off and is not compared.
       */
      bool setAtZero(ScalarT& signal, RealT value, IdxT variable)
      {
        if (value != ZERO<RealT> && value != ONE<RealT>)
        {
          throw std::invalid_argument("Switch: open requires 0 or 1");
        }
        std::erase_if(waiting_, [&](const Waiting& waiting)
                      { return waiting.signal == &signal; });

        const auto nonzero = [](ScalarT number)
        {
          return number < ZERO<RealT> || number > ZERO<RealT>;
        };

        if (nonzero(signal) || !nonzero(y_.getData()[variable]))
        {
          const bool closed = nonzero(signal) && value == ZERO<RealT>;
          signal            = value;
          return closed;
        }
        else if (nonzero(value))
        {
          waiting_.push_back({&signal, value, variable});
        }
        return false;
      }

      ComponentT& add(const DeviceDataT& device);
      void        addBlocks(ComponentT& component);

      template <typename ModelT>
      ModelT& addDevice(const DeviceDataT& device);

      template <typename ModelT>
      void addMonitor(std::string_view device_class, ModelT& model, const std::string& name);

      void        connect(const DeviceDataT& device);
      int         connect(Connection& connection, const std::string& reference);
      int         connectBus(Connection& connection, const std::string& number);
      ComponentT& owner(const std::string& id) const;
      void        addSignals();

      int checkInitialResidual(std::span<const InitialState> state);

      int compose();
      int allocateDerivatives();

      std::unique_ptr<CsrMatrixT> assemble(IdxT rows, IdxT cols, Assembly& assembly) const;
      int                         refill(CsrMatrixT& matrix, const Assembly& assembly) const;

      std::vector<std::unique_ptr<ComponentT>> components_; ///< Buses, then devices, then the signals that the system adds
      std::vector<ComponentT*>                 histories_;  ///< Blocks with delayed signals
      std::vector<ComponentT*>                 blocks_;     ///< Components and submodels, parents first
      std::map<std::string, ComponentT*>       system_buses_;
      std::map<std::string, ComponentT*>       devices_;

      ComponentT*              constants_{nullptr}; ///< Constant signals that the inputs the case leaves out read
      ComponentT*              signals_{nullptr};   ///< Signals that the inputs that name an output read
      std::vector<Connection*> unconnected_inputs_; ///< Inputs that the case leaves out

      /// A written value that waits for a variable to cross zero
      struct Waiting
      {
        ScalarT* signal;   ///< Constant signal that takes the value
        RealT    value;    ///< Value written to the signal
        IdxT     variable; ///< System variable that crosses zero
      };

      /// A constant signal that the case names for an input with a `ZERO_CROSSING`
      struct Command
      {
        Connection        source;   ///< Signal that the case names
        const Connection* input;    ///< Constant signals that the input reads
        const ComponentT* model;    ///< Model of the input
        IdxT              variable; ///< Local index of the variable that crosses zero
      };

      std::vector<Waiting> waiting_;
      std::vector<Command> commands_;

      /// By reference: an output that inputs read, and those inputs
      std::map<std::string, std::pair<Connection*, std::vector<Connection*>>> signal_inputs_;

      bool                   has_state_{false};
      Monitor<ScalarT, IdxT> monitored_;

      std::unique_ptr<CsrMatrixT> jacobian_;
      Assembly                    jacobian_assembly_;
      std::unique_ptr<MonitorT>   monitor_;
    };
  } // namespace EMT
} // namespace GridKit
