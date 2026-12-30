/**
 * @file Component.hpp
 * @brief Base class of optimal power flow components.
 */

#pragma once

#include <concepts>
#include <cstddef>
#include <numeric>
#include <span>
#include <string>
#include <type_traits>
#include <vector>

#include <GridKit/Constants.hpp>
#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/OptimalPowerFlow/BusBase.hpp>
#include <GridKit/Model/OptimalPowerFlow/CooBuffer.hpp>
#include <GridKit/Model/OptimizationEvaluator.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Utilities/Enum.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    template <typename scalar_type, typename index_type>
    class Component;

    /**
     * @brief Layout of a component, whose ports account for its external
     * variables and constraints
     *
     * External variables are the variables read at each port, then the
     * signal inputs. Only ports with coupling terms contribute rows.
     */
    template <typename model_type, typename scalar_type, typename index_type>
    concept ComponentKernels =
        std::derived_from<model_type, Component<scalar_type, index_type>>
        && std::is_final_v<model_type>
        && Utilities::SizedEnum<typename model_type::InternalVariablesT>
        && Utilities::SizedEnum<typename model_type::ExternalVariablesT>
        && Utilities::SizedEnum<typename model_type::InternalConstraintsT>
        && Utilities::SizedEnum<typename model_type::ExternalConstraintsT>
        && model_type::NUM_PORT_VARIABLES.size()
               == model_type::NUM_PORT_CONSTRAINTS.size()
        && std::accumulate(model_type::NUM_PORT_VARIABLES.begin(),
                           model_type::NUM_PORT_VARIABLES.end(),
                           std::size_t{0})
                   + Utilities::enum_size<typename model_type::SignalInputPortsT>()
               == Utilities::enum_size<typename model_type::ExternalVariablesT>()
        && std::accumulate(model_type::NUM_PORT_CONSTRAINTS.begin(),
                           model_type::NUM_PORT_CONSTRAINTS.end(),
                           std::size_t{0})
               == Utilities::enum_size<typename model_type::ExternalConstraintsT>();

    /**
     * @brief A component owns its internal equations. Each port may read
     * bus variables and contribute to bus equations.
     * @tparam scalar_type Scalar used to evaluate the component.
     * @tparam index_type Index into the system vectors.
     */
    template <typename scalar_type, typename index_type>
    class Component : public Model::OptimizationEvaluator<scalar_type, index_type>
    {
      using EvaluatorT = Model::OptimizationEvaluator<scalar_type, index_type>;
      using BusBaseT   = BusBase<scalar_type, index_type>;

    protected:
      using ScalarT      = scalar_type;
      using IdxT         = index_type;
      using RealT        = typename EvaluatorT::RealT;
      using VectorT      = typename EvaluatorT::VectorT;
      using IndexVectorT = LinearAlgebra::Vector<IdxT, IdxT>;
      using BlockT       = Block<IdxT>;
      using CooBufferT   = CooBuffer<RealT, IdxT>;

    public:
      using SignalInputPortsT = Utilities::EmptyEnum;

      /// Blocks of `bus` that a port reads and adds to
      struct Port
      {
        BlockT    size;
        BusBaseT* bus{nullptr};
        BlockT    offset{};
      };

      virtual Model::ConfigurationChecks verify() const = 0;

      int connect(IdxT port, BusBaseT& bus, const BlockT& offset = {});

      /// @return Port sizes and connections in the component's port order.
      const std::vector<Port>& ports() const
      {
        return ports_;
      }

      /// Bind the internal blocks and map each port to its bus.
      int bind(Component& system, BlockT offset);

      void checkSignalInputs(Model::ConfigurationChecks& checks) const;
      IdxT numOpenInputs() const;
      int  setSignalIndices(IdxT& next_open);

      /// Set the network power base [VA].
      void setSystemBase(RealT va_system_base)
      {
        va_system_base_ = va_system_base;
      }

      /**
       * @brief Set both bounds of a variable without changing its current value.
       * @param[in] index Local index on a model, global index on the system.
       * @param[in] value Finite value within the current bounds.
       * @pre The variable bounds have been initialized.
       * @return 0 on success, 1 for an invalid index or value.
       * @post On failure the bounds are unchanged.
       */
      int fixVariable(IdxT index, RealT value);

      /// Prepare the bound component for derivative evaluation and link outputs.
      int allocate() override
      {
        return 0;
      }

      /// Tag each internal constraint as an inequality or an equality
      int tagInequality() override
      {
        return 0;
      }

      /// Set the bounds and any nonzero initial value
      int initialize() override
      {
        return 0;
      }

      /// Evaluate the objective contribution into `f()`
      int evaluateObjective() override;

      /// Add the objective gradient
      int evaluateGradient() override
      {
        return 0;
      }

      /// Add the constraint contributions
      int evaluateConstraints() override;

      /// Evaluate the constraint Jacobian into `jacobianEntries()`
      int evaluateJacobian() override
      {
        return 0;
      }

      /// Evaluate the lower Lagrangian Hessian into `hessianEntries()`
      int evaluateHessian([[maybe_unused]] RealT sigma) override
      {
        return 0;
      }

      /// Objective contribution
      virtual ScalarT objective([[maybe_unused]] const ScalarT* x,
                                [[maybe_unused]] const ScalarT* external) const
      {
        return ScalarT{ZERO<RealT>};
      }

      /// Contributions `g` to the internal constraints
      virtual void internalConstraints([[maybe_unused]] const ScalarT* x,
                                       [[maybe_unused]] const ScalarT* external,
                                       [[maybe_unused]] ScalarT*       g) const
      {
      }

      /// Contributions `g` to the external constraints
      virtual void externalConstraints([[maybe_unused]] const ScalarT* x,
                                       [[maybe_unused]] const ScalarT* external,
                                       [[maybe_unused]] ScalarT*       g) const
      {
      }

      /// @return The component identifier in the case.
      const std::string& id() const
      {
        return id_;
      }

      /// @return Counts of internal variables and constraints.
      const BlockT& blockSize() const
      {
        return size_;
      }

      /**
       * @pre The system has allocated its vectors.
       * @return Global column and row where the internal blocks start.
       */
      const BlockT& blockOffset() const
      {
        return offset_;
      }

      const CooBufferT& jacobianEntries() const
      {
        return jacobian_entries_;
      }

      const CooBufferT& hessianEntries() const
      {
        return hessian_entries_;
      }

    protected:
      /// A system, which has no kernels
      Component() = default;

      template <ComponentKernels<scalar_type, index_type> model_type>
      Component(std::type_identity<model_type> model, std::string id);

      /// System index of an internal variable
      IdxT variableIndex(IdxT index) const
      {
        return offset_.variables + index;
      }

      /// Associate each signal inlet with its slot after the port variables.
      template <Signals::SignalModelData data_type>
      void setSignalInputs(const Signals::SignalPorts<ScalarT, data_type>& ports)
      {
        for (const auto input :
             Utilities::enum_values<typename data_type::SignalInputs>())
        {
          signal_inputs_.at(static_cast<size_t>(input)) = &ports.in[input];
        }
      }

      /// System index of a signal input after allocation
      IdxT inputIndex(IdxT input) const
      {
        return signal_indices_[input];
      }

      /// Link an outlet to an internal variable's value and global column.
      void linkOutput(Signals::SignalOutlet<ScalarT, IdxT>& outlet, IdxT variable)
      {
        if (outlet.connected())
        {
          outlet.link(&x_.getData()[variable],
                      &variable_indices_.getData()[variable]);
        }
      }

      /// Contribution to an external constraint after evaluateConstraints()
      const ScalarT& externalConstraint(IdxT index) const
      {
        return local_g_.getData()[size_.constraints + index];
      }

      /// Power base of the equipment [VA]
      void setComponentBase(RealT va_component_base)
      {
        va_component_base_ = va_component_base;
      }

      template <typename value_type>
      value_type toComponentBase(value_type value) const
      {
        return value * (va_system_base_ / va_component_base_);
      }

      template <typename value_type>
      value_type toSystemBase(value_type value) const
      {
        return value * (va_component_base_ / va_system_base_);
      }

      // Enzyme derivatives of the derived model

      template <ComponentKernels<scalar_type, index_type> model_type>
      int evaluateGradient(const model_type& model);

      template <ComponentKernels<scalar_type, index_type> model_type>
      int evaluateJacobian(const model_type& model);

      template <ComponentKernels<scalar_type, index_type> model_type>
      int evaluateHessian(const model_type& model, RealT sigma);

      // Blocks of the system vectors, which a model views

      using EvaluatorT::f_;
      using EvaluatorT::g_;
      using EvaluatorT::g_lower_;
      using EvaluatorT::g_upper_;
      using EvaluatorT::gradient_;
      using EvaluatorT::lambda_;
      using EvaluatorT::tag_;
      using EvaluatorT::x_;
      using EvaluatorT::x_lower_;
      using EvaluatorT::x_upper_;

      BlockT size_;                           ///< Internal variables and constraints
      RealT  va_system_base_{100.0e6};        ///< Network power base [VA]
      RealT  va_component_base_{ZERO<RealT>}; ///< Power base of the equipment [VA]

    private:
      using SignalInletT = Signals::SignalInlet<ScalarT, IdxT>;

      template <typename model_type>
      static constexpr BlockT internalSize()
      {
        using ModelT = model_type;

        return {Utilities::enum_size<typename ModelT::InternalVariablesT>(),
                Utilities::enum_size<typename ModelT::InternalConstraintsT>()};
      }

      /// Local arrays hold both internal and external entries.
      template <typename model_type>
      static constexpr BlockT localSize()
      {
        using ModelT = model_type;

        BlockT size  = internalSize<ModelT>();
        size        += {Utilities::enum_size<typename ModelT::ExternalVariablesT>(),
                        Utilities::enum_size<typename ModelT::ExternalConstraintsT>()};
        return size;
      }

      void gather(ScalarT* x) const;
      void gatherMultipliers(RealT* lambda) const;
      void scatterGradient(const RealT* gradient);
      void scatterConstraints(const ScalarT* g);

      std::string id_;
      BlockT      offset_;

      // A device also reads and contributes to entries outside its own blocks.
      Component* system_{nullptr};

      std::vector<Port>                ports_;
      std::vector<const SignalInletT*> signal_inputs_;

      /// Global columns of signal inputs, after the port variables.
      std::span<IdxT> signal_indices_;

      VectorT      local_x_;            ///< Internal, port and signal variables
      VectorT      local_g_;            ///< Internal and external contributions
      IndexVectorT variable_indices_;   ///< Global columns of local variables
      IndexVectorT constraint_indices_; ///< Global rows of local contributions
      CooBufferT   jacobian_entries_;
      CooBufferT   hessian_entries_;
    };
  } // namespace OptimalPowerFlow
} // namespace GridKit
