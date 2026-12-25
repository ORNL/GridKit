/**
 * @file Component.hpp
 * @brief Base class of optimal power flow components.
 */

#pragma once

#include <cmath>
#include <concepts>
#include <cstddef>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

#include <GridKit/Constants.hpp>
#include <GridKit/LinearAlgebra/Vector/Vector.hpp>
#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/OptimizationEvaluator.hpp>
#include <GridKit/Model/Signal/Signal.hpp>
#include <GridKit/ScalarTraits.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    using Log = ::GridKit::Utilities::Logger;

    /// Limit of a variable or inequality without one
    template <typename RealT>
    inline constexpr RealT UNBOUNDED = std::numeric_limits<RealT>::infinity();

    /// Variables that a component reads at each of its buses, the voltage
    inline constexpr std::size_t NUM_BUS_VARIABLES{2};

    /// Constraints that a component adds to at each of its buses, the power balance
    inline constexpr std::size_t NUM_BUS_CONSTRAINTS{2};

    template <typename scalar_type, typename index_type>
    class Bus;

    template <typename scalar_type, typename index_type>
    class Component;

    template <typename scalar_type, typename index_type>
    class SystemModel;

    /**
     * @brief Layout of a component model, `final` so Enzyme calls the kernels
     * directly
     *
     * The external variables are the voltage at each bus, then each signal
     * input. The external constraints are the power balance of each bus.
     */
    template <typename ModelT, typename ScalarT, typename IdxT>
    concept ComponentKernels =
        std::derived_from<ModelT, Component<ScalarT, IdxT>>
        && std::is_final_v<ModelT>
        && Utilities::SizedEnum<typename ModelT::InternalVariablesT>
        && Utilities::SizedEnum<typename ModelT::ExternalVariablesT>
        && Utilities::SizedEnum<typename ModelT::InternalConstraintsT>
        && Utilities::SizedEnum<typename ModelT::ExternalConstraintsT>
        && Utilities::SizedEnum<typename ModelT::BusesT>
        && Utilities::SizedEnum<typename ModelT::SignalInputsT>
        && Utilities::enum_size<typename ModelT::ExternalVariablesT>()
               == NUM_BUS_VARIABLES * Utilities::enum_size<typename ModelT::BusesT>()
                      + Utilities::enum_size<typename ModelT::SignalInputsT>()
        && Utilities::enum_size<typename ModelT::ExternalConstraintsT>()
               == NUM_BUS_CONSTRAINTS * Utilities::enum_size<typename ModelT::BusesT>();

    /**
     * @brief Optimal power flow component, which views its blocks of the
     * system vectors, reads the voltage and adds to the power balance of its
     * buses, and reads its signal inputs
     */
    template <typename scalar_type, typename index_type>
    class Component : public Model::OptimizationEvaluator<scalar_type, index_type>
    {
      friend class SystemModel<scalar_type, index_type>;

      using EvaluatorT = Model::OptimizationEvaluator<scalar_type, index_type>;

    protected:
      using ScalarT      = scalar_type;
      using IdxT         = index_type;
      using RealT        = typename ScalarTraits<ScalarT>::RealT;
      using VectorT      = LinearAlgebra::Vector<ScalarT, IdxT>;
      using RealVectorT  = LinearAlgebra::Vector<RealT, IdxT>;
      using IndexVectorT = LinearAlgebra::Vector<IdxT, IdxT>;
      using BusT         = Bus<ScalarT, IdxT>;
      using SignalT      = Model::Signal<IdxT>;

    public:
      /// Numbers of variables and constraints, or the first index of each
      struct Block
      {
        IdxT variables{0};
        IdxT constraints{0};

        constexpr Block& operator+=(const Block& other)
        {
          variables   += other.variables;
          constraints += other.constraints;
          return *this;
        }
      };

      /// Derivative entries in global indices, with room for the dense local block
      struct CooBuffer
      {
        int resize(IdxT capacity)
        {
          if (rows.resize(capacity) != 0
              || cols.resize(capacity) != 0
              || values.resize(capacity) != 0)
          {
            return 1;
          }
          return 0;
        }

        IndexVectorT rows;
        IndexVectorT cols;
        RealVectorT  values;
        IdxT         nnz{0};
      };

      virtual ~Component() = default;

      /// Every problem with the parameters
      virtual Model::ConfigurationChecks verify() const = 0;

      /// Connect `bus` to a bus port
      int connect(IdxT port, const BusT& bus);

      /// Connect `signal` to a signal input
      int connect(IdxT input, const SignalT& signal);

      /// Power base of the network [VA]
      virtual void setSystemBase(RealT va_system_base)
      {
        va_system_base_ = va_system_base;
      }

      /// Fix one variable at its specified value after initialization
      void fixVariable(IdxT index, RealT value)
      {
        if (index >= x_lower_.getSize())
        {
          throw std::out_of_range("Invalid variable index for " + id_);
        }
        auto& lower = x_lower_.getData()[index];
        auto& upper = x_upper_.getData()[index];
        if (!std::isfinite(value) || value < lower || value > upper)
        {
          throw std::invalid_argument(id_ + ": fixed value must be finite and within the variable bounds");
        }
        lower = upper = value;
      }

      /// Nothing to allocate, since the system binds a component to its blocks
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

      /// Contributions `g` to the constraints at each bus, in bus order
      virtual void externalConstraints([[maybe_unused]] const ScalarT* x,
                                       [[maybe_unused]] const ScalarT* external,
                                       [[maybe_unused]] ScalarT*       g) const
      {
      }

      const std::string& id() const
      {
        return id_;
      }

      const CooBuffer& jacobianEntries() const
      {
        return jacobian_entries_;
      }

      const CooBuffer& hessianEntries() const
      {
        return hessian_entries_;
      }

    protected:
      /// A system, which has no kernels
      Component() = default;

      /// Sizes from the enumerations of `ModelT`
      template <ComponentKernels<scalar_type, index_type> ModelT>
      Component(std::type_identity<ModelT>, std::string id);

      /// Signal of the internal variables from `index`, for a component of a system
      SignalT internalSignal(IdxT index, IdxT size = 1) const
      {
        return SignalT::variable(offset_.variables + index, size);
      }

      /// Signal connected to a signal input
      const SignalT& inputSignal(IdxT input) const
      {
        return signal_inputs_.at(input).value();
      }

      /// System index of an internal constraint, for a component of a system
      IdxT constraintIndex(IdxT index) const
      {
        return offset_.constraints + index;
      }

      /// Power base of the equipment [VA]
      void setComponentBase(RealT va_component_base)
      {
        va_component_base_ = va_component_base;
      }

      template <typename ValueT>
      ValueT toComponentBase(ValueT value) const
      {
        return value * (va_system_base_ / va_component_base_);
      }

      template <typename ValueT>
      ValueT toSystemBase(ValueT value) const
      {
        return value * (va_component_base_ / va_system_base_);
      }

      RealT va_system_base_{100.0e6};
      RealT va_component_base_{ZERO<RealT>};

      /// Contribution to an external constraint after evaluateConstraints()
      const ScalarT& externalConstraint(IdxT index) const
      {
        return local_g_.getData()[size_.constraints + index];
      }

      // Enzyme derivatives of the derived model

      template <ComponentKernels<scalar_type, index_type> ModelT>
      int evaluateGradient(const ModelT& model);

      template <ComponentKernels<scalar_type, index_type> ModelT>
      int evaluateJacobian(const ModelT& model);

      template <ComponentKernels<scalar_type, index_type> ModelT>
      int evaluateHessian(const ModelT& model, RealT sigma);

      // Blocks of the system vectors, which a component views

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

    private:
      template <typename ModelT>
      static constexpr Block internalSize()
      {
        return {static_cast<IdxT>(Utilities::enum_size<typename ModelT::InternalVariablesT>()),
                static_cast<IdxT>(Utilities::enum_size<typename ModelT::InternalConstraintsT>())};
      }

      /// Internal plus external sizes of `ModelT`
      template <typename ModelT>
      static constexpr Block localSize()
      {
        return {static_cast<IdxT>(Utilities::enum_size<typename ModelT::InternalVariablesT>()
                                  + Utilities::enum_size<typename ModelT::ExternalVariablesT>()),
                static_cast<IdxT>(Utilities::enum_size<typename ModelT::InternalConstraintsT>()
                                  + Utilities::enum_size<typename ModelT::ExternalConstraintsT>())};
      }

      void gather(ScalarT* x) const;
      void gatherMultipliers(RealT* lambda) const;
      void setIndices();
      void scatterGradient(const RealT* gradient);
      void scatterConstraints(const ScalarT* g);

      static void keepLowerTriangle(CooBuffer& entries);

      std::string id_;
      Block       size_;            ///< Internal sizes
      Block       offset_;          ///< Global index of each internal block
      Component*  system_{nullptr}; ///< Owner of the system vectors after `allocate()`

      std::vector<const BusT*>            bus_ports_;     ///< Bus at each bus port
      std::vector<std::optional<SignalT>> signal_inputs_; ///< Signal at each signal input

      VectorT      local_x_;            ///< Internal, then external variables
      VectorT      local_g_;            ///< Internal, then external contributions
      IndexVectorT variable_indices_;   ///< Global column of each local variable
      IndexVectorT constraint_indices_; ///< Global row of each local constraint contribution
      CooBuffer    jacobian_entries_;
      CooBuffer    hessian_entries_;
    };
  } // namespace OptimalPowerFlow
} // namespace GridKit
