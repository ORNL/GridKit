/**
 * @file BusBase.hpp
 * @brief Base class of optimal power flow buses.
 */

#pragma once

#include <concepts>
#include <string>
#include <type_traits>

#include <GridKit/Constants.hpp>
#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/OptimalPowerFlow/CooBuffer.hpp>
#include <GridKit/Model/OptimizationEvaluator.hpp>
#include <GridKit/Utilities/Enum.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    /// Variable and constraint counts or offsets for a bus, device or port.
    template <typename index_type>
    struct Block
    {
      index_type variables{0};
      index_type constraints{0};

      constexpr Block& operator+=(const Block& other)
      {
        variables   += other.variables;
        constraints += other.constraints;
        return *this;
      }
    };

    template <typename scalar_type, typename index_type>
    class BusBase;

    /// A bus shares the first variables and constraints of its internal blocks.
    template <typename model_type, typename scalar_type, typename index_type>
    concept BusKernels =
        std::derived_from<model_type, BusBase<scalar_type, index_type>>
        && std::is_final_v<model_type>
        && Utilities::SizedEnum<typename model_type::InternalVariablesT>
        && Utilities::SizedEnum<typename model_type::InternalConstraintsT>
        && model_type::NUM_SHARED_VARIABLES
               <= Utilities::enum_size<typename model_type::InternalVariablesT>()
        && model_type::NUM_SHARED_CONSTRAINTS
               <= Utilities::enum_size<typename model_type::InternalConstraintsT>();

    /**
     * @brief A bus owns the equations that couple its connected components.
     * @tparam scalar_type Scalar used to evaluate the bus.
     * @tparam index_type Index into the system vectors.
     */
    template <typename scalar_type, typename index_type>
    class BusBase : public Model::OptimizationEvaluator<scalar_type, index_type>
    {
      using EvaluatorT = Model::OptimizationEvaluator<scalar_type, index_type>;

    protected:
      using ScalarT      = scalar_type;
      using IdxT         = index_type;
      using RealT        = typename EvaluatorT::RealT;
      using VectorT      = typename EvaluatorT::VectorT;
      using RealVectorT  = typename EvaluatorT::RealVectorT;
      using IndexVectorT = LinearAlgebra::Vector<IdxT, IdxT>;
      using BlockT       = Block<IdxT>;
      using CooBufferT   = CooBuffer<RealT, IdxT>;

    public:
      virtual Model::ConfigurationChecks verify() const = 0;

      /// Bind the bus to its contiguous blocks of the system vectors.
      int bind(VectorT&     x,
               RealVectorT& x_lower,
               RealVectorT& x_upper,
               RealVectorT& gradient,
               VectorT&     g,
               RealVectorT& g_lower,
               RealVectorT& g_upper,
               RealVectorT& lambda,
               BlockT       offset);

      /// Fix a bus variable within its bounds without changing its current value.
      int fixVariable(IdxT index, RealT value);

      const std::string& id() const
      {
        return id_;
      }

      const BlockT& blockSize() const
      {
        return size_;
      }

      const BlockT& blockOffset() const
      {
        return offset_;
      }

      /**
       * @return Counts of leading variables that ports may read and leading
       * constraints to which they may contribute.
       */
      const BlockT& sharedBlockSize() const
      {
        return shared_size_;
      }

      /// Current into the bus [p.u.]
      struct Current
      {
        ScalarT ir;
        ScalarT ii;
      };

      /// Number of the bus in the case
      virtual IdxT number() const = 0;

      /// Real voltage [p.u.]
      virtual const ScalarT& Vr() const = 0;

      /// Imaginary voltage [p.u.]
      virtual const ScalarT& Vi() const = 0;

      /**
       * @brief Terminal current into the bus on the system base [p.u.]
       * @param[in] P Active power injection [p.u.]
       * @param[in] Q Reactive power injection [p.u.]
       * @pre The bus voltage is nonzero.
       * @return Real and imaginary parts of the current.
       */
      Current current(const ScalarT& P, const ScalarT& Q) const
      {
        const ScalarT v2 = Vr() * Vr() + Vi() * Vi();
        return {(P * Vr() + Q * Vi()) / v2, (P * Vi() - Q * Vr()) / v2};
      }

      int allocate() override
      {
        return 0;
      }

      int tagInequality() override
      {
        return 0;
      }

      int initialize() override
      {
        return 0;
      }

      /// Buses contribute no cost by default.
      int evaluateObjective() override
      {
        this->f_ = ZERO<RealT>;
        return 0;
      }

      int evaluateGradient() override
      {
        return 0;
      }

      int evaluateJacobian() override
      {
        return 0;
      }

      int evaluateHessian([[maybe_unused]] RealT sigma) override
      {
        return 0;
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
      template <BusKernels<scalar_type, index_type> bus_type>
      BusBase(std::type_identity<bus_type>, std::string id);

      using EvaluatorT::g_;
      using EvaluatorT::g_lower_;
      using EvaluatorT::g_upper_;
      using EvaluatorT::gradient_;
      using EvaluatorT::lambda_;
      using EvaluatorT::tag_;
      using EvaluatorT::x_;
      using EvaluatorT::x_lower_;
      using EvaluatorT::x_upper_;

      IndexVectorT variable_indices_;
      IndexVectorT constraint_indices_;
      CooBufferT   jacobian_entries_;
      CooBufferT   hessian_entries_;

    private:
      std::string id_;
      BlockT      size_;
      BlockT      offset_;
      BlockT      shared_size_;
    };
  } // namespace OptimalPowerFlow
} // namespace GridKit
