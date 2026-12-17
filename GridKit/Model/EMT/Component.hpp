/**
 * @file Component.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Base class of EMT components.
 */

#pragma once

#include <cassert>
#include <complex>
#include <concepts>
#include <cstddef>
#include <memory>
#include <numeric>
#include <span>
#include <string>
#include <type_traits>
#include <typeinfo>
#include <utility>
#include <vector>

#include <GridKit/Constants.hpp>
#include <GridKit/LinearAlgebra/Vector/Vector.hpp>
#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/EMT/ComponentData.hpp>
#include <GridKit/Model/Evaluator.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Errors.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace EMT
  {
    using Log = ::GridKit::Utilities::Logger;

    template <typename scalar_type, typename index_type>
    class Component;

    template <typename scalar_type, typename index_type>
    class SystemModel;

    /// Constant sizes and a final type, so Enzyme sees the layout and calls the kernels directly.
    /// A model satisfies it, and so does a set of kernels that a model selects among.
    template <typename ModelT, typename ScalarT, typename IdxT>
    concept ComponentKernels =
        std::is_final_v<ModelT>
        && ModelT::NUM_INTERNAL_VARIABLES.size() == Utilities::enum_size<typename ModelT::InternalVariablesT>()
        && ModelT::NUM_BUS_VARIABLES.size() == Utilities::enum_size<typename ModelT::BusesT>()
        && ModelT::NUM_INPUT_VARIABLES.size() == Utilities::enum_size<typename ModelT::InputsT>()
        && ModelT::NUM_OUTPUT_VARIABLES.size() == Utilities::enum_size<typename ModelT::OutputsT>();

    /// `input` reads constant signals, and the model keeps an entry of `variable` at zero where the same entry of `input` is not.
    /// A value written to the input, or that of the command the case names for it, takes effect on an entry when that entry of `variable` is zero
    template <Utilities::SizedEnum InputT, Utilities::SizedEnum VariableT>
    struct ZeroCrossing
    {
      InputT    input;
      VariableT variable;
    };

    template <Utilities::SizedEnum InputT, Utilities::SizedEnum VariableT>
    ZeroCrossing(InputT, VariableT) -> ZeroCrossing<InputT, VariableT>;

    /**
     * @brief EMT component, which views its blocks of the system vectors
     *
     * At a bus, a model reads the variables it is connected to and adds to
     * their residuals. An input reads the variables it is connected to. An output
     * is a value that the model computes, added to the residuals of the
     * variables it is connected to. Each output is evaluated with the
     * residual only when it is connected, and otherwise only for a monitor.
     *
     * Values, tolerances and parameters are `LinearAlgebra::Vector`, read
     * through `getData()`. Indices and connections are `std::vector`, as in
     * PhasorDynamics.
     */
    template <typename scalar_type, typename index_type>
    class Component : public Model::Evaluator<scalar_type, index_type>
    {
      friend class SystemModel<scalar_type, index_type>;

      using EvaluatorT = Model::Evaluator<scalar_type, index_type>;

    protected:
      using ScalarT      = scalar_type;
      using IdxT         = index_type;
      using RealT        = typename EvaluatorT::RealT;
      using VectorT      = typename EvaluatorT::VectorT;
      using CsrMatrixT   = typename EvaluatorT::CsrMatrixT;
      using RealVectorT  = LinearAlgebra::Vector<RealT, IdxT>;
      using IndexVectorT = LinearAlgebra::Vector<IdxT, IdxT>;

    private:
      struct Time
      {
        RealT t{ZERO<RealT>};
        RealT alpha{ONE<RealT>};
      };

      Time  local_time_;
      Time* clock_{&local_time_}; ///< Bound components share the system time and Jacobian coefficient.

    public:
      /// Local variables of `component`, at `indices`, that a bus, an input or an output is connected to
      struct Connection
      {
        Component*        component{nullptr};
        std::vector<IdxT> indices;
        bool              fixed{false}; ///< A model-owned connection cannot be rewired
      };

      /// Derivative entries in global indices
      struct CooBuffer
      {
        int resize(IdxT capacity)
        {
          if (rows.resize(capacity) != 0 || cols.resize(capacity) != 0 || values.resize(capacity) != 0)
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

      virtual Model::ConfigurationChecks verify() const = 0;

      template <Utilities::SizedEnum InputT>
      int connectInput(InputT input, Component& component, std::vector<IdxT> indices);

      template <Utilities::SizedEnum OutputT>
      int connectOutput(OutputT output, Component& component, std::vector<IdxT> indices);

      /// Size of internal variable `variable`
      template <Utilities::SizedEnum VariableT>
      IdxT size(VariableT variable) const
      {
        const auto index = static_cast<IdxT>(variable);
        assert(index + 1 < offsets_.size());
        return offsets_[index + 1] - offsets_[index];
      }

      /// Values of internal variable `variable`, once the system is allocated
      template <Utilities::SizedEnum VariableT>
      std::span<ScalarT> y(VariableT variable)
      {
        return internal(y_, variable);
      }

      /// Derivatives of internal variable `variable`, once the system is allocated
      template <Utilities::SizedEnum VariableT>
      std::span<ScalarT> yp(VariableT variable)
      {
        return internal(yp_, variable);
      }

      /// Residuals of internal variable `variable`, once the system is allocated
      template <Utilities::SizedEnum VariableT>
      std::span<ScalarT> getResidual(VariableT variable)
      {
        return internal(f_, variable);
      }

      /// Absolute tolerances of internal variable `variable`, once the system is allocated
      template <Utilities::SizedEnum VariableT>
      std::span<ScalarT> absoluteTolerance(VariableT variable)
      {
        return internal(abs_tol_, variable);
      }

      /// Number of entries of output `output`
      template <Utilities::SizedEnum OutputT>
      IdxT outputSize(OutputT output) const
      {
        return outputs_[static_cast<IdxT>(output)].indices.size();
      }

      /// True if `output` is added to a residual
      template <Utilities::SizedEnum OutputT>
      bool outputConnected(OutputT output) const
      {
        return residual_indices_[size_ + buses_size_ + outputOffset(output)] != INVALID_INDEX<IdxT>;
      }

      /// Entries of output `output` that `evaluateOutputs` evaluated last, zero before the first evaluation
      template <Utilities::SizedEnum OutputT>
      std::span<const ScalarT> getOutput(OutputT output) const
      {
        return {output_values_.getData() + outputOffset(output), outputSize(output)};
      }

      /// Evaluate every output at the current values, whether or not it is connected
      virtual int evaluateOutputs()
      {
        return 0;
      }

      /// Case id, or `id.symbol` for a submodel
      const std::string& id() const
      {
        return id_;
      }

      int bind(VectorT& y, VectorT& yp, VectorT& f, VectorT& abs_tol, IdxT offset);

      /**
       * @brief Set system frequency and power bases.
       *
       * @param[in] freq_system_base - System frequency base in Hz.
       * @param[in] va_system_base - System power base in VA.
       */
      void setSystemBase(RealT freq_system_base, RealT va_system_base)
      {
        freq_system_base_ = freq_system_base;
        va_system_base_   = va_system_base;
      }

      /// A model without kernels has no derivative entries
      int allocate() override
      {
        return 0;
      }

      int initialize() override
      {
        return 0;
      }

      /// Components with only algebraic equations inherit the layout's all-false tags
      int tagDifferentiable() override
      {
        return 0;
      }

      /// The relative tolerance, unless a model scales its own
      int setAbsoluteTolerance(RealT rel_tol) override
      {
        return abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
      }

      int evaluateResidual() override;

      int evaluateJacobian() override;

      void updateTime(RealT t, RealT alpha) override
      {
        *clock_ = {t, alpha};
      }

      IdxT size() override
      {
        return size_;
      }

      IdxT nnz() override
      {
        return jacobian_entries_.nnz;
      }

      bool hasJacobian() override
      {
        return true;
      }

      VectorT& y() override
      {
        return y_;
      }

      const VectorT& y() const override
      {
        return y_;
      }

      VectorT& yp() override
      {
        return yp_;
      }

      const VectorT& yp() const override
      {
        return yp_;
      }

      VectorT& getResidual() override
      {
        return f_;
      }

      const VectorT& getResidual() const override
      {
        return f_;
      }

      VectorT& absoluteTolerance() override
      {
        return abs_tol_;
      }

      const VectorT& absoluteTolerance() const override
      {
        return abs_tol_;
      }

      std::vector<bool>& tag() override
      {
        return tag_;
      }

      const std::vector<bool>& tag() const override
      {
        return tag_;
      }

      [[noreturn]] IdxT sizeQuadrature() override
      {
        throw NotImplementedError(__func__);
      }

      [[noreturn]] IdxT sizeParams() override
      {
        throw NotImplementedError(__func__);
      }

      [[noreturn]] VectorT& yB() override
      {
        throw NotImplementedError(__func__);
      }

      [[noreturn]] const VectorT& yB() const override
      {
        throw NotImplementedError(__func__);
      }

      [[noreturn]] VectorT& ypB() override
      {
        throw NotImplementedError(__func__);
      }

      [[noreturn]] const VectorT& ypB() const override
      {
        throw NotImplementedError(__func__);
      }

      [[noreturn]] VectorT& param() override
      {
        throw NotImplementedError(__func__);
      }

      [[noreturn]] const VectorT& param() const override
      {
        throw NotImplementedError(__func__);
      }

      [[noreturn]] VectorT& param_up() override
      {
        throw NotImplementedError(__func__);
      }

      [[noreturn]] const VectorT& param_up() const override
      {
        throw NotImplementedError(__func__);
      }

      [[noreturn]] VectorT& param_lo() override
      {
        throw NotImplementedError(__func__);
      }

      [[noreturn]] const VectorT& param_lo() const override
      {
        throw NotImplementedError(__func__);
      }

      [[noreturn]] int evaluateIntegrand() override
      {
        throw NotImplementedError(__func__);
      }

      [[noreturn]] int initializeAdjoint() override
      {
        throw NotImplementedError(__func__);
      }

      [[noreturn]] int evaluateAdjointResidual() override
      {
        throw NotImplementedError(__func__);
      }

      [[noreturn]] int evaluateAdjointIntegrand() override
      {
        throw NotImplementedError(__func__);
      }

      [[noreturn]] VectorT& getIntegrand() override
      {
        throw NotImplementedError(__func__);
      }

      [[noreturn]] const VectorT& getIntegrand() const override
      {
        throw NotImplementedError(__func__);
      }

      [[noreturn]] VectorT& getAdjointResidual() override
      {
        throw NotImplementedError(__func__);
      }

      [[noreturn]] const VectorT& getAdjointResidual() const override
      {
        throw NotImplementedError(__func__);
      }

      [[noreturn]] VectorT& getAdjointIntegrand() override
      {
        throw NotImplementedError(__func__);
      }

      [[noreturn]] const VectorT& getAdjointIntegrand() const override
      {
        throw NotImplementedError(__func__);
      }

    protected:
      using NotImplementedError = GridKit::Utilities::NotImplementedError;

      /// Initial values and residual scales in the assembled system.
      struct InitialState
      {
        enum class Kind
        {
          variable,
          bus,
          constant,
          signal
        };

        struct Injection
        {
          std::complex<RealT> sum{};
          RealT               scale{ZERO<RealT>};
        };

        Kind                kind{Kind::variable};
        std::complex<RealT> value{};
        RealT               omega{ZERO<RealT>};
        RealT               scale{ZERO<RealT>};
        RealT               rate{ZERO<RealT>}; ///< Derivative of a rotating angle
        Injection           dc;
        Injection           ac;

        void addCurrent(std::complex<RealT> current, RealT frequency)
        {
          scale += std::abs(current);
          if (kind != Kind::bus)
          {
            return;
          }
          auto& injection  = frequency == ZERO<RealT> ? dc : ac;
          injection.sum   += current;
          injection.scale += std::abs(current);
        }
      };

      /// Only the model knows which of its variables and signals are supplied by the case.
      virtual int initializeSignals(std::span<InitialState>)
      {
        return 0;
      }

      virtual int checkInitialState(std::span<InitialState>)
      {
        return 0;
      }

      /// Set only inputs for which the system supplied a constant.
      template <Utilities::SizedEnum InputT>
      int initializeInput(std::span<InitialState> state, InputT input, const InitialValue<RealT>& value) const
      {
        const auto first = size_ + inputOffset(input);
        for (IdxT k = 0; k < value.values.size(); ++k)
        {
          auto& row = state[variable_indices_[first + k]];
          if (row.kind == InitialState::Kind::constant)
          {
            if (value.omega != ZERO<RealT>)
            {
              Log::error() << id() << ": constant input '" << Utilities::enum_name(input) << "' requires numbers\n";
              return 1;
            }
            row.value = value.values[k];
          }
        }
        return 0;
      }

      template <Utilities::SizedEnum InputT>
      int checkInput(std::span<const InitialState> state, InputT input, const InitialValue<RealT>& value) const
      {
        const auto          first = size_ + inputOffset(input);
        InitialValue<RealT> source;
        source.omega = state[variable_indices_[first]].omega;
        for (IdxT k = 0; k < value.values.size(); ++k)
        {
          const auto& row = state[variable_indices_[first + k]];
          if (row.omega != source.omega)
          {
            return 1;
          }
          source.values.push_back(row.value);
        }
        if (!value.matches(source))
        {
          Log::error() << id() << ": input '" << Utilities::enum_name(input) << "' disagrees with its source\n";
          return 1;
        }
        return 0;
      }

      template <Utilities::SizedEnum OutputT>
      void initializeOutput(std::span<InitialState> state, OutputT output, const InitialValue<RealT>& value, RealT rate = ZERO<RealT>) const
      {
        const auto first = size_ + buses_size_ + outputOffset(output);
        for (IdxT k = 0; k < value.values.size(); ++k)
        {
          const auto index = residual_indices_[first + k];
          if (index == INVALID_INDEX<IdxT>)
          {
            continue;
          }
          auto& row = state[index];
          if (row.kind == InitialState::Kind::signal)
          {
            row.value = value.values[k];
            row.omega = value.omega;
            row.rate  = rate;
            row.scale = std::abs(row.value);
          }
          else
          {
            row.addCurrent(value.values[k], value.omega);
          }
        }
      }

      Component();

      template <ComponentKernels<scalar_type, index_type> ModelT>
      explicit Component(std::type_identity<ModelT>);

      void setLayout(const std::vector<IdxT>& variables,
                     const std::vector<IdxT>& buses,
                     const std::vector<IdxT>& inputs,
                     const std::vector<IdxT>& outputs);

      /// Local index of the first entry of internal variable `variable`
      template <Utilities::SizedEnum VariableT>
      IdxT offset(VariableT variable) const
      {
        return offsets_[static_cast<IdxT>(variable)];
      }

      template <Utilities::SizedEnum BusT>
      Component& connectedBus(BusT bus) const
      {
        return *buses_[static_cast<IdxT>(bus)].component;
      }

      /// Index of the first external variable of `bus`, among the external values and the residuals at the buses
      template <Utilities::SizedEnum BusT>
      IdxT busOffset(BusT bus) const
      {
        return bus_offsets_[static_cast<IdxT>(bus)];
      }

      /// Local index of entry `entry` of `bus`, after the internal variables, for a submodel connection
      template <Utilities::SizedEnum BusT>
      IdxT local(BusT bus, IdxT entry) const
      {
        return size_ + busOffset(bus) + entry;
      }

      /// Index of the first external value of `input`, after those of the buses
      template <Utilities::SizedEnum InputT>
      IdxT inputOffset(InputT input) const
      {
        return input_offsets_[static_cast<IdxT>(input)];
      }

      /// Index of the first entry of `output`, among the outputs
      template <Utilities::SizedEnum OutputT>
      IdxT outputOffset(OutputT output) const
      {
        return output_offsets_[static_cast<IdxT>(output)];
      }

      template <typename ModelT, Utilities::SizedEnum SymbolT, typename... Args>
      ModelT& addSubmodel(SymbolT symbol, Args&&... args);

      /// Append one of a parameter-sized series of submodels.
      template <typename ModelT, typename... Args>
      ModelT& addSubmodel(std::string name, Args&&... args)
      {
        auto model  = std::make_unique<ModelT>(std::forward<Args>(args)...);
        model->id_  = std::move(name);
        auto& added = *model;
        submodels_.push_back(std::move(model));
        return added;
      }

      /// Scale the cached partials of a linear function of values only.
      void setScaledJacobian(RealT factor)
      {
        const RealT* dfdy   = dfdy_.getData();
        RealT*       values = jacobian_entries_.values.getData();
        for (IdxT entry = 0; entry < jacobian_entries_.nnz; ++entry)
        {
          values[entry] = factor * dfdy[entry];
        }
      }

      template <typename ModelT, Utilities::SizedEnum SymbolT>
      ModelT& submodel(SymbolT symbol);

      template <typename ModelT, Utilities::SizedEnum SymbolT>
      const ModelT& submodel(SymbolT symbol) const;

      template <typename ModelT, typename T>
      void evaluateKernels(const ModelT& model, const T* y, const T* yp, const T* w, const T* wp, T* f) const;

      template <typename ModelT>
      int evaluateResidual(const ModelT& model);

      template <typename ModelT>
      int evaluateOutputs(const ModelT& model);

      std::pair<const ScalarT*, const ScalarT*> gather();

      /// Derivative entries and partials of a model whose parameters size its layout
      template <typename ModelT>
      int allocate(const ModelT& model);

      /// Partials at the current values, then dF/dy + alpha dF/dy', of such a model that is not linear
      template <typename ModelT>
      int evaluateJacobian(const ModelT& model);

      ScalarT externalTolerance(IdxT external) const;

      /// Absolute tolerances of output `output`, which a signal that follows it takes
      template <Utilities::SizedEnum OutputT>
      std::span<ScalarT> outputTolerance(OutputT output)
      {
        return {output_tol_.getData() + outputOffset(output), outputSize(output)};
      }

      /// Enzyme dF/dy + alpha dF/dy' of a fixed-layout model
      template <ComponentKernels<scalar_type, index_type> KernelsT>
      int evaluateJacobian(const KernelsT& kernels);

      /// Simulation time [s], shared with the monitor and time-dependent models.
      const RealT& time() const
      {
        return clock_->t;
      }

      VectorT           y_;                             ///< Internal values, a view of the system values once bound
      VectorT           yp_;                            ///< Internal derivatives, a view of the system derivatives once bound
      VectorT           f_;                             ///< Internal residuals, a view of the system residuals once bound
      VectorT           abs_tol_;                       ///< Internal absolute tolerances, a view of the system tolerances once bound
      bool              uses_input_tolerances_{false};  ///< Scale internal variables after input tolerances are known
      std::vector<bool> tag_;                           ///< Internal variables whose derivatives a residual uses
      std::vector<bool> external_tag_;                  ///< External values whose derivatives a residual uses, in bus and input order
      RealT             freq_system_base_{ZERO<RealT>}; ///< System frequency base [Hz]
      RealT             va_system_base_{ZERO<RealT>};   ///< System power base [VA]

      /// System indices of the internal and external values and residuals.
      std::vector<IdxT> variable_indices_;
      std::vector<IdxT> residual_indices_;

    private:
      /// Entries of internal variable `variable` in `vector`, a view of the internal block
      template <Utilities::SizedEnum VariableT>
      std::span<ScalarT> internal(VectorT& vector, VariableT variable)
      {
        return {vector.getData() + offset(variable), size(variable)};
      }

      template <typename ModelT>
      int evaluatePartials(const ModelT& model);

      /// Local values of a fixed layout: internal variables, buses and inputs
      template <typename ModelT>
      static constexpr IdxT valueSize()
      {
        return std::accumulate(ModelT::NUM_INTERNAL_VARIABLES.begin(), ModelT::NUM_INTERNAL_VARIABLES.end(), IdxT{0})
               + std::accumulate(ModelT::NUM_BUS_VARIABLES.begin(), ModelT::NUM_BUS_VARIABLES.end(), IdxT{0})
               + std::accumulate(ModelT::NUM_INPUT_VARIABLES.begin(), ModelT::NUM_INPUT_VARIABLES.end(), IdxT{0});
      }

      /// Local residuals of a fixed layout: internal variables, buses and outputs
      template <typename ModelT>
      static constexpr IdxT residualSize()
      {
        return std::accumulate(ModelT::NUM_INTERNAL_VARIABLES.begin(), ModelT::NUM_INTERNAL_VARIABLES.end(), IdxT{0})
               + std::accumulate(ModelT::NUM_BUS_VARIABLES.begin(), ModelT::NUM_BUS_VARIABLES.end(), IdxT{0})
               + std::accumulate(ModelT::NUM_OUTPUT_VARIABLES.begin(), ModelT::NUM_OUTPUT_VARIABLES.end(), IdxT{0});
      }

      int  connect(Connection& connection, Component& component, std::vector<IdxT> indices, IdxT limit);
      void scatter(const ScalarT* f);
      void setIndices();

      std::string                             id_;             ///< Case id, or `id.symbol` for a submodel
      IdxT                                    size_{0};        ///< Number of internal variables
      std::vector<IdxT>                       offsets_;        ///< First local index of each internal variable, then the internal size
      std::vector<IdxT>                       bus_offsets_;    ///< First external value of each bus
      std::vector<IdxT>                       input_offsets_;  ///< First external value of each input, after those of the buses
      std::vector<IdxT>                       output_offsets_; ///< First entry of each output
      std::vector<Connection>                 buses_;          ///< Connection of each bus, in enumeration order
      std::vector<Connection>                 inputs_;         ///< Connection of each input, in enumeration order
      std::vector<Connection>                 outputs_;        ///< Connection of each output, in enumeration order
      IdxT                                    buses_size_{0};  ///< Number of external variables of the buses
      std::vector<std::unique_ptr<Component>> submodels_;      ///< In the order of the parent's submodel enumeration

      VectorT     output_values_;    ///< Entries of each output, as evaluated last
      VectorT     output_tol_;       ///< Absolute tolerance of each output entry, the relative tolerance unless the model sets it
      VectorT     local_y_;          ///< External values, gathered from the system values
      VectorT     local_yp_;         ///< External derivatives, gathered from the system derivatives
      VectorT     local_f_;          ///< Local residuals: internal, buses, outputs
      CooBuffer   jacobian_entries_; ///< Jacobian entries in system indices
      RealVectorT dfdy_;             ///< dF/dy of each entry
      RealVectorT dfdyp_;            ///< dF/dy' of each entry

      ScalarT* system_y_{nullptr};       ///< System values, once bound
      ScalarT* system_yp_{nullptr};      ///< System derivatives, once bound
      ScalarT* system_f_{nullptr};       ///< System residuals, once bound
      ScalarT* system_abs_tol_{nullptr}; ///< System absolute tolerances, once bound
    };

    /// Return the component as its concrete model, or nullptr on a mismatch.
    template <typename ModelT, typename ScalarT, typename IdxT>
    ModelT* modelCast(Component<ScalarT, IdxT>* component)
    {
      static_assert(std::is_final_v<ModelT>);
      if (component == nullptr || typeid(*component) != typeid(ModelT))
      {
        return nullptr;
      }
      return static_cast<ModelT*>(component);
    }
  } // namespace EMT
} // namespace GridKit
