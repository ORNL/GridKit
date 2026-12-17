/**
 * @file ComponentImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the EMT component base class.
 *
 * Local values of a component, in order:
 * - internal variables, `size_` entries, variable `v` starting at `offset(v)`
 * - external values: those of each bus, then those of each input
 *
 * Local residuals of a component, in order:
 * - those of the internal variables
 * - external residuals: those of each bus, then those of each output
 *
 * `variable_indices_` maps each local value to its system variable, and
 * `residual_indices_` each local residual to its system residual.
 *
 * Kernels of a model take `(y, yp, w, wp, f)`:
 * - `y`, `yp`: internal values and derivatives, indexed by `offset(v)`
 * - `w`, `wp`: external values and derivatives, indexed by
 *   `busOffset(t) + k` or `inputOffset(i) + k`
 * - `f`: the block the kernel writes. `internalResidual` writes the internal
 *   residuals. `externalResidual`, of a model with buses, writes what the
 *   model adds at its buses, indexed by `busOffset(t) + k`.
 *
 * A parameter-sized model stores its offsets after `setLayout`. Fixed-layout
 * kernels use compile-time offsets.
 *
 * A model with outputs provides `output(o, y, yp, w, wp, g)`, which writes the
 * entries of output `o` to `g`, from its first. An output is evaluated with
 * the residual only when it is connected, and otherwise only by
 * `evaluateOutputs`, for a monitor.
 *
 * A model forwards `allocate`, `evaluateOutputs` if it has outputs, and
 * `evaluateResidual` and `evaluateJacobian` if it is not linear, to this class
 * from the file that instantiates it. A linear model forwards neither, since
 * this class evaluates both from the partials that `allocate` stores. A model
 * that is linear but for a term in time forwards `evaluateResidual` only.
 *
 * The scalar type `T` of a kernel is `ScalarT` for the residual and a
 * dependency-tracking variable for the partials.
 *
 * A component adds to the system residual, so the system zeroes the residual
 * before evaluating its components.
 */

#pragma once

#include <algorithm>
#include <concepts>
#include <format>
#include <new>
#include <numeric>
#include <stdexcept>
#include <utility>

#include <GridKit/Model/EMT/Component.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Construct an empty component.
     *
     * A model sizes itself with `setLayout`.
     *
     * @throws std::bad_alloc if the derivative entries cannot be allocated.
     */
    template <typename scalar_type, typename index_type>
    Component<scalar_type, index_type>::Component()
    {
      // Sized even when empty, since an unsized vector reports stale data
      if (jacobian_entries_.resize(0) != 0 || dfdy_.resize(0) != 0 || dfdyp_.resize(0) != 0)
      {
        Log::error() << "EMT::Component: failed to allocate the derivative entries\n";
        throw std::bad_alloc{};
      }
    }

    /**
     * @brief Construct a fixed-layout component sized from the constants of `ModelT`.
     *
     * The derivative entries are allocated for a dense local Jacobian.
     *
     * @tparam ModelT Final model with constant `NUM_INTERNAL_VARIABLES`,
     *         `NUM_BUS_VARIABLES`, `NUM_INPUT_VARIABLES` and
     *         `NUM_OUTPUT_VARIABLES`.
     *
     * @throws std::bad_alloc if the derivative entries cannot be allocated.
     */
    template <typename scalar_type, typename index_type>
    template <ComponentKernels<scalar_type, index_type> ModelT>
    Component<scalar_type, index_type>::Component(std::type_identity<ModelT>)
    {
      const std::vector<IdxT> variables(ModelT::NUM_INTERNAL_VARIABLES.begin(), ModelT::NUM_INTERNAL_VARIABLES.end());
      const std::vector<IdxT> buses(ModelT::NUM_BUS_VARIABLES.begin(), ModelT::NUM_BUS_VARIABLES.end());
      const std::vector<IdxT> inputs(ModelT::NUM_INPUT_VARIABLES.begin(), ModelT::NUM_INPUT_VARIABLES.end());
      const std::vector<IdxT> outputs(ModelT::NUM_OUTPUT_VARIABLES.begin(), ModelT::NUM_OUTPUT_VARIABLES.end());
      setLayout(variables, buses, inputs, outputs);

      if (jacobian_entries_.resize(residualSize<ModelT>() * valueSize<ModelT>()) != 0 || dfdy_.resize(0) != 0 || dfdyp_.resize(0) != 0)
      {
        Log::error() << "EMT::Component: failed to allocate the derivative entries\n";
        throw std::bad_alloc{};
      }
    }

    /**
     * @brief Connect `input` to the local values of `component` at `indices`.
     *
     * @tparam InputT Input enumeration of the model.
     * @param[in] input Input to connect.
     * @param[in] component Component whose values the input reads.
     * @param[in] indices Local index in `component` of each of those values.
     * @return 0 on success, 1 if the connection is fixed, `indices` has the wrong size or an index is out of range.
     *
     * @pre `setLayout` has sized both components.
     */
    template <typename scalar_type, typename index_type>
    template <Utilities::SizedEnum InputT>
    int Component<scalar_type, index_type>::connectInput(InputT input, Component& component, std::vector<IdxT> indices)
    {
      return connect(inputs_[static_cast<IdxT>(input)], component, std::move(indices), component.variable_indices_.size());
    }

    /**
     * @brief Connect `output` to the local residuals of `component` at `indices`.
     *
     * @tparam OutputT Output enumeration of the model.
     * @param[in] output Output to connect.
     * @param[in] component Component whose residuals the output is added to.
     * @param[in] indices Local index in `component` of each of those residuals.
     * @return 0 on success, 1 if `indices` has the wrong size or an index is out of range.
     *
     * @pre `setLayout` has sized both components.
     */
    template <typename scalar_type, typename index_type>
    template <Utilities::SizedEnum OutputT>
    int Component<scalar_type, index_type>::connectOutput(OutputT output, Component& component, std::vector<IdxT> indices)
    {
      return connect(outputs_[static_cast<IdxT>(output)], component, std::move(indices), component.residual_indices_.size());
    }

    /**
     * @brief Set `connection` to the local variables of `component` at `indices`.
     *
     * @param[in,out] connection Connection of a bus, an input or an output.
     * @param[in] component Component to connect to.
     * @param[in] indices Local index in `component` of each variable.
     * @param[in] limit Number of local variables of `component` that the connection may name.
     * @return 0 on success, 1 for a fixed connection or invalid indices.
     */
    template <typename scalar_type, typename index_type>
    int Component<scalar_type, index_type>::connect(Connection& connection, Component& component, std::vector<IdxT> indices, IdxT limit)
    {
      if (connection.fixed || indices.size() != connection.indices.size())
      {
        return 1;
      }
      if (std::ranges::any_of(indices, [limit](IdxT local)
                              { return local >= limit; }))
      {
        return 1;
      }

      connection = {&component, std::move(indices)};
      return 0;
    }

    /**
     * @brief Absolute tolerance of external value `external`.
     *
     * @param[in] external Index among the external values, `busOffset(t) + k` or `inputOffset(i) + k`.
     * @return Tolerance set by the component that owns the variable.
     *
     * @pre The system has resolved the indices of this component, and the
     *      owner has set its tolerance.
     */
    template <typename scalar_type, typename index_type>
    typename Component<scalar_type, index_type>::ScalarT Component<scalar_type, index_type>::externalTolerance(IdxT external) const
    {
      return system_abs_tol_[variable_indices_[size_ + external]];
    }

    /**
     * @brief Add the residual of a linear model to the system residual.
     *
     * The residual of a linear model is its constant partials dF/dy and
     * dF/dy' applied to the values and the derivatives, so no kernel is
     * evaluated. A model with any other term forwards `evaluateResidual`
     * to its kernels.
     *
     * @return 0.
     *
     * @pre `allocate` has stored the partials.
     */
    template <typename scalar_type, typename index_type>
    int Component<scalar_type, index_type>::evaluateResidual()
    {
      const IdxT*  rows  = jacobian_entries_.rows.getData();
      const IdxT*  cols  = jacobian_entries_.cols.getData();
      const RealT* dfdy  = dfdy_.getData();
      const RealT* dfdyp = dfdyp_.getData();
      for (IdxT entry = 0; entry < jacobian_entries_.nnz; ++entry)
      {
        system_f_[rows[entry]] += dfdy[entry] * system_y_[cols[entry]] + dfdyp[entry] * system_yp_[cols[entry]];
      }
      return 0;
    }

    /**
     * @brief Set the Jacobian entries to dF/dy + alpha dF/dy'.
     *
     * @return 0.
     *
     * @pre `allocate` has stored the partials of the entries.
     */
    template <typename scalar_type, typename index_type>
    int Component<scalar_type, index_type>::evaluateJacobian()
    {
      const RealT* dfdy   = dfdy_.getData();
      const RealT* dfdyp  = dfdyp_.getData();
      RealT*       values = jacobian_entries_.values.getData();
      for (IdxT entry = 0; entry < jacobian_entries_.nnz; ++entry)
      {
        values[entry] = dfdy[entry] + clock_->alpha * dfdyp[entry];
      }
      return 0;
    }

    /**
     * @brief Size the internal variables, the buses, the inputs and the outputs.
     *
     * @param[in] variables Size of each internal variable, in enumeration order.
     * @param[in] buses Number of external variables of each bus, in enumeration order.
     * @param[in] inputs Number of external variables of each input, in enumeration order.
     * @param[in] outputs Number of entries of each output, in enumeration order.
     *
     * @throws std::logic_error if the layout is already set.
     * @throws std::bad_alloc if the local vectors cannot be allocated.
     *
     * @post No bus, input or output is connected.
     */
    template <typename scalar_type, typename index_type>
    void Component<scalar_type, index_type>::setLayout(const std::vector<IdxT>& variables,
                                                       const std::vector<IdxT>& buses,
                                                       const std::vector<IdxT>& inputs,
                                                       const std::vector<IdxT>& outputs)
    {
      // The parameters of a model fix its variables, so a layout is set once
      if (!offsets_.empty())
      {
        throw std::logic_error("EMT::Component: the layout is already set");
      }

      offsets_.assign(1, 0);
      for (const IdxT variable : variables)
      {
        offsets_.push_back(offsets_.back() + variable);
      }
      size_ = offsets_.back();

      // Sizes the connections of one kind, whose offsets start at `first`
      const auto size = [](const std::vector<IdxT>& sizes, std::vector<Connection>& connections, std::vector<IdxT>& offsets, IdxT first)
      {
        IdxT total = 0;
        for (const IdxT entries : sizes)
        {
          connections.push_back({nullptr, std::vector<IdxT>(entries)});
          offsets.push_back(first + total);
          total += entries;
        }
        return total;
      };
      buses_size_              = size(buses, buses_, bus_offsets_, 0);
      const IdxT inputs_size   = size(inputs, inputs_, input_offsets_, buses_size_);
      const IdxT outputs_size  = size(outputs, outputs_, output_offsets_, 0);
      const IdxT external_size = buses_size_ + inputs_size;

      tag_.assign(size_, false);
      external_tag_.assign(external_size, false);
      variable_indices_.assign(size_ + external_size, INVALID_INDEX<IdxT>);
      residual_indices_.assign(size_ + buses_size_ + outputs_size, INVALID_INDEX<IdxT>);
      if (output_values_.resize(outputs_size) != 0
          || output_tol_.resize(outputs_size) != 0
          || local_y_.resize(external_size) != 0
          || local_yp_.resize(external_size) != 0
          || local_f_.resize(residual_indices_.size()) != 0)
      {
        Log::error() << "EMT::Component: failed to allocate the local variables\n";
        throw std::bad_alloc{};
      }
    }

    /**
     * @brief Bind this component to its block of the system vectors.
     *
     * @param[in] y System values.
     * @param[in] yp System derivatives.
     * @param[in] f System residuals.
     * @param[in] abs_tol System absolute tolerances.
     * @param[in] offset System index of the first internal variable.
     * @return 0 on success, 1 if a view cannot be set.
     *
     * @pre The system vectors are sized.
     * @post The component views its block and has the system index of each
     *       internal variable and residual.
     */
    template <typename scalar_type, typename index_type>
    int Component<scalar_type, index_type>::bind(VectorT& y, VectorT& yp, VectorT& f, VectorT& abs_tol, IdxT offset)
    {
      if (y_.setData(y.getData() + offset, size_) != 0
          || yp_.setData(yp.getData() + offset, size_) != 0
          || f_.setData(f.getData() + offset, size_) != 0
          || abs_tol_.setData(abs_tol.getData() + offset, size_) != 0)
      {
        return 1;
      }

      // A connection to an internal variable of a later component resolves once every component is bound
      std::iota(variable_indices_.data(), variable_indices_.data() + size_, offset);
      std::iota(residual_indices_.data(), residual_indices_.data() + size_, offset);

      system_y_       = y.getData();
      system_yp_      = yp.getData();
      system_f_       = f.getData();
      system_abs_tol_ = abs_tol.getData();
      return 0;
    }

    /**
     * @brief Construct submodel `symbol`, owned by this component and evaluated by the system.
     *
     * The submodel is named by its symbol, and the system prefixes the id of
     * its parent.
     *
     * @tparam ModelT Model of the submodel.
     * @tparam SymbolT Submodel enumeration of the parent.
     * @tparam Args Constructor argument types of `ModelT`.
     */
    template <typename scalar_type, typename index_type>
    template <typename ModelT, Utilities::SizedEnum SymbolT, typename... Args>
    ModelT& Component<scalar_type, index_type>::addSubmodel(SymbolT symbol, Args&&... args)
    {
      const auto index = static_cast<IdxT>(symbol);
      if (submodels_.size() <= index)
      {
        submodels_.resize(index + 1);
      }

      auto submodel     = std::make_unique<ModelT>(std::forward<Args>(args)...);
      submodel->id_     = Utilities::enum_name(symbol);
      ModelT& added     = *submodel;
      submodels_[index] = std::move(submodel);
      return added;
    }

    /**
     * @brief Submodel `symbol` as a `ModelT`.
     *
     * @tparam ModelT Model of the submodel.
     * @tparam SymbolT Submodel enumeration of the parent.
     *
     * @pre `addSubmodel` added `symbol`, if at all, as a `ModelT`.
     *
     * @throws std::invalid_argument if the submodel is absent.
     */
    template <typename scalar_type, typename index_type>
    template <typename ModelT, Utilities::SizedEnum SymbolT>
    const ModelT& Component<scalar_type, index_type>::submodel(SymbolT symbol) const
    {
      const auto index = static_cast<IdxT>(symbol);
      if (index >= submodels_.size() || !submodels_[index])
      {
        throw std::invalid_argument(std::format("{}: submodel '{}' is absent", id_, Utilities::enum_name(symbol)));
      }
      return static_cast<const ModelT&>(*submodels_[index]);
    }

    /**
     * @brief Submodel `symbol` as a `ModelT`, for a caller that sets its values.
     *
     * @tparam ModelT Model of the submodel.
     * @tparam SymbolT Submodel enumeration of the parent.
     *
     * @throws std::invalid_argument if the submodel is absent.
     */
    template <typename scalar_type, typename index_type>
    template <typename ModelT, Utilities::SizedEnum SymbolT>
    ModelT& Component<scalar_type, index_type>::submodel(SymbolT symbol)
    {
      return const_cast<ModelT&>(std::as_const(*this).template submodel<ModelT>(symbol));
    }

    /**
     * @brief Write the residuals of `model`: of its variables, at its
     *        buses, and each of its outputs that is connected.
     *
     * A model provides the kernel of each kind it has: `internalResidual`,
     * `externalResidual` if it has buses, and `output` if it has outputs.
     *
     * @tparam ModelT Model providing the kernels.
     * @tparam T Scalar type of the kernels.
     * @param[in] model This component as its derived type.
     * @param[in] y Internal values.
     * @param[in] yp Internal derivatives.
     * @param[in] w External values.
     * @param[in] wp External derivatives.
     * @param[out] f Local residuals: internal, then those at the buses and the outputs.
     *
     * @pre The system has resolved the indices of this component.
     */
    template <typename scalar_type, typename index_type>
    template <typename ModelT, typename T>
    void Component<scalar_type, index_type>::evaluateKernels(
        const ModelT& model, const T* y, const T* yp, const T* w, const T* wp, T* f) const
    {
      model.internalResidual(y, yp, w, wp, f);
      if constexpr (!std::same_as<typename ModelT::BusesT, Utilities::EmptyEnum>)
      {
        model.externalResidual(y, yp, w, wp, f + size_);
      }
      if constexpr (!std::same_as<typename ModelT::OutputsT, Utilities::EmptyEnum>)
      {
        for (const auto output : Utilities::enum_values<typename ModelT::OutputsT>())
        {
          if (outputConnected(output))
          {
            model.output(output, y, yp, w, wp, f + size_ + buses_size_ + outputOffset(output));
          }
        }
      }
    }

    /**
     * @brief Evaluate the kernels of `model` and add the result to the system residual.
     *
     * @tparam ModelT Model providing the kernels.
     * @param[in] model This component as its derived type.
     * @return 0.
     *
     * @pre The system has bound this component and resolved its indices.
     */
    template <typename scalar_type, typename index_type>
    template <typename ModelT>
    int Component<scalar_type, index_type>::evaluateResidual(const ModelT& model)
    {
      const auto [w, wp] = gather();
      ScalarT* f         = local_f_.getData();

      local_f_.setToZero();
      evaluateKernels(model, y_.getData(), yp_.getData(), w, wp, f);
      scatter(f);
      return 0;
    }

    /**
     * @brief Evaluate every output of `model` at the current values.
     *
     * The outputs are evaluated whether or not they are connected.
     *
     * @tparam ModelT Model providing `output`.
     * @param[in] model This component as its derived type.
     * @return 0.
     *
     * @pre The system has bound this component and resolved its indices.
     * @post `getOutput` gives the entries of each output.
     */
    template <typename scalar_type, typename index_type>
    template <typename ModelT>
    int Component<scalar_type, index_type>::evaluateOutputs(const ModelT& model)
    {
      const auto [w, wp] = gather();
      ScalarT* g         = output_values_.getData();

      output_values_.setToZero();
      for (const auto output : Utilities::enum_values<typename ModelT::OutputsT>())
      {
        model.output(output, y_.getData(), yp_.getData(), w, wp, g + outputOffset(output));
      }
      return 0;
    }

    /**
     * @brief Copy the external values and derivatives from the system vectors.
     *
     * The internal values and derivatives are read in place, since a bound
     * component views its block of the system vectors.
     *
     * @return The external values and their derivatives, those of the
     *         buses and then those of the inputs.
     *
     * @pre The system has bound this component and resolved its indices.
     */
    template <typename scalar_type, typename index_type>
    std::pair<const scalar_type*, const scalar_type*> Component<scalar_type, index_type>::gather()
    {
      const IdxT* external = variable_indices_.data() + size_;
      ScalarT*    w        = local_y_.getData();
      ScalarT*    wp       = local_yp_.getData();
      for (IdxT value = 0; value < local_y_.getSize(); ++value)
      {
        w[value]  = system_y_[external[value]];
        wp[value] = system_yp_[external[value]];
      }
      return {w, wp};
    }

    /**
     * @brief Add the local residual to the system residual.
     *
     * The residual of an output that is not connected is not added. Devices
     * at one bus add to the same residuals, so a parallel scatter must
     * synchronize.
     *
     * @param[in] f Residual of each local variable.
     */
    template <typename scalar_type, typename index_type>
    void Component<scalar_type, index_type>::scatter(const ScalarT* f)
    {
      for (IdxT row = 0; row < residual_indices_.size(); ++row)
      {
        if (residual_indices_[row] != INVALID_INDEX<IdxT>)
        {
          system_f_[residual_indices_[row]] += f[row];
        }
      }
    }

    /**
     * @brief Resolve the system index of each external value and residual.
     *
     * A connection to an external variable of another component resolves
     * through that component's indices.
     *
     * @pre The system has bound every component, and `setIndices` has run on
     *      each component whose external variable a bus, an input or an
     *      output is connected to.
     * @post `variable_indices_` has the system variable of every local
     *       value, and `residual_indices_` the system residual of every local
     *       residual, with no index for an output that is not connected.
     */
    template <typename scalar_type, typename index_type>
    void Component<scalar_type, index_type>::setIndices()
    {
      IdxT value    = size_;
      IdxT residual = size_;
      for (const Connection& bus : buses_)
      {
        for (const IdxT local : bus.indices)
        {
          variable_indices_[value]    = bus.component->variable_indices_[local];
          residual_indices_[residual] = bus.component->residual_indices_[local];
          ++value;
          ++residual;
        }
      }
      for (const Connection& input : inputs_)
      {
        for (const IdxT local : input.indices)
        {
          variable_indices_[value] = input.component->variable_indices_[local];
          ++value;
        }
      }
      for (const Connection& output : outputs_)
      {
        for (const IdxT local : output.indices)
        {
          if (output.component != nullptr)
          {
            residual_indices_[residual] = output.component->residual_indices_[local];
          }
          ++residual;
        }
      }
    }
  } // namespace EMT
} // namespace GridKit
