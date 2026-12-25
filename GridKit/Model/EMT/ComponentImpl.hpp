/**
 * @file ComponentImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the EMT component base class.
 *
 * Local values of a component, in order:
 * - internal variables, `size_` entries, variable `v` starting at `offset(v)`
 * - external values: the voltage of each bus, then each signal input
 *
 * Local residuals of a component, in order:
 * - those of the internal variables
 * - external residuals: the current balance of each bus
 *
 * `variable_indices_` maps each local value to its system variable, with no
 * index for a system input, and `residual_indices_` each local residual to its
 * system residual.
 *
 * Kernels of a model take `(y, yp, w, wp, f)`:
 * - `y`, `yp`: internal values and derivatives, indexed by `offset(v)`
 * - `w`: external values, indexed by `busOffset(p) + k` or `inputOffset(i) + k`
 * - `wp`: derivatives of the bus voltages, indexed by `busOffset(p) + k`. A
 *   signal input has no derivative.
 * - `f`: the block the kernel writes. `internalResidual` writes the internal
 *   residuals. `externalResidual`, of a model with buses, writes what the
 *   model adds at its buses, indexed by `busOffset(p) + k`.
 *
 * A parameter-sized model stores its offsets after `setLayout`. A
 * fixed-layout model declares its sizes as constants, and its kernels use
 * compile-time offsets.
 *
 * A model forwards `allocate`, and `evaluateResidual` and `evaluateJacobian`
 * if it is not linear, to this class from the file that instantiates it. A
 * linear model forwards neither, since this class evaluates both from the
 * partials that `allocate` stores. A model that is linear but for a term in
 * time or a signal input forwards `evaluateResidual` only.
 *
 * A fixed-layout model forwards `evaluateResidual` and `evaluateJacobian`,
 * whose entries come from Enzyme.
 *
 * The scalar type `T` of a kernel is `ScalarT` for the residual and for
 * Enzyme, and a dependency-tracking variable for the partials.
 *
 * A component adds to the system residual, so the system zeroes the residual
 * before evaluating its components.
 */

#pragma once

#include <cassert>
#include <concepts>
#include <new>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <utility>

#include <GridKit/Model/EMT/Bus/Bus.hpp>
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
     * @brief Construct a component with the constant layout of `ModelT`.
     *
     * The derivative entries are allocated for a dense local Jacobian.
     *
     * @tparam ModelT Final model with constant `NUM_INTERNAL_VARIABLES`,
     *         `NUM_BUS_VARIABLES` and `NUM_INPUT_VARIABLES`.
     *
     * @throws std::bad_alloc if the derivative entries cannot be allocated.
     */
    template <typename scalar_type, typename index_type>
    template <FixedLayout ModelT>
    Component<scalar_type, index_type>::Component(std::type_identity<ModelT>)
      : Component()
    {
      setLayout({ModelT::NUM_INTERNAL_VARIABLES.begin(), ModelT::NUM_INTERNAL_VARIABLES.end()},
                {ModelT::NUM_BUS_VARIABLES.begin(), ModelT::NUM_BUS_VARIABLES.end()},
                {ModelT::NUM_INPUT_VARIABLES.begin(), ModelT::NUM_INPUT_VARIABLES.end()});

      if (jacobian_entries_.resize(residualSize<ModelT>() * valueSize<ModelT>()) != 0)
      {
        Log::error() << "EMT::Component: failed to allocate the derivative entries\n";
        throw std::bad_alloc{};
      }
    }

    /**
     * @brief Connect `bus` to bus port `port`.
     *
     * @param[in] port Bus port of the model, in enumeration order.
     * @param[in] bus Bus whose voltage the model reads and whose current
     *                balance it adds to.
     * @return 0 on success, 1 if the port is unknown, the number of phases
     *         differs or the component is bound.
     */
    template <typename scalar_type, typename index_type>
    int Component<scalar_type, index_type>::connect(IdxT port, const BusT& bus)
    {
      if (system_f_ != nullptr || port >= bus_ports_.size() || bus.size_ != bus_offsets_[port + 1] - bus_offsets_[port])
      {
        return 1;
      }

      bus_ports_[port] = &bus;
      return 0;
    }

    /**
     * @brief Connect `signal` to signal input `input`.
     *
     * @param[in] input Signal input of the model, in enumeration order.
     * @param[in] signal Variable of another component, or system input.
     * @return 0 on success, 1 if the input is unknown, the size differs or
     *         the component is bound.
     */
    template <typename scalar_type, typename index_type>
    int Component<scalar_type, index_type>::connect(IdxT input, const SignalT& signal)
    {
      if (system_f_ != nullptr || input >= signal_inputs_.size() || signal.size() != input_offsets_[input + 1] - input_offsets_[input])
      {
        return 1;
      }

      signal_inputs_[input] = signal;
      return 0;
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
     * @pre `allocate` has stored the partials. The model has no signal input,
     *      since a system input has no partial.
     */
    template <typename scalar_type, typename index_type>
    int Component<scalar_type, index_type>::evaluateResidual()
    {
      assert(signal_inputs_.empty());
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
     * @brief Size the internal variables, the buses and the signal inputs.
     *
     * @param[in] variables Size of each internal variable, in enumeration order.
     * @param[in] buses Number of phases of each bus, in enumeration order.
     * @param[in] signal_inputs Number of entries of each signal input, in enumeration order.
     *
     * @throws std::logic_error if the layout is already set.
     * @throws std::bad_alloc if the local vectors cannot be allocated.
     *
     * @post No bus or signal input is connected.
     */
    template <typename scalar_type, typename index_type>
    void Component<scalar_type, index_type>::setLayout(const std::vector<IdxT>& variables,
                                                       const std::vector<IdxT>& buses,
                                                       const std::vector<IdxT>& signal_inputs)
    {
      // The parameters of a model fix its variables, so a layout is set once
      if (!variable_offsets_.empty())
      {
        throw std::logic_error("EMT::Component: the layout is already set");
      }

      // First entry of each block after `first`, then the end of the last
      const auto offsets = [](const std::vector<IdxT>& sizes, IdxT first)
      {
        std::vector<IdxT> result{first};
        for (const IdxT size : sizes)
        {
          result.push_back(result.back() + size);
        }
        return result;
      };
      variable_offsets_ = offsets(variables, 0);
      size_             = variable_offsets_.back();
      bus_offsets_      = offsets(buses, 0);
      buses_size_       = bus_offsets_.back();
      input_offsets_    = offsets(signal_inputs, buses_size_);

      const IdxT external_size = input_offsets_.back();

      bus_ports_.assign(buses.size(), nullptr);
      signal_inputs_.assign(signal_inputs.size(), std::nullopt);
      tag_.assign(size_, false);
      external_tag_.assign(buses_size_, false);
      variable_indices_.assign(size_ + external_size, INVALID_INDEX<IdxT>);
      residual_indices_.assign(size_ + buses_size_, INVALID_INDEX<IdxT>);
      if (local_y_.resize(external_size) != 0
          || local_yp_.resize(buses_size_) != 0
          || local_f_.resize(residual_indices_.size()) != 0)
      {
        Log::error() << "EMT::Component: failed to allocate the local variables\n";
        throw std::bad_alloc{};
      }
    }

    /**
     * @brief Bind this component to the system vectors and resolve its indices.
     *
     * @param[in] y System values.
     * @param[in] yp System derivatives.
     * @param[in] f System residuals.
     * @param[in] abs_tol System absolute tolerances.
     * @param[in] inputs System inputs.
     * @return 0 on success, 1 if a view cannot be set.
     *
     * @pre The system vectors are sized, and every bus and signal input is
     *      connected.
     */
    template <typename scalar_type, typename index_type>
    int Component<scalar_type, index_type>::bind(VectorT& y, VectorT& yp, VectorT& f, VectorT& abs_tol, VectorT& inputs)
    {
      if (y_.setData(y.getData() + offset_, size_) != 0
          || yp_.setData(yp.getData() + offset_, size_) != 0
          || f_.setData(f.getData() + offset_, size_) != 0
          || abs_tol_.setData(abs_tol.getData() + offset_, size_) != 0)
      {
        return 1;
      }

      system_y_      = {y.getData(), y.getSize()};
      system_yp_     = {yp.getData(), yp.getSize()};
      system_inputs_ = {inputs.getData(), inputs.getSize()};
      system_f_      = f.getData();
      setIndices();
      return 0;
    }

    /**
     * @brief Write the residuals of `model`: of its variables, then at its buses.
     *
     * A model provides `internalResidual`, and `externalResidual` if it has buses.
     *
     * @tparam ModelT Model providing the kernels.
     * @tparam T Scalar type of the kernels.
     * @param[in] model This component as its derived type.
     * @param[in] y Internal values.
     * @param[in] yp Internal derivatives.
     * @param[in] w External values.
     * @param[in] wp Derivatives of the bus voltages.
     * @param[out] f Local residuals: internal, then those at the buses.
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
    }

    /**
     * @brief Evaluate the kernels of `model` and add the result to the system residual.
     *
     * @tparam ModelT Model providing the kernels.
     * @param[in] model This component as its derived type.
     * @return 0.
     *
     * @pre The system has bound this component.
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
     * @brief Copy the external values and derivatives from the system vectors.
     *
     * The internal values and derivatives are read in place, since a bound
     * component views its block of the system vectors.
     *
     * @return The external values, those of the buses and then the signal
     *         inputs, and the derivatives of the bus voltages.
     *
     * @pre The system has bound this component.
     */
    template <typename scalar_type, typename index_type>
    std::pair<const scalar_type*, const scalar_type*> Component<scalar_type, index_type>::gather()
    {
      const IdxT* voltages = variable_indices_.data() + size_;
      ScalarT*    w        = local_y_.getData();
      ScalarT*    wp       = local_yp_.getData();
      for (IdxT value = 0; value < buses_size_; ++value)
      {
        w[value]  = system_y_[voltages[value]];
        wp[value] = system_yp_[voltages[value]];
      }

      ScalarT* input = w + buses_size_;
      for (const auto& signal : signal_inputs_)
      {
        for (IdxT entry = 0; entry < signal->size(); ++entry)
        {
          *input = signal->template read<ScalarT>(system_y_, system_inputs_, entry);
          ++input;
        }
      }
      return {w, wp};
    }

    /**
     * @brief Add the local residual to the system residual.
     *
     * Devices at one bus add to the same residuals, so a parallel scatter must
     * synchronize.
     *
     * @param[in] f Local residuals.
     */
    template <typename scalar_type, typename index_type>
    void Component<scalar_type, index_type>::scatter(const ScalarT* f)
    {
      for (IdxT row = 0; row < residual_indices_.size(); ++row)
      {
        system_f_[residual_indices_[row]] += f[row];
      }
    }

    /**
     * @brief Set the system index of each local value and residual.
     *
     * @pre The component belongs to a system, and every bus and signal input
     *      is connected.
     */
    template <typename scalar_type, typename index_type>
    void Component<scalar_type, index_type>::setIndices()
    {
      IdxT* variable = variable_indices_.data();
      IdxT* residual = residual_indices_.data();
      std::iota(variable, variable + size_, offset_);
      std::iota(residual, residual + size_, offset_);
      variable += size_;
      residual += size_;
      for (const BusT* bus : bus_ports_)
      {
        std::iota(variable, variable + bus->size_, bus->voltage().variableIndex());
        std::iota(residual, residual + bus->size_, bus->balance());
        variable += bus->size_;
        residual += bus->size_;
      }
      for (const auto& signal : signal_inputs_)
      {
        for (IdxT entry = 0; entry < signal->size(); ++entry)
        {
          *variable = signal->variableIndex(entry);
          ++variable;
        }
      }
    }
  } // namespace EMT
} // namespace GridKit
