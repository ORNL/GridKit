/**
 * @file ControllerImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an EMT controller component.
 *
 * The kernel arguments are defined in `ComponentImpl.hpp`.
 */

#pragma once

#include <GridKit/Model/EMT/Component/Controller/Controller.hpp>
#include <GridKit/Model/EMT/ComponentImpl.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Construct a controller and its derived parameters.
     *
     * @param[in] data Parameters, and initial values if a state is given.
     *
     * @throws std::invalid_argument if an initial value is missing or of the
     *         wrong size.
     */
    template <template <typename, typename> class DataT, typename scalar_type, typename index_type>
    Controller<DataT, scalar_type, index_type>::Controller(const ModelDataT& data)
      : ComponentT(std::type_identity<Controller>{}),
        model_(data)
    {
      model_.setDerivedParameters();
      initializeMonitor();

      if (!data.initial_values.empty())
      {
        data.validateInitialValues(data.initial_values);
      }
    }

    /// Bind each monitor to its value
    template <template <typename, typename> class DataT, typename scalar_type, typename index_type>
    void Controller<DataT, scalar_type, index_type>::initializeMonitor()
    {
      for (const auto variable : Utilities::enum_values<InternalVariablesT>())
      {
        this->setMonitor(variable, variable);
      }
    }

    /// Initial value of a signal input or of a signal output, which has the name of the port
    template <template <typename, typename> class DataT, typename scalar_type, typename index_type>
    template <Utilities::SizedEnum PortT>
    const InitialValue<typename Controller<DataT, scalar_type, index_type>::RealT>&
    Controller<DataT, scalar_type, index_type>::initialValue(PortT port) const
    {
      return model_.initial_values.at(*Utilities::enum_cast<typename ModelDataT::InitialValues>(Utilities::enum_name(port)));
    }

    /// Set the variables at which the controller rests with its signal inputs and outputs.
    template <template <typename, typename> class DataT, typename scalar_type, typename index_type>
    int Controller<DataT, scalar_type, index_type>::initialize()
    {
      std::vector<RealT> w;
      const auto         append = [&w](const InitialValue<RealT>& initial)
      {
        for (const auto& value : initial.values)
        {
          w.push_back(value.real());
        }
      };
      for (const auto port : Utilities::enum_values<BusesT>())
      {
        append(this->connectedBus(port).initialVoltage());
      }
      for (const auto input : Utilities::enum_values<SignalInputsT>())
      {
        append(initialValue(input));
      }
      for (const auto output : Utilities::enum_values<SignalOutputsT>())
      {
        const auto& values = initialValue(output).values;
        const auto  y      = this->y(SIGNAL_OUTPUTS[static_cast<size_t>(output)]);
        for (size_t entry = 0; entry < y.size(); ++entry)
        {
          y[entry] = values[entry].real();
        }
      }

      if (model_.initialize(this->y_.getData(), w.data(), this->va_system_base_, this->freq_system_base_) != 0)
      {
        Log::error() << this->id() << ": initial values are inconsistent with the parameters\n";
        return 1;
      }
      return 0;
    }

    template <template <typename, typename> class DataT, typename scalar_type, typename index_type>
    int Controller<DataT, scalar_type, index_type>::checkInitialState(std::span<InitialState> state)
    {
      for (const auto variable : Utilities::enum_values<InternalVariablesT>())
      {
        const auto y     = this->y(variable);
        const IdxT first = this->residualIndex(variable);
        for (size_t entry = 0; entry < y.size(); ++entry)
        {
          state[first + entry].scale = std::abs(y[entry]);
        }
      }
      return 0;
    }

    /**
     * @brief Check the parameters of the controller and its ratings.
     *
     * @return The failed checks.
     */
    template <template <typename, typename> class DataT, typename scalar_type, typename index_type>
    Model::ConfigurationChecks Controller<DataT, scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks(CLASS_NAME);
      model_.verify(checks);
      return checks;
    }

    /**
     * @brief Tag the differential states of the controller.
     *
     * @return 0.
     */
    template <template <typename, typename> class DataT, typename scalar_type, typename index_type>
    int Controller<DataT, scalar_type, index_type>::tagDifferentiable()
    {
      model_.tagDifferentiable(this->tag_);
      return 0;
    }

    /**
     * @brief Set the tolerances to `rel_tol`, but for those that the
     *        controller sets for its variables that are not in per unit.
     *
     * @param[in] rel_tol Relative tolerance of the integrator.
     * @return 0 on success, or the status of the vector.
     */
    template <template <typename, typename> class DataT, typename scalar_type, typename index_type>
    int Controller<DataT, scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      const int status = ComponentT::setAbsoluteTolerance(rel_tol);
      if constexpr (requires { model_.setAbsoluteTolerance(rel_tol, this->abs_tol_.getData()); })
      {
        model_.setAbsoluteTolerance(rel_tol, this->abs_tol_.getData());
      }
      return status;
    }

    /**
     * @brief Write the residuals of the controller.
     *
     * The indices are constants, since Enzyme needs the layout at compile time.
     *
     * @tparam T Scalar type of the kernel.
     * @param[in] y,yp Internal values and derivatives, in enumeration order.
     * @param[in] w Bus voltages, then the signal inputs.
     * @param[in] wp Unused.
     * @param[out] f Internal residuals, at the indices of `y`.
     */
    template <template <typename, typename> class DataT, typename scalar_type, typename index_type>
    template <typename T>
    [[gnu::always_inline]] void
    Controller<DataT, scalar_type, index_type>::internalResidual(const T* y, const T* yp, const T* w, const T*, T* f) const
    {
      model_.internalResidual(y, yp, w, this->va_system_base_, this->freq_system_base_, f);
    }

    /// A controller adds no current to a bus.
    template <template <typename, typename> class DataT, typename scalar_type, typename index_type>
    template <typename T>
    [[gnu::always_inline]] void
    Controller<DataT, scalar_type, index_type>::externalResidual(const T*, const T*, const T*, const T*, T*) const
    {
    }
  } // namespace EMT
} // namespace GridKit
