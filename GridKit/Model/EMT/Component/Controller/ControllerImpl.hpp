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
     * Layout: the internal variables of the controller, each of size 1, and
     * its inputs. `verify` reports invalid data.
     */
    template <template <typename, typename> class ModelT, typename scalar_type, typename index_type>
    Controller<ModelT, scalar_type, index_type>::Controller(const ModelDataT& data)
      : ComponentT(std::type_identity<Controller>{}),
        model_(data)
    {
      model_.setDerivedParameters();
      if (!data.initial_values.empty())
      {
        setInitialValues(data);
      }
    }

    /// A controller exposes its inputs and the variables read by other models.
    template <template <typename, typename> class ModelT, typename scalar_type, typename index_type>
    void Controller<ModelT, scalar_type, index_type>::setInitialValues(const ModelDataT& data)
    {
      for (auto key : Utilities::enum_values<InitialValues>())
      {
        const auto name = Utilities::enum_name(key);
        if (const auto input = Utilities::enum_cast<InputsT>(name))
        {
          const auto index = static_cast<IdxT>(*input);
          const auto width = NUM_INPUT_VARIABLES[index];
          if (width == 1)
          {
            requireInitialScalar(data, key);
          }
          else
          {
            requireInitialValue(data, key, width);
          }
          input_keys_[index] = key;
        }
        else
        {
          const auto variable                     = Utilities::enumKey<InternalVariablesT>(std::string(name), "variable", CLASS_NAME);
          variables_[static_cast<IdxT>(variable)] = requireInitialScalar(data, key);
        }
      }
    }

    template <template <typename, typename> class ModelT, typename scalar_type, typename index_type>
    int Controller<ModelT, scalar_type, index_type>::initialize()
    {
      std::vector<RealT> w;
      for (auto key : input_keys_)
      {
        for (const auto& value : model_.initial_values.at(key).values)
        {
          w.push_back(value.real());
        }
      }
      auto* y = this->y_.getData();
      std::ranges::copy(variables_, y);
      return model_.initialize(y, w.data(), this->va_system_base_, this->freq_system_base_);
    }

    template <template <typename, typename> class ModelT, typename scalar_type, typename index_type>
    int Controller<ModelT, scalar_type, index_type>::initializeSignals(std::span<InitialState> state)
    {
      for (IdxT k = 0; k < this->size(); ++k)
      {
        auto& row = state[this->variable_indices_[k]];
        row.value = this->y_.getData()[k];
        row.scale = std::abs(row.value);
      }
      for (auto input : Utilities::enum_values<InputsT>())
      {
        const auto key = input_keys_[static_cast<IdxT>(input)];
        if (this->initializeInput(state, input, model_.initial_values.at(key)) != 0)
        {
          return 1;
        }
      }
      return 0;
    }

    template <template <typename, typename> class ModelT, typename scalar_type, typename index_type>
    int Controller<ModelT, scalar_type, index_type>::checkInitialState(std::span<InitialState> state)
    {
      for (auto input : Utilities::enum_values<InputsT>())
      {
        const auto key = input_keys_[static_cast<IdxT>(input)];
        if (this->checkInput(state, input, model_.initial_values.at(key)) != 0)
        {
          return 1;
        }
      }
      return 0;
    }

    /**
     * @brief Check the parameters of the controller and its ratings.
     *
     * @return The failed checks.
     */
    template <template <typename, typename> class ModelT, typename scalar_type, typename index_type>
    Model::ConfigurationChecks Controller<ModelT, scalar_type, index_type>::verify() const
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
    template <template <typename, typename> class ModelT, typename scalar_type, typename index_type>
    int Controller<ModelT, scalar_type, index_type>::tagDifferentiable()
    {
      model_.tagDifferentiable(this->tag_);
      return 0;
    }

    /**
     * @brief Write the residuals of the controller from its EMT inputs.
     *
     * The indices are constants, since Enzyme needs the layout at compile time.
     */
    template <template <typename, typename> class ModelT, typename scalar_type, typename index_type>
    template <typename T>
    [[gnu::always_inline]] void
    Controller<ModelT, scalar_type, index_type>::internalResidual(const T* y, const T* yp, const T* w, const T*, T* f) const
    {
      model_.internalResidual(y, yp, w, this->va_system_base_, this->freq_system_base_, f);
    }
  } // namespace EMT
} // namespace GridKit
