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
