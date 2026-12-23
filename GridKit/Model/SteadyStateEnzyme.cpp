/**
 * @file SteadyStateEnzyme.cpp
 * @brief Differentiate the internal PhasorDynamics residuals as OPF constraints.
 */

#include <type_traits>
#include <utility>

#include <GridKit/Model/OptimalPowerFlow/ComponentEnzyme.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/Tgov1/Tgov1Impl.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GenClassical/GenClassicalImpl.hpp>
#include <GridKit/Model/SteadyState.hpp>

namespace GridKit
{
  // Enzyme needs the inline residuals. The device libraries supply the models.
  extern template class PhasorDynamics::GenClassical<double, size_t>;
  extern template class PhasorDynamics::Governor::Tgov1<double, size_t>;

  namespace Model
  {
    template <typename Device>
    SteadyState<Device>::SteadyState(std::string id, const ModelDataT& data, double freq_base, double va_base)
      : ComponentT(std::type_identity<SteadyState>{}, std::move(id)),
        device_(data)
    {
      device_.setSystemBase(freq_base, va_base);
    }

    template <typename Device>
    ConfigurationChecks SteadyState<Device>::verify() const
    {
      return device_.verifyParameters();
    }

    template <typename Device>
    int SteadyState<Device>::initialize()
    {
      if constexpr (requires { device_.setBounds(x_lower_.getData(), x_upper_.getData()); })
      {
        device_.setBounds(x_lower_.getData(), x_upper_.getData());
      }
      return 0;
    }

    template <typename Device>
    [[gnu::always_inline]] void SteadyState<Device>::internalConstraints(
        const double* y, const double* w, double* h) const
    {
      const std::array<double, Utilities::enum_size<InternalVariablesT>()> yp{};

      const double* wb = buses ? w : nullptr;
      const double* ws = signals ? w + 2 * buses : nullptr;
      device_.evaluateInternalResidual(y, yp.data(), wb, ws, h);
    }

    template <typename Device>
    int SteadyState<Device>::evaluateJacobian()
    {
      return ComponentT::evaluateJacobian(*this);
    }

    template <typename Device>
    int SteadyState<Device>::evaluateHessian(double sigma)
    {
      return ComponentT::evaluateHessian(*this, sigma);
    }

    template class SteadyState<PhasorDynamics::GenClassical<double, size_t>>;
    template class SteadyState<PhasorDynamics::Governor::Tgov1<double, size_t>>;
  } // namespace Model
} // namespace GridKit
