/**
 * @file SteadyState.hpp
 * @brief Device and controller equations at rest in optimal power flow.
 */

#pragma once

#include <array>
#include <cstddef>
#include <string>

#include <GridKit/Model/OptimalPowerFlow/Component.hpp>

namespace GridKit
{
  namespace Model
  {
    /// One equality per internal variable of the device. Ports read the bus
    /// voltage pairs in Buses order, then the signals in SignalInputs order.
    template <typename Device>
    class SteadyState final : public OptimalPowerFlow::Component<double, size_t>
    {
      using ComponentT = OptimalPowerFlow::Component<double, size_t>;
      using ModelDataT = typename Device::ModelDataT;

      static constexpr size_t buses   = Utilities::enum_size<typename ModelDataT::Buses>();
      static constexpr size_t signals = Utilities::enum_size<typename ModelDataT::SignalInputs>();

    public:
      using InternalVariablesT   = typename Device::InternalVariablesT;
      using InternalConstraintsT = InternalVariablesT;
      using ExternalConstraintsT = Utilities::EmptyEnum;

      static constexpr auto NUM_PORT_VARIABLES = []
      {
        std::array<size_t, buses + signals> sizes{};
        for (size_t i = 0; i < sizes.size(); ++i)
        {
          sizes[i] = i < buses ? 2 : 1;
        }
        return sizes;
      }();

      static constexpr std::array<size_t, buses + signals> NUM_PORT_CONSTRAINTS{};

      SteadyState(std::string id, const ModelDataT& data, double freq_base, double va_base);

      ConfigurationChecks verify() const override;

      int initialize() override;
      int evaluateJacobian() override;
      int evaluateHessian(double sigma) override;

      void internalConstraints(const double* y, const double* w, double* h) const override;

    private:
      Device device_;
    };
  } // namespace Model
} // namespace GridKit
