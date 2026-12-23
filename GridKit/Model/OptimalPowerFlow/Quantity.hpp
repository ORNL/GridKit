/**
 * @file Quantity.hpp
 * @brief Quantities that a `Target` or a `Limit` evaluates from the variables at its ports.
 *
 * A quantity gives its variables, the number at each port, and `evaluate`.
 */

#pragma once

#include <array>
#include <cmath>
#include <cstddef>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    /// Variable of a `VariableValue`
    enum class SingleVariable : size_t
    {
      X, ///< \f$x\f$
    };

    /// Variables of a bus voltage
    enum class VoltageVariables : size_t
    {
      VR, ///< \f$V_\mathrm{r}\f$ Real voltage [p.u.]
      VI, ///< \f$V_\mathrm{i}\f$ Imaginary voltage [p.u.]
    };

    /// Variables of a terminal, the voltage of its bus and the current into the bus
    enum class TerminalVariables : size_t
    {
      VR, ///< \f$V_\mathrm{r}\f$ Real voltage [p.u.]
      VI, ///< \f$V_\mathrm{i}\f$ Imaginary voltage [p.u.]
      IR, ///< \f$I_\mathrm{r}\f$ Real current [p.u.]
      II, ///< \f$I_\mathrm{i}\f$ Imaginary current [p.u.]
    };

    /// Value of one variable
    struct VariableValue
    {
      using VariablesT = SingleVariable;

      static constexpr std::array<size_t, 1> NUM_PORT_VARIABLES{1};

      template <typename ScalarT>
      [[gnu::always_inline]] static ScalarT evaluate(const ScalarT* x)
      {
        return x[static_cast<size_t>(VariablesT::X)];
      }
    };

    /// Voltage magnitude of a bus [p.u.]
    struct VoltageMagnitude
    {
      using VariablesT = VoltageVariables;

      static constexpr std::array<size_t, 1> NUM_PORT_VARIABLES{2};

      template <typename ScalarT>
      [[gnu::always_inline]] static ScalarT evaluate(const ScalarT* x)
      {
        const auto VR = static_cast<size_t>(VariablesT::VR);
        const auto VI = static_cast<size_t>(VariablesT::VI);

        return std::sqrt(x[VR] * x[VR] + x[VI] * x[VI]);
      }
    };

    /// Active power of a terminal into its bus [p.u.]
    struct ActivePower
    {
      using VariablesT = TerminalVariables;

      static constexpr std::array<size_t, 2> NUM_PORT_VARIABLES{2, 2};

      template <typename ScalarT>
      [[gnu::always_inline]] static ScalarT evaluate(const ScalarT* x)
      {
        const auto VR = static_cast<size_t>(VariablesT::VR);
        const auto VI = static_cast<size_t>(VariablesT::VI);
        const auto IR = static_cast<size_t>(VariablesT::IR);
        const auto II = static_cast<size_t>(VariablesT::II);

        return x[VR] * x[IR] + x[VI] * x[II];
      }
    };

    /// Reactive power of a terminal into its bus [p.u.]
    struct ReactivePower
    {
      using VariablesT = TerminalVariables;

      static constexpr std::array<size_t, 2> NUM_PORT_VARIABLES{2, 2};

      template <typename ScalarT>
      [[gnu::always_inline]] static ScalarT evaluate(const ScalarT* x)
      {
        const auto VR = static_cast<size_t>(VariablesT::VR);
        const auto VI = static_cast<size_t>(VariablesT::VI);
        const auto IR = static_cast<size_t>(VariablesT::IR);
        const auto II = static_cast<size_t>(VariablesT::II);

        return x[VI] * x[IR] - x[VR] * x[II];
      }
    };
  } // namespace OptimalPowerFlow
} // namespace GridKit
