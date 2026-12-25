/**
 * @file GeneratorData.hpp
 * @brief Modeling data for optimal power flow generators.
 */

#pragma once

#include <cstddef>

#include <GridKit/Model/OptimalPowerFlow/ComponentData.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    /// Parameters for a generator
    enum class GeneratorParameters : size_t
    {
      Pmin,       ///< \f$P^{\min}\f$ Active power lower limit [p.u.]
      Pmax,       ///< \f$P^{\max}\f$ Active power upper limit [p.u.]
      Qmin,       ///< \f$Q^{\min}\f$ Reactive power lower limit [p.u.]
      Qmax,       ///< \f$Q^{\max}\f$ Reactive power upper limit [p.u.]
      c0,         ///< \f$c_0\f$ Constant cost coefficient [$/h]
      c1,         ///< \f$c_1\f$ Linear cost coefficient [$/h/p.u.]
      c2,         ///< \f$c_2\f$ Quadratic cost coefficient [$/h/p.u.^2]
      in_service, ///< \f$u\f$ Service status
    };

    /// Buses of a generator
    enum class GeneratorBuses : size_t
    {
      bus, ///< Port bus
    };

    /// Signal inputs of a generator
    enum class GeneratorSignalInputs : size_t
    {
    };

    /// Signal outputs of a generator
    enum class GeneratorSignalOutputs : size_t
    {
    };

    /// Data of a `Generator`
    template <typename real_type, typename index_type>
    using GeneratorData = ComponentData<real_type,
                                        index_type,
                                        GeneratorParameters,
                                        GeneratorBuses,
                                        GeneratorSignalInputs,
                                        GeneratorSignalOutputs>;
  } // namespace OptimalPowerFlow
} // namespace GridKit
