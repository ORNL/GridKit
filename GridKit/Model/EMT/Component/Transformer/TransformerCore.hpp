/**
 * @file TransformerCore.hpp
 * @brief Equations of one EMT transformer core.
 */

#pragma once

#include <array>
#include <cstddef>

#include <GridKit/Model/EMT/Saturation.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// An absent third winding and grounded ends have zero inputs and no global rows.
    template <typename RealT>
    struct TransformerCore
    {
      enum InternalVariablesT : size_t
      {
        I12,
        PSI1,
        PSI2,
        IW1,
        IW2,
        I13,
        PSI3,
        IW3
      };

      enum ExternalVariablesT : size_t
      {
        V1P,
        V1M,
        V2P,
        V2M,
        V3P,
        V3M
      };

      enum CouplingTermsT : size_t
      {
        I1P,
        I1M,
        I2P,
        I2M,
        I3P,
        I3M
      };

      static constexpr size_t                INTERNAL = 8;
      static constexpr size_t                ENDS     = 6;
      static constexpr size_t                INPUTS   = 2 * INTERNAL + ENDS;
      static constexpr std::array<size_t, 3> FLUX{PSI1, PSI2, PSI3};
      static constexpr std::array<size_t, 3> CURRENT{IW1, IW2, IW3};

      struct Winding
      {
        RealT Vpk{ONE<RealT>};
        RealT Ipk{};
        RealT turns{ONE<RealT>};
        RealT R{};
        RealT beta{};
        RealT G{};
      };

      std::array<Winding, 3> windings;
      RealT                  omega_b{};
      RealT                  L12{};
      RealT                  L13{};
      RealT                  L1{};
      RealT                  inv_Lm{};
      SaturationCurve<RealT> curve;

      template <typename T>
      [[gnu::always_inline]] void evaluateInternalResidual(const T* y, const T* yp, const T* w, T* f) const
      {
        const T series[] = {y[I12] + y[I13], -y[I12], -y[I13]};
        T       e[3];
#pragma clang loop unroll(full)
        for (size_t k = 0; k < 3; ++k)
        {
          const auto& at = windings[k];
          const T     u  = (w[2 * k] - w[2 * k + 1]) / at.Vpk;
          e[k]           = at.turns * (u - at.R * y[CURRENT[k]]);
          const T m      = at.beta * inv_Lm * curve.value(y[FLUX[k]]);
          f[FLUX[k]]     = -yp[FLUX[k]] / omega_b + e[k];
          f[CURRENT[k]]  = -y[CURRENT[k]] + at.turns * (series[k] + m + at.G * e[k]);
        }
        f[I12] = -L12 * yp[I12] - L1 * yp[I13] + e[0] - e[1];
        f[I13] = -L1 * yp[I12] - L13 * yp[I13] + e[0] - e[2];
      }

      template <typename T>
      [[gnu::always_inline]] void evaluateCouplingResidual(const T* y, const T*, const T*, T* h) const
      {
#pragma clang loop unroll(full)
        for (size_t k = 0; k < 3; ++k)
        {
          const T i    = windings[k].Ipk * y[CURRENT[k]];
          h[2 * k]     = -i;
          h[2 * k + 1] = i;
        }
      }
    };
  } // namespace EMT
} // namespace GridKit
