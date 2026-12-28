/**
 * @file Pwm.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT pulse-width modulation.
 */

#pragma once

#include <array>
#include <cstddef>

#include <GridKit/Constants.hpp>
#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Evaluation of the switching functions, chosen by the smoothing scale times the carrier period
    enum class PwmSeries
    {
      pulses,    ///< Sum of the nearest pulses, for resolved edges
      harmonics, ///< Carrier harmonics about the duty ratios
      duty,      ///< Duty ratios, where the ripple is below round-off
    };

    /**
     * @brief Pulse-width modulation of one or three legs on one carrier.
     *
     * The operator has no variables. The converter that owns it reads its
     * parameters and evaluates the switching functions in its own kernels.
     * Enzyme needs the series as a constant, since a choice among them inside
     * a kernel loses derivatives.
     */
    template <typename real_type, typename index_type, size_t LEGS>
    class Pwm
    {
      using RealT = real_type;
      using IdxT  = index_type;

      static_assert(LEGS == 1 || LEGS == 3);

    public:
      template <Model::ParameterData data_type>
      explicit Pwm(const Model::ParameterReader<data_type>& reader);

      Model::ConfigurationChecks verify() const;

      template <typename value_type, PwmSeries series>
      [[gnu::always_inline]] inline void switching(const value_type* m, RealT t, value_type* s) const;

      template <typename value_type>
      [[gnu::always_inline]] inline void switching(const value_type* m, RealT t, value_type* s) const;

      template <typename model_type, typename evaluate_type>
      int evaluate(const model_type& model, evaluate_type evaluate) const;

    private:
      /// Kernels of `model_type` with the series as a constant
      template <typename model_type, PwmSeries series>
      struct Kernels final
      {
        using InternalVariablesT = typename model_type::InternalVariablesT;
        using ExternalVariablesT = typename model_type::ExternalVariablesT;
        using CouplingTermsT     = typename model_type::CouplingTermsT;

        template <typename value_type>
        [[gnu::always_inline]] inline int evaluateInternalResidual(const value_type* y, const value_type* yp, const value_type* w, value_type* f) const
        {
          return model.template evaluateInternalResidual<value_type, series>(y, yp, w, f);
        }

        template <typename value_type>
        [[gnu::always_inline]] inline int evaluateCouplingResidual(const value_type* y, const value_type* yp, const value_type* w, value_type* h) const
        {
          return model.evaluateCouplingResidual(y, yp, w, h);
        }

        const model_type& model;
      };

      template <typename value_type>
      [[gnu::always_inline]] inline value_type harmonicSum(value_type angle) const;

      static constexpr int RADIUS{10};    ///< Carrier periods summed on each side of the current one
      static constexpr int HARMONICS{10}; ///< Carrier harmonics summed

      RealT fc_{0.0};         ///< Carrier frequency [Hz]
      RealT alignment_{0.5};  ///< Position of the pulse in the carrier period
      bool  injection_{true}; ///< Whether three legs add a zero-sequence signal
      RealT k0_{0.5};         ///< Share of the zero state given to the upper switches
      RealT mu_{240.0};       ///< Smoothing scale of the switching edges [1/s]

      RealT                        injection_on_{0.0}; ///< One with a zero-sequence signal
      RealT                        c_{0.0};            ///< Smoothing scale times the carrier period
      PwmSeries                    series_{PwmSeries::duty};
      std::array<RealT, HARMONICS> gain_{}; ///< Amplitude of each carrier harmonic
    };
  } // namespace EMT
} // namespace GridKit
