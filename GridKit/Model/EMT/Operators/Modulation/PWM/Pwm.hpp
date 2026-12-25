/**
 * @file Pwm.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of EMT pulse-width modulation.
 */

#pragma once

#include <array>
#include <cstddef>

#include <GridKit/Constants.hpp>
#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/EMT/Operators/Modulation/PWM/PwmData.hpp>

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
     * The operator has no variables. The converter that owns it evaluates the
     * switching functions in its own kernels, with the series as a template
     * argument, since Enzyme does not differentiate a choice among the series.
     */
    template <typename real_type, typename index_type, size_t LEGS>
    class Pwm
    {
      using RealT = real_type;
      using IdxT  = index_type;

      static_assert(LEGS == 1 || LEGS == 3);

    public:
      using ModelDataT = PwmData<RealT, IdxT>;

      explicit Pwm(const ModelDataT& data);

      Model::ConfigurationChecks verify() const;

      template <PwmSeries series, typename T>
      [[gnu::always_inline]] void switching(const T* m, RealT t, T* s) const;

      template <typename T>
      void switching(const T* m, RealT t, T* s) const;

      template <typename ModelT, typename EvaluateT>
      int evaluate(const ModelT& model, EvaluateT evaluate) const;

    private:
      /// Kernels of `ModelT` with the series as a constant
      template <typename ModelT, PwmSeries series>
      struct Kernels final
      {
        using InternalVariablesT = typename ModelT::InternalVariablesT;
        using BusesT             = typename ModelT::BusesT;
        using SignalInputsT      = typename ModelT::SignalInputsT;

        static constexpr auto NUM_INTERNAL_VARIABLES = ModelT::NUM_INTERNAL_VARIABLES;
        static constexpr auto NUM_BUS_VARIABLES      = ModelT::NUM_BUS_VARIABLES;
        static constexpr auto NUM_INPUT_VARIABLES    = ModelT::NUM_INPUT_VARIABLES;

        template <typename T>
        [[gnu::always_inline]] void internalResidual(const T* y, const T* yp, const T* w, const T* wp, T* f) const
        {
          model.template internalResidual<series>(y, yp, w, wp, f);
        }

        template <typename T>
        [[gnu::always_inline]] void externalResidual(const T* y, const T* yp, const T* w, const T* wp, T* f) const
        {
          model.externalResidual(y, yp, w, wp, f);
        }

        const ModelT& model;
      };

      template <typename T>
      [[gnu::always_inline]] T harmonicSum(T angle) const;

      static constexpr int RADIUS{10};    ///< Carrier periods summed on each side of the current one
      static constexpr int HARMONICS{10}; ///< Carrier harmonics summed

      RealT fc_{ZERO<RealT>};        ///< Carrier frequency [Hz]
      RealT alignment_{ZERO<RealT>}; ///< Position of the pulse in the carrier period
      bool  injection_{false};       ///< Whether three legs add a zero-sequence signal
      RealT k0_{ZERO<RealT>};        ///< Share of the zero state given to the upper switches
      RealT mu_{ZERO<RealT>};        ///< Smoothing scale of the switching edges [1/s]

      RealT                        c_{ZERO<RealT>}; ///< Smoothing scale times the carrier period
      PwmSeries                    series_{PwmSeries::duty};
      std::array<RealT, HARMONICS> gain_{}; ///< Amplitude of each carrier harmonic
    };
  } // namespace EMT
} // namespace GridKit
