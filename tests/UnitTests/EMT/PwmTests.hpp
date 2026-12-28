/**
 * @file PwmTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Tests of the EMT pulse-width modulation.
 */

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <utility>
#include <vector>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/EMT/Component/Converter/Bridge/BridgeData.hpp>
#include <GridKit/Model/EMT/Component/Converter/DcDc/DcDcData.hpp>
#include <GridKit/Model/EMT/Operators/Modulation/PWM/PwmImpl.hpp>

#include "TestHelpers.hpp"

namespace GridKit
{
  namespace Testing
  {
    class PwmTests
    {
      using BridgeDataT = EMT::BridgeData<double, size_t>;
      using DcDcDataT   = EMT::DcDcData<double, size_t>;
      using PwmSeries   = EMT::PwmSeries;

      template <size_t LEGS>
      using PwmT = EMT::Pwm<double, size_t, LEGS>;

    public:
      /// Each documented condition on the parameters is enforced.
      TestOutcome validation()
      {
        TestStatus success = true;

        const auto modulation = makeBridgeModulation();

        success *= makePwm(modulation).verify().passed();
        for (const auto& [parameter, value] : std::vector<std::pair<BridgeDataT::Parameters, double>>{{BridgeDataT::Parameters::fc, 0.0}, {BridgeDataT::Parameters::mu, 0.0}, {BridgeDataT::Parameters::alignment, -0.5}, {BridgeDataT::Parameters::alignment, 1.5}, {BridgeDataT::Parameters::k0, -0.5}, {BridgeDataT::Parameters::k0, 1.5}})
        {
          auto invalid                   = modulation;
          invalid.parameters[parameter]  = value;
          success                       *= !makePwm(invalid).verify().passed();
        }

        return success.report(__func__);
      }

      /// With resolved edges a pulse of the duty ratio starts at the aligned part of the zero state in every carrier period.
      TestOutcome pulses()
      {
        TestStatus success = true;

        // A carrier period of 0.5 s, with the pulse from 0.125 to 0.625 of it
        const auto   pwm = makePwm(2.0, 0.25, 960.0);
        const double m   = 0.0;
        for (const auto& [phase, expected] : std::vector<std::array<double, 2>>{{0.0, 0.0}, {0.125, 0.5}, {0.375, 1.0}, {0.625, 0.5}, {0.875, 0.0}, {12.375, 1.0}, {-1.125, 0.0}})
        {
          double s;
          pwm.switching(&m, 0.5 * phase, &s);
          success *= isEqual(s, expected);
        }

        // An edge is a hyperbolic tangent.
        double s;
        pwm.switching(&m, 0.5 * (0.125 + 1.0 / 64.0), &s);
        success *= isEqual(s, 0.5 * (1.0 + std::tanh(480.0 / 128.0)));

        return success.report(__func__);
      }

      /// The pulses and the carrier harmonics are the same function, and its mean over a carrier period is the duty ratio.
      TestOutcome series()
      {
        TestStatus success = true;

        // The smoothing scale times the carrier period selects the series.
        const double time = 0.3;
        const double m    = 0.5;
        for (const auto& [mu, series] : std::vector<std::pair<double, PwmSeries>>{{4.5, PwmSeries::pulses}, {4.0, PwmSeries::harmonics}, {1.0, PwmSeries::harmonics}, {0.4, PwmSeries::duty}})
        {
          const auto pwm = makePwm(1.0, 0.25, mu);
          double     s;
          double     expected;
          pwm.switching(&m, time, &s);
          switch (series)
          {
          case PwmSeries::pulses:
            pwm.template switching<double, PwmSeries::pulses>(&m, time, &expected);
            break;
          case PwmSeries::harmonics:
            pwm.template switching<double, PwmSeries::harmonics>(&m, time, &expected);
            break;
          case PwmSeries::duty:
          default:
            expected = 0.75;
            break;
          }
          success *= s == expected;
        }

        const auto pwm = makePwm(1.0, 0.25, 4.0);
        for (const double signal : {-0.5, 0.25, 0.75})
        {
          constexpr size_t SAMPLES = 64;

          double mean = 0.0;
          for (size_t sample = 0; sample < SAMPLES; ++sample)
          {
            const double t = static_cast<double>(sample) / static_cast<double>(SAMPLES);
            double       pulses;
            double       harmonics;
            pwm.template switching<double, PwmSeries::pulses>(&signal, t, &pulses);
            pwm.template switching<double, PwmSeries::harmonics>(&signal, t, &harmonics);
            success *= isEqual(pulses, harmonics, ROUNDING);
            mean    += pulses / static_cast<double>(SAMPLES);
          }
          success *= isEqual(mean, 0.5 * (1.0 + signal), ROUNDING);
        }

        return success.report(__func__);
      }

      /// The zero-sequence signal shares the zero state between the switches and keeps the differences of the legs.
      TestOutcome injection()
      {
        TestStatus success = true;

        const std::array<double, 3> m{0.25, -0.75, 0.0};
        for (const auto& [k0, expected] : std::vector<std::pair<double, std::vector<double>>>{{0.0, {0.5, 0.0, 0.375}},   // the lowest leg does not switch
                                                                                              {0.5, {0.75, 0.25, 0.625}}, // the zero state is shared equally
                                                                                              {1.0, {1.0, 0.5, 0.875}}})  // the highest leg does not switch
        {
          auto modulation                                    = makeBridgeModulation();
          modulation.parameters[BridgeDataT::Parameters::k0] = k0;
          std::array<double, 3> s;
          makePwm(modulation).switching(m.data(), 0.0, s.data());
          success *= matches("duty ratios", s, expected);

          modulation.parameters[BridgeDataT::Parameters::injection] = false;
          makePwm(modulation).switching(m.data(), 0.0, s.data());
          success *= matches("duty ratios without injection", s, {0.625, 0.125, 0.5});
        }

        return success.report(__func__);
      }

    private:
      /// Rounding of the sums, at most 2.9e-16
      static constexpr double ROUNDING = 1.0e-15;

      static PwmT<3> makePwm(const BridgeDataT& data)
      {
        return PwmT<3>(Model::ParameterReader(data, "Bridge"));
      }

      static PwmT<1> makePwm(double fc, double alignment, double mu)
      {
        DcDcDataT data;
        data.parameters = {{DcDcDataT::Parameters::fc, fc}, {DcDcDataT::Parameters::alignment, alignment}, {DcDcDataT::Parameters::mu, mu}};
        return PwmT<1>(Model::ParameterReader(data, "DcDc"));
      }

      /// Modulation whose carrier is faster than the smoothing, with the zero-sequence signal on by default
      static BridgeDataT makeBridgeModulation()
      {
        BridgeDataT data;
        data.parameters = {{BridgeDataT::Parameters::fc, 1000.0}, {BridgeDataT::Parameters::mu, 200.0}};
        return data;
      }
    };
  } // namespace Testing
} // namespace GridKit
