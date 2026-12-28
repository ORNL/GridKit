/**
 * @file DelayTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Tests of the EMT transport delay.
 */

#pragma once

#include <array>
#include <cmath>
#include <limits>
#include <vector>

#include <GridKit/Model/EMT/Operators/Shift/Delay/Delay.hpp>

#include "TestHelpers.hpp"

namespace GridKit
{
  namespace Testing
  {
    class DelayTests
    {
      using DelayT = EMT::Delay<double, size_t>;

    public:
      /// Before the delay has passed, the output is that of a sinusoid without a beginning.
      TestOutcome initialInput()
      {
        TestStatus success = true;

        DelayT     delay(0.25, 2);
        const auto y  = delay.initialize({.omega = 2.0, .values = {{3.0, 4.0}, {1.0, -2.0}}});
        success      *= matches("first output", y.values[0], {3.0 * std::cos(0.5) + 4.0 * std::sin(0.5), 4.0 * std::cos(0.5) - 3.0 * std::sin(0.5)});
        success      *= matches("second output", y.values[1], {std::cos(0.5) - 2.0 * std::sin(0.5), -2.0 * std::cos(0.5) - std::sin(0.5)});

        std::vector<double> known(2);
        success *= delay.read(0.0, known) == 0.0;
        success *= matches("output", known, {y.values[0][0], y.values[1][0]});
        success *= delay.read(0.125, known) == 0.0;
        success *= matches("output", known, {3.0 * std::cos(0.25) + 4.0 * std::sin(0.25), std::cos(0.25) - 2.0 * std::sin(0.25)});

        // The input at the initial time arrives after the delay.
        success *= delay.read(0.25, known) == 0.0;
        success *= matches("output", known, {3.0, 1.0});

        // A step spanning half a radian uses the linear weights.
        delay.accept(0.25, false, std::vector{2.0, 1.5});
        success *= delay.read(0.375, known) == 0.0;
        success *= matches("step", known, {2.5, 1.25});

        return success.report(__func__);
      }

      /// The output between the accepted steps, and in a step longer than the delay.
      TestOutcome steps()
      {
        TestStatus success = true;

        // Both stored and implicit reads reproduce the sinusoid at the initial frequency.
        DelayT ac(0.125, 1);
        ac.initialize({.omega = 1.0, .values = {{1.0, 0.0}}});
        accept(ac, 0.25, false, std::cos(0.25));
        success          *= matches("sinusoid", read(ac, 0.3125), {std::cos(0.1875), 0.0});
        const auto trial  = read(ac, 0.5);
        success          *= isEqual(trial[0] + trial[1] * std::cos(0.5), std::cos(0.375));
        accept(ac, 0.5, false, std::cos(0.5));
        success *= matches("accepted", read(ac, 0.5), {std::cos(0.375), 0.0});

        // With a constant initial input the weights reproduce a ramp.
        DelayT delay(1.0, 1);
        delay.initialize(constant({0.0}));
        for (const double t : {0.5, 1.0, 1.5, 2.0, 3.0, 4.0})
        {
          accept(delay, t, false, 16.0 * t);
          success *= matches("ramp", read(delay, t + 0.125), {16.0 * std::max(0.0, t - 0.875), 0.0});
        }

        success *= !delay.implicit(5.0);
        success *= delay.implicit(8.0);
        success *= matches("trial", read(delay, 8.0), {16.0, 0.75});
        accept(delay, 8.0, false, 80.0);
        success *= !delay.implicit(8.0);
        success *= matches("step", read(delay, 8.0), {76.0, 0.0});
        success *= matches("later step", read(delay, 8.5), {78.0, 0.0});

        // The steps before those that a later one can read are gone.
        success *= matches("oldest step", read(delay, 5.0), {64.0, 0.0});
        success *= throws([&delay]
                          { read(delay, 4.5); });

        return success.report(__func__);
      }

      /// A jump of the input arrives after the delay.
      TestOutcome jumps()
      {
        TestStatus success = true;

        DelayT delay(0.25, 1);
        delay.initialize(constant({1.0}));
        accept(delay, 0.0, true, 4.0);
        success *= isEqual(delay.nextArrival(), 0.25);
        success *= matches("before", read(delay, 0.25), {1.0, 0.0});
        success *= matches("trial", read(delay, 0.5), {2.0, 0.5});

        success *= delay.applyArrival(0.25);
        success *= std::isinf(delay.nextArrival());
        success *= matches("after", read(delay, 0.25), {4.0, 0.0});

        // Interpolate from the value after the jump on both long and short steps.
        accept(delay, 0.5, false, 6.0);
        success *= matches("line", read(delay, 0.5), {5.0, 0.0});
        accept(delay, 0.5, true, 8.0);
        accept(delay, 0.75, false, 10.0);
        success *= matches("after restart", read(delay, 0.875), {9.0, 0.0});

        // A restart without a jump has no arrival.
        delay.applyArrival(0.75);
        accept(delay, 0.75, true, 10.0);
        success *= std::isinf(delay.nextArrival());

        // A change exactly at the absolute tolerance is ignored.
        delay.setTolerance(0.0, 0.5);
        accept(delay, 0.75, true, 10.5);
        success *= std::isinf(delay.nextArrival());
        accept(delay, 0.75, true, 11.125);
        success *= isEqual(delay.nextArrival(), 1.0);

        // The sum of 0.1 and 0.2 is above 0.3.
        DelayT rounded(0.1, 1);
        rounded.initialize(constant({1.0}));
        accept(rounded, 0.2, false, 1.0);
        accept(rounded, 0.2, true, 4.0);
        accept(rounded, 0.3, false, 4.0);
        success *= matches("before", read(rounded, 0.3), {1.0, 0.0});
        success *= rounded.applyArrival(0.3);
        success *= matches("after", read(rounded, 0.3), {4.0, 0.0});

        return success.report(__func__);
      }

      /// An input that turns within the delay arrives as a stop, unless a step has reached its flank before.
      TestOutcome turns()
      {
        TestStatus success = true;

        // A peak, a valley and a flat top
        for (const std::array<double, 5>& values : {std::array{1.0, 2.0, 1.0, 0.0, -1.0}, std::array{-1.0, -2.0, -1.0, 0.0, 1.0}, std::array{1.0, 2.0, 2.0, 3.0, 4.0}})
        {
          DelayT delay  = makePulse(1.0, {values[0], values[1], values[2]});
          success      *= isEqual(delay.nextArrival(), 1.25);
          accept(delay, 0.875, false, values[3]);
          success *= isEqual(delay.nextArrival(), 1.25);

          DelayT stopped  = delay;
          success        *= !stopped.applyArrival(1.25);
          success        *= std::isinf(stopped.nextArrival());

          accept(delay, 1.0, false, values[4]);
          success *= std::isinf(delay.nextArrival());
        }

        // The step that has reached one turn can still pass over the next one.
        DelayT delay = makePulse(1.0, {1.0, 2.0, 1.0});
        accept(delay, 0.5, false, 2.0);
        accept(delay, 1.0, false, 3.0);
        success *= isEqual(delay.nextArrival(), 1.375);

        // A ramp, a pause, and turns within the absolute and relative tolerances.
        for (const std::array<double, 3>& values : {std::array{1.0, 2.0, 3.0}, std::array{1.0, 1.0, 2.0}, std::array{0.0, 0.25, 0.0}, std::array{100.0, 101.25, 100.0}})
        {
          success *= std::isinf(makePulse(1.0, values).nextArrival());
        }
        // Either flank can make a pulse significant.
        success *= isEqual(makePulse(1.0, {0.0, 0.26, 0.25}).nextArrival(), 1.25);
        success *= isEqual(makePulse(1.0, {0.25, 0.26, 0.0}).nextArrival(), 1.25);
        success *= std::isinf(makePulse(0.375, {1.0, 2.0, 1.0}).nextArrival());

        return success.report(__func__);
      }

      /// The steps follow each other.
      TestOutcome order()
      {
        TestStatus success = true;

        DelayT delay(0.25, 1);
        delay.initialize(constant({0.0}));
        accept(delay, 0.5, false, 1.0);
        for (const auto& [t, restart] : std::vector<std::pair<double, bool>>{{0.375, false}, {0.5, false}, {0.375, true}, {0.625, true}})
        {
          success *= throws([&, t = t, restart = restart]
                            { accept(delay, t, restart, 1.0); });
        }

        return success.report(__func__);
      }

    private:
      static void accept(DelayT& delay, double t, bool restart, double value)
      {
        delay.accept(t, restart, std::vector{value});
      }

      /// Known part of the output at `t`, and the weight of the input at `t`
      static std::vector<double> read(const DelayT& delay, double t)
      {
        std::vector<double> known(1);
        const double        weight = delay.read(t, known);
        return {known[0], weight};
      }

      /// Delay whose input is zero at first and has the given values from 0.125 on, at steps of 0.125
      static DelayT makePulse(double tau, const std::array<double, 3>& values)
      {
        DelayT delay(tau, 1);
        delay.setTolerance(0.01, 0.25);
        delay.initialize(constant({0.0}));
        accept(delay, 0.125, false, values[0]);
        accept(delay, 0.25, false, values[1]);
        accept(delay, 0.375, false, values[2]);
        return delay;
      }
    };
  } // namespace Testing
} // namespace GridKit
