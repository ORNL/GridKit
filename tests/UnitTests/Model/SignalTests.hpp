#pragma once

#include <cstddef>
#include <stdexcept>
#include <string_view>

#include <GridKit/Constants.hpp>
#include <GridKit/Model/Signal/Signal.hpp>
#include <GridKit/Model/Signal/SignalSet.hpp>
#include <GridKit/Testing/Testing.hpp>

namespace GridKit
{
  namespace Testing
  {
    class SignalTests
    {
    private:
      using IdxT    = std::size_t;
      using SignalT = Model::Signal<IdxT>;

    public:
      TestOutcome scalarSignals()
      {
        TestStatus success = true;

        const double y[]   = {2.0, 3.0};
        const double u[]   = {4.0, 5.0};
        const auto   speed = SignalT::variable(1);
        const auto   pref  = SignalT::input(1);

        success *= (speed.size() == 1);
        success *= (speed.variableIndex() == 1);
        success *= (&speed.read<double>(y, u) == &y[1]);
        success *= (pref.size() == 1);
        success *= (pref.variableIndex() == INVALID_INDEX<IdxT>);
        success *= (&pref.read<double>(y, u) == &u[1]);

        return success.report(__func__);
      }

      TestOutcome vectorSignals()
      {
        TestStatus success = true;

        Model::SignalSet<IdxT> signals;
        signals.add(7, SignalT::variable(1, 3));
        const auto current = signals.get(7, 3);

        const double y[]  = {1.0, 2.0, 3.0, 4.0};
        const double yp[] = {5.0, 6.0, 7.0, 8.0};

        success *= (current.size() == 3);
        for (IdxT k = 0; k < 3; ++k)
        {
          success *= (current.variableIndex(k) == 1 + k);
          success *= (current.read<double>(y, {}, k) == y[1 + k]);
          success *= (current.read<double>(yp, {}, k) == yp[1 + k]);
        }

        return success.report(__func__);
      }

      TestOutcome multipleReaders()
      {
        TestStatus success = true;

        Model::SignalSet<IdxT> signals;
        signals.add(7, SignalT::input(0));
        const auto first  = signals.get(7);
        const auto second = signals.get(7);

        double u[] = {1.0};

        success *= (first.read<double>({}, u) == 1.0);

        u[0]     = 2.0;
        success *= (first.read<double>({}, u) == 2.0);
        success *= (second.read<double>({}, u) == 2.0);

        return success.report(__func__);
      }

      TestOutcome invalidRanges()
      {
        using SignedSignalT = Model::Signal<long int>;

        TestStatus     success = true;
        constexpr IdxT last    = INVALID_INDEX<IdxT> - 1;

        success *= (SignalT::variable(last).variableIndex() == last);
        success *= throws<std::invalid_argument>(SignalT::variable, last, 2u);
        success *= throws<std::invalid_argument>(SignalT::input, 0u, 0u);
        success *= throws<std::invalid_argument>(SignedSignalT::input, -1, 1);
        success *= throws<std::invalid_argument>(SignedSignalT::input, 0, -1);

        return success.report(__func__);
      }

      TestOutcome invalidConnections()
      {
        TestStatus success = true;

        Model::SignalSet<IdxT> signals;
        signals.add(7, SignalT::variable(0, 3));
        success *= throws<std::invalid_argument>(
            [&]()
            { signals.add(7, SignalT::input(0)); });
        success *= throws<std::invalid_argument>(
            [&]()
            { signals.get(8); });

        try
        {
          signals.get(7);
          success = false;
        }
        catch (const std::invalid_argument& error)
        {
          success *= (std::string_view(error.what())
                      == "Signal 7 has size 3, expected 1");
        }

        return success.report(__func__);
      }
    };
  } // namespace Testing
} // namespace GridKit
