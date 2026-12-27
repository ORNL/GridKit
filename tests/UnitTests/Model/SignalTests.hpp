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

        const SignalT speed(1);

        success *= (speed.size() == 1);
        success *= (speed.index() == 1);

        return success.report(__func__);
      }

      TestOutcome vectorSignals()
      {
        TestStatus success = true;

        Model::SignalSet<IdxT> signals;
        signals.add(7, SignalT(1, 3));
        const auto current = signals.get(7, 3);

        success *= (current.size() == 3);
        for (IdxT k = 0; k < 3; ++k)
        {
          success *= (current.index(k) == 1 + k);
        }

        return success.report(__func__);
      }

      TestOutcome multipleReaders()
      {
        TestStatus success = true;

        Model::SignalSet<IdxT> signals;
        signals.add(7, SignalT(0));
        const auto first  = signals.get(7);
        const auto second = signals.get(7);

        success *= (first.index() == 0);
        success *= (second.index() == first.index());

        return success.report(__func__);
      }

      TestOutcome invalidRanges()
      {
        using SignedSignalT = Model::Signal<long int>;

        TestStatus     success = true;
        constexpr IdxT last    = INVALID_INDEX<IdxT> - 1;

        success *= (SignalT(last).index() == last);
        success *= (SignalT(last - 1, 2).index(1) == last);
        success *= throws<std::invalid_argument>(
            []()
            { return SignalT(last, 2); });
        success *= throws<std::invalid_argument>(
            []()
            { return SignalT(0, 0); });
        success *= throws<std::invalid_argument>(
            []()
            { return SignedSignalT(-1, 1); });
        success *= throws<std::invalid_argument>(
            []()
            { return SignedSignalT(0, -1); });

        return success.report(__func__);
      }

      TestOutcome invalidConnections()
      {
        TestStatus success = true;

        Model::SignalSet<IdxT> signals;
        signals.add(7, SignalT(0, 3));
        success *= throws<std::invalid_argument>(
            [&]()
            { signals.add(7, SignalT(3)); });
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
