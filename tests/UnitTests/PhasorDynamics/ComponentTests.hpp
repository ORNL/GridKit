#pragma once

#include <iostream>
#include <map>
#include <vector>

#include <GridKit/AutomaticDifferentiation/DependencyTracking/Variable.hpp>
#include <GridKit/Definitions.hpp>
#include <GridKit/Testing/Testing.hpp>

#include "ComponentFixture.hpp"

namespace GridKit
{
  namespace Testing
  {
    /// The tests that every PhasorDynamics component must pass, given only its data.
    template <template <typename, typename> class model_type,
              template <typename, typename> class data_type>
    class ComponentTests
    {
    public:
      using DataT    = data_type<double, size_t>;
      using FixtureT = ComponentFixture<model_type, data_type, double>;
      using TrackedT = ComponentFixture<model_type, data_type, DependencyTracking::Variable>;

      explicit ComponentTests(const DataT& data)
        : data_(data)
      {
      }

      TestingResults all()
      {
        TestingResults result;
        result += initialization();
        result += openInputs();
        result += differentialVariables();
#ifdef GRIDKIT_ENABLE_ENZYME
        result += jacobian();
#endif
        return result;
      }

      /// The component starts at rest, and a second initialization changes nothing.
      TestOutcome initialization()
      {
        TestStatus success = true;

        FixtureT fixture(data_);
        success          *= fixture.startsAtRest();
        const auto first  = state(fixture);
        success          *= fixture.startsAtRest();
        success          *= state(fixture) == first;
        return success.report(__func__);
      }

      /// Each input may be left open: verify() rejects it, or the component still starts at rest.
      TestOutcome openInputs()
      {
        TestStatus success = true;

        for (auto input : Utilities::enum_values<typename DataT::SignalInputs>())
        {
          FixtureT fixture(data_, {input});
          if (fixture.model().verify().passed())
          {
            success *= fixture.startsAtRest();
          }
        }
        return success.report(__func__);
      }

      /// A variable is tagged differential exactly when the residual depends on its derivative.
      TestOutcome differentialVariables()
      {
        TestStatus success = true;

        FixtureT fixture(data_);
        TrackedT tracked(data_);
        if (fixture.initialize() != 0 || tracked.initialize() != 0)
        {
          success = false;
          return success.report(__func__);
        }
        success *= fixture.model().tagDifferentiable() == 0;

        const auto        dfdy  = reference(tracked, 0.0);
        const auto        total = reference(tracked, 1.0);
        std::vector<bool> differential(fixture.model().size(), false);
        for (size_t row = 0; row < total.size(); ++row)
        {
          for (const auto& [column, value] : total[row])
          {
            if (value != dfdy[row].at(column))
            {
              differential[column] = true;
            }
          }
        }
        success *= fixture.model().tag() == differential;
        return success.report(__func__);
      }

      /// Enzyme agrees with dependency tracking at rest and with each entry of the state moved in turn.
      TestOutcome jacobian()
      {
        TestStatus success = true;

        FixtureT fixture(data_);
        TrackedT tracked(data_);
        if (fixture.initialize() != 0 || tracked.initialize() != 0)
        {
          success = false;
          return success.report(__func__);
        }

        const auto rest  = state(fixture);
        success         *= jacobiansMatch(fixture, tracked, rest);
        for (size_t j = 0; j < rest.size(); ++j)
        {
          for (const double step : {-STEP, STEP})
          {
            auto moved  = rest;
            moved[j]   += step;
            success    *= jacobiansMatch(fixture, tracked, moved);
          }
        }
        return success.report(__func__);
      }

    private:
      /// Values of each row by column
      using JacobianRows = std::vector<std::map<size_t, double>>;

      /// Large enough to cross the limits of a per-unit model
      static constexpr double STEP  = 0.25;
      /// Not one, so that a derivative without its factor is seen
      static constexpr double ALPHA = 2.0;

      static std::vector<double> state(FixtureT& fixture)
      {
        return std::vector<double>(&fixture.y(0), &fixture.y(0) + fixture.size());
      }

      /// `df/dy + alpha df/dyp` from Enzyme, as the solver receives it
      static JacobianRows assembled(FixtureT& fixture, double alpha)
      {
        fixture.model().updateTime(0.0, alpha);
        fixture.evaluateResidual();
        fixture.model().evaluateJacobian();

        JacobianRows rows(fixture.size());
        auto*        coo = fixture.model().getCooJacobian();
        for (size_t k = 0; k < coo->getNnz(); ++k)
        {
          rows[coo->getRowData()[k]][coo->getColData()[k]] += coo->getValues()[k];
        }
        return rows;
      }

      /// `df/dy + alpha df/dyp` from dependency tracking
      static JacobianRows reference(TrackedT& tracked, double alpha)
      {
        for (size_t j = 0; j < tracked.size(); ++j)
        {
          tracked.y(j).setVariableNumber(2 * j);
          tracked.yp(j).setVariableNumber(2 * j + 1);
        }
        tracked.evaluateResidual();

        JacobianRows rows(tracked.size());
        for (size_t row = 0; row < tracked.size(); ++row)
        {
          for (const auto& [number, value] : tracked.f(row).getDependencies())
          {
            if (number % 2 == 0)
            {
              rows[row][number / 2] += value;
            }
            else
            {
              rows[row][number / 2] += alpha * value;
            }
          }
        }
        return rows;
      }

      static bool jacobiansMatch(FixtureT& fixture, TrackedT& tracked, const std::vector<double>& y)
      {
        for (size_t j = 0; j < y.size(); ++j)
        {
          fixture.y(j) = y[j];
          tracked.y(j) = y[j];
        }

        bool       match    = true;
        const auto actual   = assembled(fixture, ALPHA);
        const auto expected = reference(tracked, ALPHA);
        for (size_t row = 0; row < y.size(); ++row)
        {
          if (!isEqual(actual[row], expected[row], COMPONENT_TOLERANCE))
          {
            std::cout << "in Jacobian row " << row << '\n';
            match = false;
          }
        }
        return match;
      }

      DataT data_;
    };
  } // namespace Testing
} // namespace GridKit
