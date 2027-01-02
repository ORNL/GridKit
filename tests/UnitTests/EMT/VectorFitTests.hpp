/**
 * @file VectorFitTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Tests of the EMT VectorFit operator.
 */

#pragma once

#include <vector>

#include <GridKit/Model/EMT/Operators/Rational/VectorFit/VectorFitImpl.hpp>

#include "TestHelpers.hpp"

namespace GridKit
{
  namespace Testing
  {
    class VectorFitTests
    {
      using VectorFitT = EMT::VectorFit<double, size_t>;

    public:
      /// Each documented condition on the data is enforced.
      TestOutcome validation()
      {
        TestStatus success = true;

        success *= VectorFitT(makeData()).verify().passed();
        success *= !VectorFitT(VectorFitData{}).verify().passed();

        auto data  = makeData();
        data.E     = {{0.5, 0.5}}; // one column too many
        success   *= !VectorFitT(data).verify().passed();

        data                 = makeData();
        data.residues[0][0]  = {{1.0, 0.0}}; // three poles
        success             *= !VectorFitT(data).verify().passed();

        data                    = makeData();
        data.residues[0][0][0]  = {1.0, 1.0}; // complex at a real pole
        success                *= !VectorFitT(data).verify().passed();

        data                    = makeData();
        data.residues[0][0][2]  = {1.0, 0.5}; // not the conjugate
        success                *= !VectorFitT(data).verify().passed();

        data           = makeData();
        data.poles[2]  = {-1.0, 2.0}; // not the conjugate
        success       *= !VectorFitT(data).verify().passed();

        return success.report(__func__);
      }

      /// Every documented equation, evaluated by hand at one state.
      TestOutcome equations()
      {
        TestStatus success = true;

        const VectorFitT transfer(makeData());

        const std::vector<double> w{0.25, 0.5, 0.125};
        const std::vector<double> wp{0.5, 0.25, 1.0};
        const std::vector<double> u{-0.5};
        const std::vector<double> up{4.0};
        std::vector<double>       f(3);
        std::vector<double>       y{1.0}; // the output is added to it
        transfer.evaluate(w.data(), wp.data(), u.data(), up.data(), f.data(), y.data());

        success *= matches("f", f, {
                                       -1.25,  // -0.5 - 0.25 - 0.5
                                       -1.5,   // -0.25 - 0.5 - 2 * 0.125 - 0.5
                                       -0.125, // -1 + 2 * 0.5 - 0.125
                                   });
        success *= matches("y", y, {3.125}); // 1 + 2 * -0.5 + 0.5 * 4 + 0.25 + 2 * (0.5 - 0.5 * 0.125)

        // A factor scales the output and not the memory states.
        y = {1.0};
        VectorFitT(makeData(), 2.0).evaluate(w.data(), wp.data(), u.data(), up.data(), f.data(), y.data());
        success *= matches("f", f, {-1.25, -1.5, -0.125});
        success *= matches("y", y, {5.25});

        return success.report(__func__);
      }

      /// The memory states and the output are the response to a constant or a sinusoid.
      TestOutcome initialization()
      {
        TestStatus success = true;

        const VectorFitT transfer(makeData());
        InitialValue     states;
        InitialValue     y;

        success *= transfer.initialize(constant({1.0}), states, y) == 0;
        success *= states.matches(constant({1.0, 0.2, 0.4}));
        success *= y.matches(constant({3.0}));

        success *= transfer.initialize({.omega = 1.0, .values = {{1.0, 0.0}}}, states, y) == 0;
        success *= states.matches({.omega = 1.0, .values = {{0.5, -0.5}, {0.3, 0.1}, {0.4, -0.2}}});
        success *= y.matches({.omega = 1.0, .values = {{2.7, 0.4}}});

        // The state of a pole at zero is free at DC, so each one needs its integral.
        VectorFitData integrators;
        integrators.poles    = {{0.0, 0.0}, {0.0, 0.0}};
        integrators.residues = {{{{4.0, 0.0}, {2.0, 0.0}}}};
        const VectorFitT integrator(integrators);
        success *= integrator.initialize(constant({0.0}), states, y, constant({-0.5, 0.25})) == 0;
        success *= states.matches(constant({-0.5, 0.25}));
        success *= y.matches(constant({-1.5}));
        success *= integrator.initialize(constant({0.0}), states, y, constant({-0.5})) != 0;
        success *= transfer.initialize(constant({0.0}), states, y, constant({-0.5})) != 0;

        // An undamped pair has no response at its own frequency.
        VectorFitData undamped;
        undamped.poles     = {{0.0, 2.0}, {0.0, -2.0}};
        undamped.residues  = {{{{1.0, 0.0}, {1.0, 0.0}}}};
        success           *= VectorFitT(undamped).initialize({.omega = 2.0, .values = {{1.0, 0.0}}}, states, y) != 0;

        return success.report(__func__);
      }

      /// The tolerance of a memory state is that of its input over the pole magnitude.
      TestOutcome absoluteTolerances()
      {
        TestStatus success = true;

        VectorFitData data;
        data.poles    = {{0.0, 0.0}, {-4.0, 0.0}, {0.0, 2.0}, {0.0, -2.0}};
        data.residues = {{{{1.0, 0.0}, {1.0, 0.0}, {1.0, 0.0}, {1.0, 0.0}}}};

        const double        u_tol = 1.0;
        std::vector<double> tol(4);
        VectorFitT(data).setAbsoluteTolerance(&u_tol, tol.data());
        success *= matches("tolerance", tol, {1.0, 0.25, 0.5, 0.5});

        return success.report(__func__);
      }

    private:
      /// 2 + 0.5 s + 1/(s + 1) + (1 + 0.5j)/(s + 1 - 2j) + (1 - 0.5j)/(s + 1 + 2j)
      static VectorFitData makeData()
      {
        VectorFitData data;
        data.D        = {{2.0}};
        data.E        = {{0.5}};
        data.poles    = {{-1.0, 0.0}, {-1.0, 2.0}, {-1.0, -2.0}};
        data.residues = {{{{1.0, 0.0}, {1.0, 0.5}, {1.0, -0.5}}}};
        return data;
      }
    };
  } // namespace Testing
} // namespace GridKit
