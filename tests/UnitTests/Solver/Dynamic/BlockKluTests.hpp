/**
 * @file BlockKluTests.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Solution of a sparse system by parts.
 */

#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <map>
#include <utility>
#include <vector>

#include <nvector/nvector_serial.h>
#include <sundials/sundials_context.h>
#include <sundials/sundials_linearsolver.h>

#include <GridKit/Solver/Dynamic/BlockKlu.hpp>
#include <GridKit/Testing/TestHelpers.hpp>
#include <GridKit/Testing/Testing.hpp>

namespace GridKit
{
  namespace Testing
  {
    /**
     * @brief Ring of buses with one radial feeder at each
     *
     * The unknowns are the bus voltages, then the current into and the voltage
     * at the end of each section of the feeders.
     */
    class BlockKluTests
    {
      static constexpr sunindextype BUSES    = 6;
      static constexpr sunindextype SECTIONS = 50;
      static constexpr sunindextype SIZE     = BUSES * (1 + 2 * SECTIONS);

      static constexpr sunrealtype TOL = 1.0e-12;

      /// First section of a feeder
      enum class First
      {
        LINE,
        CLOSED,       ///< Ideal switch, whose own diagonal entry is zero
        DISCONNECTED, ///< Bus voltage set by the section, so the feeder has a zero row by itself
      };

      using MatrixT = std::map<std::pair<sunindextype, sunindextype>, sunrealtype>;

      static sunindextype current(sunindextype feeder, sunindextype section)
      {
        return BUSES + 2 * (feeder * SECTIONS + section);
      }

      /// Matrix of one pattern whatever the first sections are
      static MatrixT makeMatrix(const std::array<First, BUSES>& first, sunrealtype alpha)
      {
        constexpr sunrealtype TIE        = 3.0;
        constexpr sunrealtype RESISTANCE = 0.1;
        constexpr sunrealtype INDUCTANCE = 0.02;
        constexpr sunrealtype SHUNT      = 0.01;

        MatrixT matrix;
        for (sunindextype bus = 0; bus < BUSES; ++bus)
        {
          const sunindextype next  = (bus + 1) % BUSES;
          matrix[{bus, bus}]      += SHUNT + 2 * TIE;
          matrix[{bus, next}]     -= TIE;
          matrix[{next, bus}]     -= TIE;

          sunindextype above = bus;
          for (sunindextype section = 0; section < SECTIONS; ++section)
          {
            const sunindextype i = current(bus, section);
            const sunindextype v = i + 1;
            matrix[{above, i}]   = 1.0;
            matrix[{i, above}]   = 1.0;
            matrix[{i, i}]       = -RESISTANCE - alpha * INDUCTANCE;
            matrix[{i, v}]       = -1.0;
            matrix[{v, i}]       = -1.0;
            matrix[{v, v}]       = SHUNT * static_cast<sunrealtype>(section + 1);
            above                = v;
          }

          const sunindextype i = current(bus, 0);
          if (first[static_cast<std::size_t>(bus)] != First::LINE)
          {
            matrix[{i, i}] = 0.0;
          }
          if (first[static_cast<std::size_t>(bus)] == First::DISCONNECTED)
          {
            matrix[{i, i + 1}] = 0.0;
            matrix[{i + 1, i}] = 0.0;
          }
        }
        return matrix;
      }

    public:
      /// The same solver through new coefficients, a switch in a part and a part that is singular by itself
      TestOutcome parts()
      {
        TestStatus success = true;

        SUNContext context;
        SUNContext_Create(SUN_COMM_NULL, &context);

        std::array<First, BUSES>  first{};
        std::vector<sunindextype> rows{0};
        std::vector<sunindextype> cols;
        std::vector<sunrealtype>  values;
        for (const auto& [place, value] : makeMatrix(first, 1.0))
        {
          rows.resize(static_cast<std::size_t>(place.first) + 2, 0);
          cols.push_back(place.second);
          values.push_back(value);
          rows.back() = static_cast<sunindextype>(cols.size());
        }

        using AnalysisManager::Sundials::BlockKlu;
        const AnalysisManager::Sundials::PartLimits limits{.size = 128, .smallest = 16, .interface = 4};

        SUNLinearSolver solver    = BlockKlu::create(rows, cols, values.data(), context, limits);
        SUNLinearSolver physical  = BlockKlu::create(rows, cols, values.data(), context, {}, {0, 1, 2, 3, 4, 5});
        success                  *= BlockKlu::numParts(physical) == BUSES;
        SUNLinearSolver whole     = BlockKlu::create(rows, cols, values.data(), context);
        N_Vector        x         = N_VNew_Serial(SIZE, context);
        N_Vector        b         = N_VNew_Serial(SIZE, context);

        success *= BlockKlu::numParts(solver) == BUSES;
        success *= BlockKlu::numParts(whole) == 0;

        // Whether both solvers find the solution 1, 2, 3, 4, 5, 1, ... for these first sections
        const auto solves = [&](sunrealtype alpha)
        {
          constexpr sunindextype PERIOD = 5;

          const auto expected = [](sunindextype unknown)
          {
            return static_cast<sunrealtype>(1 + unknown % PERIOD);
          };

          N_VConst(0.0, b);
          std::size_t entry = 0;
          for (const auto& [place, value] : makeMatrix(first, alpha))
          {
            values[entry]                       = value;
            N_VGetArrayPointer(b)[place.first] += value * expected(place.second);
            ++entry;
          }

          bool solved = true;
          for (SUNLinearSolver tested : {solver, whole, physical})
          {
            solved = solved && SUNLinSolSetup(tested, nullptr) == SUN_SUCCESS && SUNLinSolSolve(tested, nullptr, x, b, 0.0) == SUN_SUCCESS;
            for (sunindextype unknown = 0; unknown < SIZE; ++unknown)
            {
              solved = solved && isEqual(N_VGetArrayPointer(x)[unknown], expected(unknown), TOL);
            }
          }
          return solved;
        };

        success *= solves(1.0);
        success *= solves(500.0);
        success *= solves(500.0005);

        first[1]  = First::CLOSED;
        success  *= solves(500.0);
        success  *= BlockKlu::numParts(solver) == BUSES;

        // Exact coefficient changes, even below one part in a thousand, need fresh factors.
        first[3] = First::CLOSED;

        success *= solves(500.0);

        // The border takes a part that is singular by itself, and keeps it
        first[2]  = First::DISCONNECTED;
        success  *= solves(500.0);
        success  *= BlockKlu::numParts(solver) == BUSES - 1;
        first     = {};
        success  *= solves(1.0);
        success  *= BlockKlu::numParts(solver) == BUSES - 1;

        N_VDestroy(b);
        N_VDestroy(x);
        SUNLinSolFree(physical);
        SUNLinSolFree(whole);
        SUNLinSolFree(solver);
        SUNContext_Free(&context);

        return success.report(__func__);
      }
    };
  } // namespace Testing
} // namespace GridKit
