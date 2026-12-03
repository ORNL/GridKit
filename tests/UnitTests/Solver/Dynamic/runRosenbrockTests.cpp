#include <GridKit/Solver/Dynamic/Rosenbrock.hpp>
#include <GridKit/Testing/Testing.hpp>

#include "RosenbrockTests.hpp"

int main()
{
  using namespace GridKit;
  using namespace GridKit::Testing;
  using namespace AnalysisManager::NativeDynamicSolver;

  GridKit::Testing::TestingResults               result;
  GridKit::Testing::RosenbrockTests<double, int> test;

  result += test.test_order(Rosenbrock<double, int>::Tableau::linImplicitEuler(), 1.5, 5.0);

  TestOutcome rodas5p_order_outcome  = test.test_order(Rosenbrock<double, int>::Tableau::rodas5p(), 0.75, 2.5);
  result                            += rodas5p_order_outcome;
  if (rodas5p_order_outcome == TestOutcome::PASS)
  {
    result += test.test_dense_output_order(Rosenbrock<double, int>::Tableau::rodas5p(), 0.75, 2.5);
  }

  result += test.test_adaptive(Rosenbrock<double, int>::Tableau::rodas5p());

  return result.summary();
}
