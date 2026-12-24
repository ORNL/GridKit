/**
 * @file runModelLibraryTests.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Driver for the model library system tests.
 */

#include "ModelLibraryTests.hpp"

int main()
{
  GridKit::Testing::TestingResults                    result;
  GridKit::Testing::ModelLibraryTests<double, size_t> test;

  result += test.operatingPoint();
  result += test.outOfService();
  result += test.equilibrium();
#ifdef GRIDKIT_ENABLE_ENZYME
  result += test.jacobian();
#endif

  return result.summary();
}
