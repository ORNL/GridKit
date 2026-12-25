/**
 * @file runLoadRLCTests.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Runs the EMT parallel RLC load tests.
 */

#include "LoadRLCTests.hpp"

int main()
{
  GridKit::Testing::TestingResults result;
  GridKit::Testing::LoadRLCTests   test;

  result += test.residual();
  result += test.invalidData();
  result += test.sinusoidalState();
  result += test.constantState();

  return result.summary();
}
