/**
 * @file runLineLumpedTests.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Runs the EMT lumped line tests.
 */

#include "LineLumpedTests.hpp"

int main()
{
  GridKit::Testing::TestingResults  result;
  GridKit::Testing::LineLumpedTests test;

  result += test.residual();
  result += test.bundled();
  result += test.sinusoidalState();
  result += test.invalidData();

  return result.summary();
}
