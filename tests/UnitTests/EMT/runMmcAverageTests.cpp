/**
 * @file runMmcAverageTests.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Runs the EMT average modular multilevel converter tests.
 */

#include "MmcAverageTests.hpp"

int main()
{
  GridKit::Testing::TestingResults  result;
  GridKit::Testing::MmcAverageTests test;

  result += test.residual();
  result += test.sinusoidalState();

  return result.summary();
}
