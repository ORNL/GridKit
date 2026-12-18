/**
 * @file runPllTests.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Runs the EMT phase-locked loop tests.
 */

#include "PllTests.hpp"

int main()
{
  GridKit::Testing::TestingResults result;
  GridKit::Testing::PllTests       test;

  result += test.residual();
  result += test.frequencyReference();
  result += test.sinusoidalState();

  return result.summary();
}
