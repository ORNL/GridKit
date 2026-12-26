/**
 * @file runPmuTests.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Runs the EMT phasor measurement unit tests.
 */

#include "PmuTests.hpp"

int main()
{
  GridKit::Testing::TestingResults result;
  GridKit::Testing::PmuTests       test;

  result += test.residual();
  result += test.deadBus();
  result += test.sinusoidalState();
  result += test.oscillatingPowers();

  return result.summary();
}
