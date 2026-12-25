/**
 * @file runSwitchTests.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Runs the EMT switch tests.
 */

#include "SwitchTests.hpp"

int main()
{
  GridKit::Testing::TestingResults result;
  GridKit::Testing::SwitchTests    test;

  result += test.closed();
  result += test.open();
  result += test.waitsForZero();
  result += test.twoSwitches();
  result += test.cancelsWaiting();
  result += test.invalidCommand();
  result += test.sinusoidalState();
  result += test.inconsistentState();

  return result.summary();
}
