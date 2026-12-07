/**
 * @file runVoltageSourceTests.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Runs the EMT voltage source tests.
 */

#include "VoltageSourceTests.hpp"

int main()
{
  GridKit::Testing::TestingResults     result;
  GridKit::Testing::VoltageSourceTests test;

  result += test.residual();
  result += test.sinusoidalState();

  return result.summary();
}
