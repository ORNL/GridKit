/**
 * @file runMachineTests.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Runs the EMT synchronous machine tests.
 */

#include "MachineTests.hpp"

int main()
{
  GridKit::Testing::TestingResults result;
  GridKit::Testing::MachineTests   test;

  result += test.residual();
  result += test.sinusoidalState();
  result += test.ironLoss();
  result += test.currents();
  result += test.loadedState();
  result += test.signalOutputs();

  return result.summary();
}
