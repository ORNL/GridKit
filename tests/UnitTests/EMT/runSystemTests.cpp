/**
 * @file runSystemTests.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Runs the EMT system tests.
 */

#include "SystemTests.hpp"

int main()
{
  GridKit::Testing::TestingResults result;
  GridKit::Testing::SystemTests    test;

  result += test.sinusoidalState();
  result += test.capacitorCharge();
  result += test.phasorTolerance();
  result += test.initialValues();
  result += test.replaceState();
  result += test.currentBalance();
  result += test.poleResidual();
  result += test.constantState();
  result += test.invalidInput();
  result += test.absoluteTolerances();
  result += test.differentialVariables();
  result += test.monitors();
  result += test.computedMonitor();
  result += test.busPhases();
  result += test.openInput();
  result += test.signals();
  result += test.currentSignal();
  result += test.initializationOrder();
  result += test.layout();

  return result.summary();
}
