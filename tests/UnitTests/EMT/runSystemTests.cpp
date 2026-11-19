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
  result += test.initialValues();
  result += test.replaceState();
  result += test.connectedState();
  result += test.poleResidual();
  result += test.constantState();
  result += test.invalidInput();
  result += test.absoluteTolerances();
  result += test.differentialVariables();
  result += test.monitors();
  result += test.unconnectedInput();
  result += test.variableReference();
  result += test.outputReference();
  result += test.layout();
  result += test.voltageSource();
  result += test.lineLumped();
  result += test.bundledLineLumped();
  result += test.invalidLineLumped();

  return result.summary();
}
