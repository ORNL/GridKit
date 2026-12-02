#include "ComponentTests.hpp"

int main()
{
  GridKit::Testing::TestingResults result;
  GridKit::Testing::ComponentTests test;

  result += test.branchPower();
  result += test.branchJacobian();
  result += test.branchHessian();
  result += test.branchPattern();
  result += test.generator();
  result += test.outOfServiceGenerator();
  result += test.genrou();
  result += test.genrouSaturation();
  result += test.genrouJacobian();
  result += test.genrouHessian();
  result += test.outOfServiceGenrou();
  result += test.genrouConfiguration();
  result += test.tgov1();
  result += test.tgov1Jacobian();
  result += test.tgov1Configuration();
  result += test.ieeet1();
  result += test.ieeet1AutomaticKe();
  result += test.ieeet1Jacobian();
  result += test.ieeet1Hessian();
  result += test.ieeet1Configuration();
  result += test.gensal();
  result += test.gensalSaturation();
  result += test.gensalJacobian();
  result += test.gensalHessian();
  result += test.outOfServiceGensal();
  result += test.gensalConfiguration();
  result += test.genClassical();
  result += test.genClassicalJacobian();
  result += test.genClassicalHessian();
  result += test.outOfServiceGenClassical();
  result += test.genClassicalConfiguration();
  result += test.regca();
  result += test.regcaLimits();
  result += test.regcaJacobian();
  result += test.regcaHessian();
  result += test.outOfServiceRegca();
  result += test.regcaConfiguration();
  result += test.sexsPti();
  result += test.sexsPtiJacobian();
  result += test.sexsPtiHessian();
  result += test.sexsPtiConfiguration();
  result += test.bus();
  result += test.busShunt();
  result += test.loadConstantPower();
  result += test.loadEqualities();
  result += test.loadJacobian();
  result += test.loadHessian();
  result += test.loadConfiguration();

  return result.summary();
}
