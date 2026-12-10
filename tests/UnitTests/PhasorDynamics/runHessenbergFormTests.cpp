#include "HessenbergFormTests.hpp"

int main()
{
  using namespace GridKit;
  using namespace GridKit::Testing;

  GridKit::Testing::TestingResults                      result;
  GridKit::Testing::HessenbergFormTests<double, size_t> test;

  result += test.branch();
  result += test.bus();
  result += test.ieeet1();
  result += test.esdc1a();
  result += test.load();
  result += test.loadZIP();
  result += test.regca();
  result += test.repca();
  result += test.gastpti();
  result += test.reecb();
  result += test.genrou();
  result += test.gensal();
  result += test.genClassical();
  result += test.tgov1();
  result += test.hygov();
  result += test.sexsPti();
  result += test.ieeest();
  result += test.hierarchicalSystem();
  result += test.invalidHessenbergForm();

  return result.summary();
}
