#include <sstream>

#include <GridKit/Testing/Testing.hpp>
#include <GridKit/Utilities/FileIO.hpp>
#include <GridKit/Utilities/Interpolation.hpp>

using namespace GridKit::Testing;
using GridKit::Utilities::Interpolation;
using GridKit::Utilities::readCSV;

TestOutcome interpolation()
{
  TestStatus         status{true};
  std::istringstream csv("t,wind,vr_history\n0,8,+1\n0.5,8.1,1\n1,8.9,0.9\n2,8.2,1\n4,8.3,1\n");
  const auto         data = readCSV(csv);
  const auto&        t    = data.at("t");
  const auto&        wind = data.at("wind");

  const auto voltage  = Interpolation::pchip(t, data.at("vr_history"));
  status             *= isEqual(voltage(1.5), 0.95);
  status             *= isEqual(voltage(1), 0.9);
  status             *= isEqual(voltage(0.25), 1.0);
  status             *= isEqual(voltage(-1), 1.0) && isEqual(voltage(5), 1.0);

  // Independent values from SciPy PCHIP, natural cubic and smoothing splines.
  status           *= isEqual(Interpolation::linear(t, wind)(0.75), 8.5);
  status           *= isEqual(Interpolation(t, wind)(0.75), 8.522222222222222, 1e-13);
  status           *= isEqual(Interpolation::spline(t, wind)(0.75), 8.50641826923077, 1e-13);
  status           *= isEqual(Interpolation::spline(t, wind, 1.0)(0.75), 8.318983222740378, 1e-13);
  status           *= isEqual(Interpolation::spline(t, wind, 0)(1), 8.9);
  status           *= throws<std::invalid_argument>([&]()
                                          { Interpolation::linear(wind, t); });
  status           *= throws<std::invalid_argument>([&]()
                                          { Interpolation::spline(t, wind, -1); });
  status           *= throws<std::invalid_argument>([&]()
                                          { Interpolation(t, wind, Interpolation::Method::PCHIP, 0); });
  const double x[]  = {1, 2};
  const double y[]  = {3, 5};
  status           *= isEqual(Interpolation(x, y)(1.5), 4.0);
  status           *= throws<std::invalid_argument>([&]()
                                          { Interpolation::pchip(x, wind); });
  return status.report(__func__);
}

TestOutcome numericCSV()
{
  TestStatus         status{true};
  std::istringstream data("depth, temperature \r\n5, +12.4\r\n3, -2e-1\r\n");
  const auto         columns  = readCSV(data);
  status                     *= isEqual(columns.at("depth")[0], 5.0) && isEqual(columns.at("temperature")[1], -0.2);
  std::istringstream one("value\n1");
  status *= isEqual(readCSV(one).at("value").front(), 1.0);
  for (const auto* text : {
           "",
           "t,x\n",
           "t,\n0,1",
           "t,x\n0",
           "t,x,x\n0,1,2\n1,2,3",
           "t,x\n0,1\n1,nan",
           "t,x\n0,1\n1,",
           "t,x\n0,1\n1,2,3",
           "t,x\n0,1\n1,2bad",
           "t,x\n0,1\n1,+-2",
       })
  {
    std::istringstream csv(text);
    status *= throws<std::invalid_argument>([&]()
                                            { readCSV(csv); });
  }
  return status.report(__func__);
}

int main()
{
  TestingResults result;
  result += interpolation();
  result += numericCSV();
  return result.summary();
}
