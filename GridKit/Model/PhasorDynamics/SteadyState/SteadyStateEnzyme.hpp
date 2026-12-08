#pragma once

#include <GridKit/AutomaticDifferentiation/Enzyme/SparseJacobians.hpp>

#include "SteadyStateLayout.hpp"

namespace GridKit::PhasorDynamics
{
  template <class Model, class Storage = Model&>
  struct SteadyStateComponent final : SteadyStateBlock
  {
    explicit SteadyStateComponent(Model& device)
      : model(device)
    {
    }

    Storage model;

    bool valid(const double* y, const double* wb, const double* ws) const override
    {
      if constexpr (requires { model.validSteadyState(y, wb, ws); })
        return model.validSteadyState(y, wb, ws);
      return true;
    }

    void residual(const double* y, const double* wb, const double* ws, double* f) const override
    {
      model.evaluateSteadyStateResidual(y, nullptr, wb, ws, f);
    }

    void jacobian(const size_t* equations, const size_t* outputs, const size_t* buses, const size_t* inputs, const double* y, const double* wb, const double* ws, size_t* r, size_t* c, double* v, size_t& nnz) override
    {
      using namespace Enzyme::Sparse;
      constexpr auto residual = MemberFunctions::SteadyStateResidual;
      DfDy<Model, residual>::eval(&model, rows.size(), this->y.size(), equations, outputs, y, nullptr, wb, ws, r, c, v, nnz);
      DfDwb<Model, residual>::eval(&model, rows.size(), this->wb.size(), equations, buses, y, nullptr, wb, ws, r, c, v, nnz);
      DfDws<Model, residual>::eval(&model, rows.size(), this->ws.size(), equations, inputs, y, nullptr, wb, ws, r, c, v, nnz);
    }
  };

  template <class Equations, class Model>
  void SteadyStateLayout::component(Model& model, Indices currents, std::vector<Indices> dependencies, std::vector<bool> enabled)
  {
    auto block = std::make_unique<SteadyStateComponent<Model>>(model);
    block->y   = outputs_;
    for (auto i : currents)
      block->y.push_back(i);
    for (auto number : buses_)
    {
      block->wb.push_back(flow_.bus(number, BusInitialValues::Vr));
      block->wb.push_back(flow_.bus(number, BusInitialValues::Vi));
    }
    block->ws         = inputs_;
    Indices variables = block->y;
    variables.insert(variables.end(), block->wb.begin(), block->wb.end());
    variables.insert(variables.end(), block->ws.begin(), block->ws.end());
    for (auto key : Utilities::enum_values<Equations>())
    {
      const auto i    = static_cast<size_t>(key);
      const auto name = id_ + "." + std::string(Utilities::enum_name(key));
      block->rows.push_back({name, dependencies.empty() ? variables : dependencies.at(i), enabled.empty() || enabled.at(i)});
    }
    block->check = id_ + ": inadmissible steady state";
    flow_.blocks_.push_back(std::move(block));
  }
} // namespace GridKit::PhasorDynamics
