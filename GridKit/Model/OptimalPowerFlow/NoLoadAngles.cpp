/**
 * @file NoLoadAngles.cpp
 * @brief Bus voltage angles of a network at no load.
 */

#include "NoLoadAngles.hpp"

#include <algorithm>
#include <map>

#include <nvector/nvector_serial.h>
#include <sunlinsol/sunlinsol_klu.h>
#include <sunmatrix/sunmatrix_sparse.h>

#include <GridKit/Constants.hpp>
#include <GridKit/Model/DataReader.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    std::vector<double> noLoadAngles(const PhasorDynamics::SystemModelData<double, size_t>& data)
    {
      using RealT        = double;
      using Params       = PhasorDynamics::BranchParameters;
      using InitialValue = PhasorDynamics::BranchInitialValues;

      const size_t       n = data.bus.size();
      std::vector<RealT> theta(n, ZERO<RealT>);

      std::map<size_t, size_t> index;
      for (size_t k = 0; k < n; ++k)
      {
        index[data.bus[k].bus_id] = k;
      }

      // Columns of the susceptance matrix, with the first bus held at zero
      std::vector<std::map<size_t, RealT>> columns(n);
      std::vector<RealT>                   rhs(n, ZERO<RealT>);
      bool                                 shifted = false;
      for (const auto& branch : data.branch)
      {
        const Model::ParameterReader    parameters(branch, "Branch");
        const Model::InitialValueReader initial_values(branch, "Branch");

        const RealT X     = parameters.readReal(Params::X).value_or(ZERO<RealT>);
        const RealT phase = initial_values.readReal(InitialValue::phase).value_or(ZERO<RealT>);
        if (!initial_values.readBool(InitialValue::in_service).value_or(true) || X == ZERO<RealT>)
        {
          continue;
        }

        const auto bus1 = index.find(branch.buses.at(PhasorDynamics::BranchBuses::bus1));
        const auto bus2 = index.find(branch.buses.at(PhasorDynamics::BranchBuses::bus2));
        if (bus1 == index.end() || bus2 == index.end())
        {
          continue;
        }

        const size_t i = bus1->second;
        const size_t j = bus2->second;
        const RealT  b = ONE<RealT> / X;

        columns[i][i] += b;
        columns[j][j] += b;
        columns[j][i] -= b;
        columns[i][j] -= b;
        rhs[i]        += b * phase;
        rhs[j]        -= b * phase;
        if (phase != ZERO<RealT>)
        {
          shifted = true;
        }
      }

      // Without a phase shift the network is at rest at zero angle
      if (!shifted || n == 0)
      {
        return theta;
      }

      for (size_t k = 0; k < n; ++k)
      {
        columns[k].erase(0);
      }
      columns[0] = {{0, ONE<RealT>}};
      rhs[0]     = ZERO<RealT>;

      size_t nnz = 0;
      for (const auto& column : columns)
      {
        nnz += column.size();
      }

      SUNContext context = nullptr;
      if (SUNContext_Create(SUN_COMM_NULL, &context) != 0)
      {
        return theta;
      }

      const auto size   = static_cast<sunindextype>(n);
      SUNMatrix  matrix = SUNSparseMatrix(size, size, static_cast<sunindextype>(nnz), CSC_MAT, context);
      N_Vector   x      = N_VNew_Serial(size, context);
      N_Vector   b      = N_VNew_Serial(size, context);

      sunindextype* col_ptrs = SUNSparseMatrix_IndexPointers(matrix);
      sunindextype* rows     = SUNSparseMatrix_IndexValues(matrix);
      RealT*        values   = SUNSparseMatrix_Data(matrix);
      sunindextype  entry    = 0;
      for (size_t k = 0; k < n; ++k)
      {
        col_ptrs[k] = entry;
        for (const auto& [row, value] : columns[k])
        {
          rows[entry]   = static_cast<sunindextype>(row);
          values[entry] = value;
          ++entry;
        }
      }
      col_ptrs[n] = entry;
      std::copy(rhs.begin(), rhs.end(), N_VGetArrayPointer(b));

      // A network that the first bus does not reach has no solution, and keeps zero angles
      SUNLinearSolver solver = SUNLinSol_KLU(x, matrix, context);
      if (SUNLinSolSetup(solver, matrix) == 0 && SUNLinSolSolve(solver, matrix, x, b, ZERO<RealT>) == 0)
      {
        std::copy_n(N_VGetArrayPointer(x), n, theta.begin());
      }

      SUNLinSolFree(solver);
      N_VDestroy(x);
      N_VDestroy(b);
      SUNMatDestroy(matrix);
      SUNContext_Free(&context);

      return theta;
    }
  } // namespace OptimalPowerFlow
} // namespace GridKit
