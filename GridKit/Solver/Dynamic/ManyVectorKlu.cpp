/**
 * @file ManyVectorKlu.cpp
 * @author Nicholson Koukpaizan (koukpaizannk@ornl.gov)
 * @brief KLU linear solver for systems with ManyVector right-hand sides
 */
#include "ManyVectorKlu.hpp"

#include <GridKit/Definitions.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

#ifdef GRIDKIT_ENABLE_SUNDIALS_SPARSE
#include <nvector/nvector_manyvector.h>
#include <nvector/nvector_serial.h>
#include <sunlinsol/sunlinsol_klu.h>
#endif

namespace AnalysisManager
{
  namespace Sundials
  {
#ifdef GRIDKIT_ENABLE_SUNDIALS_SPARSE
    namespace
    {
      /// KLU solver and the serial vectors that ManyVectors are copied to
      struct ManyVectorKluContent
      {
        SUNLinearSolver klu;
        N_Vector        serial_rhs;
        N_Vector        serial_solution;
      };

      /**
       * @brief Reports the solver as a direct solver.
       */
      SUNLinearSolver_Type manyVectorKluType(SUNLinearSolver)
      {
        return SUNLINEARSOLVER_DIRECT;
      }

      /**
       * @brief Initializes the KLU solver.
       */
      SUNErrCode manyVectorKluInitialize(SUNLinearSolver solver)
      {
        return SUNLinSolInitialize(static_cast<ManyVectorKluContent*>(solver->content)->klu);
      }

      /**
       * @brief Factors the matrix with KLU.
       */
      int manyVectorKluSetup(SUNLinearSolver solver, SUNMatrix matrix)
      {
        return SUNLinSolSetup(static_cast<ManyVectorKluContent*>(solver->content)->klu, matrix);
      }

      /**
       * @brief Copies b to a serial vector, solves with KLU and copies the solution to x.
       */
      int manyVectorKluSolve(SUNLinearSolver solver, SUNMatrix matrix, N_Vector x, N_Vector b, sunrealtype tol)
      {
        auto*        content    = static_cast<ManyVectorKluContent*>(solver->content);
        sunrealtype* rhs_data   = N_VGetArrayPointer(content->serial_rhs);
        sunindextype position   = 0;
        sunindextype subvectors = N_VGetNumSubvectors_ManyVector(b);
        // Copy the right-hand side subvectors one after the other
        for (sunindextype sub = 0; sub < subvectors; sub++)
        {
          N_Vector           subvector = N_VGetSubvector_ManyVector(b, sub);
          const sunrealtype* sub_data  = N_VGetArrayPointer(subvector);
          for (sunindextype local = 0; local < N_VGetLength(subvector); local++)
          {
            rhs_data[position] = sub_data[local];
            position++;
          }
        }

        const int retval = SUNLinSolSolve(content->klu, matrix, content->serial_solution, content->serial_rhs, tol);
        if (retval == 0)
        {
          const sunrealtype* solution_data = N_VGetArrayPointer(content->serial_solution);
          position                         = 0;
          subvectors                       = N_VGetNumSubvectors_ManyVector(x);
          // Copy the solution back into the subvectors of x
          for (sunindextype sub = 0; sub < subvectors; sub++)
          {
            N_Vector     subvector = N_VGetSubvector_ManyVector(x, sub);
            sunrealtype* sub_data  = N_VGetArrayPointer(subvector);
            for (sunindextype local = 0; local < N_VGetLength(subvector); local++)
            {
              sub_data[local] = solution_data[position];
              position++;
            }
          }
        }
        return retval;
      }

      /**
       * @brief Frees the KLU solver, the serial vectors and the solver itself.
       */
      SUNErrCode manyVectorKluFree(SUNLinearSolver solver)
      {
        auto* content = static_cast<ManyVectorKluContent*>(solver->content);
        SUNLinSolFree(content->klu);
        N_VDestroy(content->serial_rhs);
        N_VDestroy(content->serial_solution);
        delete content;
        solver->content = nullptr;
        SUNLinSolFreeEmpty(solver);
        return SUN_SUCCESS;
      }
    } // namespace

    SUNLinearSolver createManyVectorKlu(N_Vector many_template, SUNMatrix matrix, SUNContext context)
    {
      auto* content            = new ManyVectorKluContent;
      content->serial_rhs      = N_VNew_Serial(N_VGetLength(many_template), context);
      content->serial_solution = N_VClone(content->serial_rhs);
      content->klu             = SUNLinSol_KLU(content->serial_rhs, matrix, context);
      SUNLinearSolver solver   = nullptr;
      if (content->klu == nullptr)
      {
        GridKit::Utilities::Logger::error() << "SUNLinSol_KLU returned a null pointer.\n";
      }
      else
      {
        solver = SUNLinSolNewEmpty(context);
        if (solver == nullptr)
        {
          GridKit::Utilities::Logger::error() << "SUNLinSolNewEmpty returned a null pointer.\n";
        }
      }

      if (solver == nullptr)
      {
        if (content->klu != nullptr)
        {
          SUNLinSolFree(content->klu);
        }
        N_VDestroy(content->serial_rhs);
        N_VDestroy(content->serial_solution);
        delete content;
      }
      else
      {
        solver->content         = content;
        solver->ops->gettype    = manyVectorKluType;
        solver->ops->initialize = manyVectorKluInitialize;
        solver->ops->setup      = manyVectorKluSetup;
        solver->ops->solve      = manyVectorKluSolve;
        solver->ops->free       = manyVectorKluFree;
      }
      return solver;
    }

    bool manyVectorKluAvailable()
    {
      return true;
    }
#else
    SUNLinearSolver createManyVectorKlu(N_Vector, SUNMatrix, SUNContext)
    {
      return nullptr;
    }

    bool manyVectorKluAvailable()
    {
      return false;
    }
#endif
  } // namespace Sundials
} // namespace AnalysisManager
