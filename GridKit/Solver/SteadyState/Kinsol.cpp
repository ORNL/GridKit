
/**
 * @file Kinsol.cpp
 * @author Slaven Peles <slaven.peles@pnnl.gov>
 *
 * Contains definition of interface to KINSOL nonlinear solver from
 * SUNDIALS library.
 *
 */

#include "Kinsol.hpp"

#ifdef GRIDKIT_ENABLE_SUNDIALS_SPARSE
#include <sunlinsol/sunlinsol_klu.h>
#endif

#include <algorithm>
#include <cmath>
#include <format>
#include <iomanip>
#include <iostream>
#include <stdexcept>

#include <kinsol/kinsol.h>             // access to KINSOL func., consts.
#include <nvector/nvector_serial.h>    // access to serial N_Vector
#include <sunlinsol/sunlinsol_dense.h> // access to dense SUNLinearSolver
#include <sunmatrix/sunmatrix_dense.h> // access to dense SUNMatrix

#include <GridKit/Model/Evaluator.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace AnalysisManager
{

  namespace Sundials
  {

    template <class ScalarT, typename IdxT>
    Kinsol<ScalarT, IdxT>::Kinsol(GridKit::Model::Evaluator<ScalarT, IdxT>* model)
      : SteadyStateSolver<ScalarT, IdxT>(model)
    {
      int retval = 0;

      // Create the SUNDIALS context that all SUNDIALS objects require
      retval = SUNContext_Create(SUN_COMM_NULL, &context_);
      checkOutput(retval, "SUNContext");

      solver_ = KINCreate(context_);
      if (!solver_)
      {
        SUNContext_Free(&context_);
        throw SundialsException();
      }
    }

    template <class ScalarT, typename IdxT>
    Kinsol<ScalarT, IdxT>::~Kinsol()
    {
      deleteSimulation();
      SUNContext_Free(&context_);
      solver_ = nullptr;
    }

    template <class ScalarT, typename IdxT>
    int Kinsol<ScalarT, IdxT>::configureSimulation()
    {
      configureSimulation(static_cast<sunindextype>(model_->size()), Residual, model_);
      return configureLinearSolver();
    }

    template <class ScalarT, typename IdxT>
    int Kinsol<ScalarT, IdxT>::configureSimulation(sunindextype size, KINSysFn residual, void* data)
    {
      int retval = 0;

      // Allocate solution vectors
      yy_ = N_VNew_Serial(size, context_);
      checkAllocation((void*) yy_, "N_VNew_Serial");

      // Allocate scaling vector
      scale_ = N_VClone(yy_);
      checkAllocation((void*) scale_, "N_VClone");

      // Create vectors to store restart initial condition
      yy0_ = N_VClone(yy_);
      checkAllocation((void*) yy0_, "N_VClone");

      // Allocate and initialize KIN workspace
      retval = KINInit(solver_, residual, yy_);
      checkOutput(retval, "KINInit");

      // Set pointer to model data
      retval = KINSetUserData(solver_, data);
      checkOutput(retval, "KINSetUserData");

      return 0;
    }

    template <class ScalarT, typename IdxT>
    int Kinsol<ScalarT, IdxT>::configureLinearSolver()
    {
      int retval = 0;

      // Set up linear solver
      JacobianMat_ = SUNDenseMatrix(N_VGetLength(yy_), N_VGetLength(yy_), context_);
      checkAllocation((void*) JacobianMat_, "SUNDenseMatrix");

      linearSolver_ = SUNLinSol_Dense(yy_, JacobianMat_, context_);
      checkAllocation((void*) linearSolver_, "SUNLinSol_Dense");

      retval = KINSetLinearSolver(solver_, linearSolver_, JacobianMat_);
      checkOutput(retval, "KINSetLinearSolver");

      return retval;
    }

    template <class ScalarT, typename IdxT>
    int Kinsol<ScalarT, IdxT>::getDefaultInitialCondition()
    {
      model_->initialize();

      copyVec(model_->y(), yy_);

      return 0;
    }

    template <class ScalarT, typename IdxT>
    int Kinsol<ScalarT, IdxT>::runSimulation()
    {
      int retval = 0;
      N_VConst(1.0, scale_);
      retval = KINSol(solver_, yy_, KIN_LINESEARCH, scale_, scale_);
      checkOutput(retval, "KINSol");
      return retval;
    }

#ifdef GRIDKIT_ENABLE_SUNDIALS_SPARSE
    template <class ScalarT, typename IdxT>
    void Kinsol<ScalarT, IdxT>::solve(std::span<RealT> x, const ResidualFunction& residual, CsrMatrixT& jacobian, const JacobianFunction& evaluateJacobian, RealT tolerance, std::span<const std::string_view> equation_names)
    {
      if (!std::isfinite(tolerance) || tolerance <= 0)
      {
        throw std::invalid_argument("KINSOL tolerance must be finite and positive");
      }
      if (x.empty())
      {
        return;
      }
      if (!equation_names.empty() && equation_names.size() != x.size())
        throw std::invalid_argument("KINSOL equation names must match the residual size");

      struct Call
      {
        const ResidualFunction& residual;
        CsrMatrixT&             jacobian;
        const JacobianFunction& evaluateJacobian;
        std::size_t             size;
        std::exception_ptr      error;
      } call{residual, jacobian, evaluateJacobian, x.size(), {}};

      const auto evaluate = [](N_Vector y, N_Vector f, void* user_data) -> int
      {
        auto& fn = *static_cast<Call*>(user_data);
        try
        {
          return fn.residual({N_VGetArrayPointer(y), fn.size}, {N_VGetArrayPointer(f), fn.size});
        }
        catch (...)
        {
          fn.error = std::current_exception();
          return -1;
        }
      };

      const auto size = static_cast<sunindextype>(x.size());
      const auto nnz  = static_cast<sunindextype>(jacobian.getNnz());
      if (nnz == 0)
        throw std::runtime_error("Singular steady-state Jacobian");
      Kinsol solver(nullptr);
      solver.configureSimulation(size, evaluate, &call);
      solver.JacobianMat_ = SUNSparseMatrix(size, size, nnz, CSR_MAT, solver.context_);
      checkAllocation(solver.JacobianMat_, "SUNSparseMatrix");
      solver.linearSolver_ = SUNLinSol_KLU(solver.yy_, solver.JacobianMat_, solver.context_);
      checkAllocation(solver.linearSolver_, "SUNLinSol_KLU");
      checkOutput(KINSetLinearSolver(solver.solver_, solver.linearSolver_, solver.JacobianMat_), "KINSetLinearSolver");
      auto fill = [](N_Vector y, N_Vector, SUNMatrix J, void* user_data, N_Vector, N_Vector) -> int
      {
        auto& fn  = *static_cast<Call*>(user_data);
        auto& jac = fn.jacobian;
        try
        {
          const int status = fn.evaluateJacobian({N_VGetArrayPointer(y), fn.size});
          if (status != 0)
            return status;
          std::copy_n(jac.getRowData(), fn.size + 1, SUNSparseMatrix_IndexPointers(J));
          std::copy_n(jac.getColData(), jac.getNnz(), SUNSparseMatrix_IndexValues(J));
          std::copy_n(jac.getValues(), jac.getNnz(), SUNSparseMatrix_Data(J));
          return 0;
        }
        catch (...)
        {
          fn.error = std::current_exception();
          return -1;
        }
      };
      checkOutput(KINSetJacFn(solver.solver_, fill), "KINSetJacFn");
      checkOutput(KINSetMaxSetupCalls(solver.solver_, 1), "KINSetMaxSetupCalls");
      checkOutput(KINSetFuncNormTol(solver.solver_, tolerance), "KINSetFuncNormTol");
      auto* y = N_VGetArrayPointer(solver.yy_);
      std::copy(x.begin(), x.end(), y);
      N_VConst(1.0, solver.scale_);
      const int status = KINSol(solver.solver_, solver.yy_, KIN_NONE, solver.scale_, solver.scale_);
      if (call.error)
      {
        std::rethrow_exception(call.error);
      }
      std::vector<RealT> f(x.size(), std::numeric_limits<RealT>::quiet_NaN());
      const int          residual_status  = residual({y, x.size()}, f);
      auto               describeResidual = [&]()
      {
        const auto nonfinite = std::find_if(f.begin(), f.end(), [](RealT r)
                                            { return !std::isfinite(r); });
        if (residual_status != 0 || nonfinite != f.end())
          return std::string("residual evaluation failed at the returned iterate");
        const auto largest = std::max_element(f.begin(), f.end(), [](RealT a, RealT b)
                                              { return std::abs(a) < std::abs(b); });
        const auto row     = static_cast<size_t>(largest - f.begin());
        return std::format("largest |residual| = {:.8g} at {}", std::abs(*largest), equation_names.empty() ? std::to_string(row) : equation_names[row]);
      };
      if (status < 0)
      {
        long int linear_status = 0;
        KINGetLastLinFlag(solver.solver_, &linear_status);
        if (status == KIN_LSETUP_FAIL && SUNLinSol_KLUGetCommon(solver.linearSolver_)->status == KLU_SINGULAR)
          throw std::runtime_error("Singular steady-state Jacobian during factorization; " + describeResidual());
        throw std::runtime_error("KINSOL failed with status " + std::to_string(status)
                                 + " (linear solver flag " + std::to_string(linear_status) + "); " + describeResidual());
      }
      if (residual_status != 0
          || std::any_of(f.begin(), f.end(), [=](RealT r)
                         { return !std::isfinite(r) || std::abs(r) > tolerance; }))
      {
        throw std::runtime_error("KINSOL stopped before satisfying the residual tolerance; " + describeResidual());
      }
      {
        // KINSOL can accept a warm start without forming a Jacobian.
        auto J = solver.JacobianMat_;
        auto L = solver.linearSolver_;
        if (fill(solver.yy_, nullptr, J, &call, nullptr, nullptr) != 0)
        {
          if (call.error)
            std::rethrow_exception(call.error);
          throw std::runtime_error("Invalid steady-state Jacobian at the solution; " + describeResidual());
        }
        checkOutput(SUNLinSol_KLUReInit(L, J, nnz, SUNKLU_REINIT_PARTIAL), "SUNLinSol_KLUReInit");
        if (SUNLinSolSetup(L, J) != 0)
          throw std::runtime_error("Singular steady-state Jacobian at the solution; " + describeResidual());
        auto* common = SUNLinSol_KLUGetCommon(L);
        if (!sun_klu_rcond(SUNLinSol_KLUGetSymbolic(L), SUNLinSol_KLUGetNumeric(L), common)
            || common->rcond <= std::numeric_limits<RealT>::epsilon())
          throw std::runtime_error("Singular steady-state Jacobian at the solution; " + describeResidual());
      }
      std::copy_n(y, x.size(), x.begin());
    }

#endif

    template <class ScalarT, typename IdxT>
    int Kinsol<ScalarT, IdxT>::deleteSimulation()
    {
      KINFree(&solver_);
      N_VDestroy(this->yy_);
      N_VDestroy(this->yy0_);
      N_VDestroy(this->scale_);
      SUNMatDestroy(this->JacobianMat_);
      SUNLinSolFree(this->linearSolver_);
      return 0;
    }

    template <class ScalarT, typename IdxT>
    int Kinsol<ScalarT, IdxT>::Residual(N_Vector yy, N_Vector rr, void* user_data)
    {
      GridKit::Model::Evaluator<ScalarT, IdxT>* model =
          static_cast<GridKit::Model::Evaluator<ScalarT, IdxT>*>(user_data);

      copyVec(yy, model->y());

      const int status = model->evaluateResidual();
      if (status != 0)
      {
        return status;
      }
      copyVec(model->getResidual(), rr);

      return 0;
    }

    template <class ScalarT, typename IdxT>
    void Kinsol<ScalarT, IdxT>::copyVec(const N_Vector x, VectorT& y)
    {
      const ScalarT* xdata = N_VGetArrayPointer(x);
      std::copy_n(xdata, static_cast<size_t>(y.getSize()), y.getData());
      y.setDataUpdated();
    }

    template <class ScalarT, typename IdxT>
    void Kinsol<ScalarT, IdxT>::copyVec(const VectorT& x, N_Vector y)
    {
      const auto* xdata = x.getData();
      auto*       ydata = N_VGetArrayPointer(y);
      std::copy_n(xdata, static_cast<size_t>(x.getSize()), ydata);
    }

    template <class ScalarT, typename IdxT>
    void Kinsol<ScalarT, IdxT>::printOutput() const
    {
      sunrealtype* yval = N_VGetArrayPointer(yy_);

      std::cout << std::setprecision(5) << std::setw(7);
      for (IdxT i = 0; i < model_->size(); ++i)
      {
        std::cout << yval[i] << " ";
      }
      std::cout << "\n";
    }

    template <class ScalarT, typename IdxT>
    void Kinsol<ScalarT, IdxT>::printSpecial(sunrealtype t, N_Vector y) const
    {
      sunrealtype* yval = N_VGetArrayPointer_Serial(y);
      IdxT         N    = static_cast<IdxT>(N_VGetLength_Serial(y));
      std::cout << "{";
      std::cout << std::setprecision(5) << std::setw(7) << t;
      for (IdxT i = 0; i < N; ++i)
      {
        std::cout << ", " << yval[i];
      }
      std::cout << "},\n";
    }

    template <class ScalarT, typename IdxT>
    void Kinsol<ScalarT, IdxT>::printFinalStats() const
    {
      int retval = KINPrintAllStats(solver_, stdout, SUN_OUTPUTFORMAT_TABLE);
      checkOutput(retval, "KINPrintAllStats");
    }

    template <class ScalarT, typename IdxT>
    void Kinsol<ScalarT, IdxT>::checkAllocation(void* v, const char* functionName)
    {
      if (v == NULL)
      {
        GridKit::Utilities::Logger::error() << "Function " << functionName << " failed -- returned NULL pointer!\n";
        throw SundialsException();
      }
    }

    template <class ScalarT, typename IdxT>
    void Kinsol<ScalarT, IdxT>::checkOutput(int retval, const char* functionName)
    {
      if (retval < 0)
      {
        GridKit::Utilities::Logger::error() << "Function " << functionName << " failed with flag " << retval << "!\n";
        throw SundialsException();
      }
    }

    template <class ScalarT, typename IdxT>
    void Kinsol<ScalarT, IdxT>::setTolerance(ScalarT tol)
    {
      int retval = KINSetFuncNormTol(solver_, tol);
      checkOutput(retval, "KINSetFuncNormTol");

      retval = KINSetScaledStepTol(solver_, tol);
      checkOutput(retval, "KINSetScaledStepTol");
    }

    // Compiler will prevent building modules with data type incompatible with sunrealtype
    template class Kinsol<sunrealtype, long int>;
    template class Kinsol<sunrealtype, int>;
    template class Kinsol<sunrealtype, size_t>;

  } // namespace Sundials
} // namespace AnalysisManager
