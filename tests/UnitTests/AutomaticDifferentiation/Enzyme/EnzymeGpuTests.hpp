/**
 * @file EnzymeGpuTests.hpp
 * @author Nicholson Koukpaizan (koukpaizannk@ornl.gov)
 *
 */

#pragma once

#include <cmath>
#include <iostream>
#include <limits>

#include <GridKit/Definitions.hpp>
#include <GridKit/Testing/Testing.hpp>

// TODO: Use the GPU policies of GridKit::MemoryUtils once they exist.
#if defined(GRIDKIT_ENABLE_CUDA)
#include <cuda_runtime.h>
#define gpuMalloc cudaMalloc
#define gpuMemcpy cudaMemcpy
#define gpuMemcpyDeviceToHost cudaMemcpyDeviceToHost
#define gpuFree cudaFree
#define gpuSuccess cudaSuccess
#elif defined(GRIDKIT_ENABLE_HIP)
#include <hip/hip_runtime.h>
#define gpuMalloc hipMalloc
#define gpuMemcpy hipMemcpy
#define gpuMemcpyDeviceToHost hipMemcpyDeviceToHost
#define gpuFree hipFree
#define gpuSuccess hipSuccess
#endif

namespace GridKit
{
  namespace Testing
  {
    /**
     * @brief Device functions and kernels used by EnzymeGpuTests
     *
     * Kernels cannot be class members.
     */
    namespace EnzymeGpuKernels
    {
      /**
       * @brief Enzyme autodiff template for scalar functions in device code
       *
       * @todo Remove once EnzymeDefinitions.hpp declares its intrinsics for devices.
       *
       * @tparam ScalarT - scalar type
       */
      template <typename ScalarT>
      __device__ extern ScalarT __enzyme_autodiff(ScalarT (*)(ScalarT), ...);

      template <class ScalarT>
      __device__ ScalarT xSinX(ScalarT x)
      {
        return x * std::sin(x);
      }

      template <class ScalarT>
      __global__ void xSinXEnzymeDerivative(ScalarT x, ScalarT* derivative)
      {
        *derivative = __enzyme_autodiff<ScalarT>(xSinX<ScalarT>, x);
      }
    } // namespace EnzymeGpuKernels

    template <class ScalarT, typename IdxT>
    class EnzymeGpuTests
    {
    public:
      EnzymeGpuTests()  = default;
      ~EnzymeGpuTests() = default;

      /**
       * @brief Differentiate x sin(x) with Enzyme in a GPU kernel
       *
       */
      TestOutcome scalarFunction()
      {
        TestStatus success = true;

        ScalarT  var                = 5.0;
        ScalarT  dxsinx_enzyme      = 0.0;
        ScalarT* dxsinx_enzyme_gpu  = nullptr;
        success                    *= (gpuMalloc(&dxsinx_enzyme_gpu, sizeof(ScalarT)) == gpuSuccess);
        EnzymeGpuKernels::xSinXEnzymeDerivative<ScalarT><<<1, 1>>>(var, dxsinx_enzyme_gpu);
        success *= (gpuMemcpy(&dxsinx_enzyme, dxsinx_enzyme_gpu, sizeof(ScalarT), gpuMemcpyDeviceToHost) == gpuSuccess);
        success *= (gpuFree(dxsinx_enzyme_gpu) == gpuSuccess);

        // Device and host math libraries round differently
        ScalarT tol         = 10 * std::numeric_limits<ScalarT>::epsilon();
        ScalarT dxsinx_ref  = dxSinX(var);
        success            *= GridKit::Testing::isEqual(dxsinx_enzyme, dxsinx_ref, tol);

        if (!success)
        {
          std::cout << "x = " << var << "\n"
                    << "Reference d(x sin(x))/dx = " << dxsinx_ref << "\n"
                    << "Enzyme d(x sin(x))/dx = " << dxsinx_enzyme << "\n";
        }

        return success.report(__func__);
      }

    private:
      static ScalarT dxSinX(ScalarT x)
      {
        return std::sin(x) + x * std::cos(x);
      }
    };

  } // namespace Testing
} // namespace GridKit
