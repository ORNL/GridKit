/**
 * @file ParallelVector.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Operations of the parallel vector, those of the SUNDIALS serial vector on each block.
 */

#include "ParallelVector.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

#include <nvector/nvector_serial.h>

#include <GridKit/Utilities/Parallel.hpp>

namespace AnalysisManager
{
  namespace Sundials
  {
    namespace
    {
      /// Entries `first` to `last` of a serial vector, as a vector
      class Block
      {
      public:
        Block(N_Vector vector, std::size_t first, std::size_t last)
          : content_(*static_cast<N_VectorContent_Serial>(vector->content)), vector_(*vector)
        {
          content_.length    = static_cast<sunindextype>(last - first);
          content_.own_data  = SUNFALSE;
          content_.data     += first;
          vector_.content    = &content_;
        }

        Block(const Block& other)
          : content_(other.content_), vector_(other.vector_)
        {
          vector_.content = &content_;
        }

        Block& operator=(const Block&) = delete;

        operator N_Vector()
        {
          return &vector_;
        }

      private:
        _N_VectorContent_Serial content_;
        _generic_N_Vector       vector_;
      };

      std::size_t length(N_Vector vector)
      {
        return static_cast<std::size_t>(N_VGetLength_Serial(vector));
      }

      /// Call `operation` with each block of the vectors
      template <typename OperationT, typename... VectorsT>
      void forEachBlock(const OperationT& operation, N_Vector z, VectorsT... vectors)
      {
        GridKit::Utilities::forEachBlock(length(z), [&](std::size_t first, std::size_t last)
                                         { operation(Block(z, first, last), Block(vectors, first, last)...); });
      }

      void linearSum(sunrealtype a, N_Vector x, sunrealtype b, N_Vector y, N_Vector z)
      {
        forEachBlock([=](N_Vector zk, N_Vector xk, N_Vector yk)
                     { N_VLinearSum_Serial(a, xk, b, yk, zk); },
                     z,
                     x,
                     y);
      }

      void setConst(sunrealtype c, N_Vector z)
      {
        forEachBlock([=](N_Vector zk)
                     { N_VConst_Serial(c, zk); },
                     z);
      }

      void prod(N_Vector x, N_Vector y, N_Vector z)
      {
        forEachBlock([](N_Vector zk, N_Vector xk, N_Vector yk)
                     { N_VProd_Serial(xk, yk, zk); },
                     z,
                     x,
                     y);
      }

      void divide(N_Vector x, N_Vector y, N_Vector z)
      {
        forEachBlock([](N_Vector zk, N_Vector xk, N_Vector yk)
                     { N_VDiv_Serial(xk, yk, zk); },
                     z,
                     x,
                     y);
      }

      void scale(sunrealtype c, N_Vector x, N_Vector z)
      {
        forEachBlock([=](N_Vector zk, N_Vector xk)
                     { N_VScale_Serial(c, xk, zk); },
                     z,
                     x);
      }

      void abs(N_Vector x, N_Vector z)
      {
        forEachBlock([](N_Vector zk, N_Vector xk)
                     { N_VAbs_Serial(xk, zk); },
                     z,
                     x);
      }

      void inv(N_Vector x, N_Vector z)
      {
        forEachBlock([](N_Vector zk, N_Vector xk)
                     { N_VInv_Serial(xk, zk); },
                     z,
                     x);
      }

      void addConst(N_Vector x, sunrealtype b, N_Vector z)
      {
        forEachBlock([=](N_Vector zk, N_Vector xk)
                     { N_VAddConst_Serial(xk, b, zk); },
                     z,
                     x);
      }

      sunrealtype min(N_Vector x)
      {
        const std::size_t                            size = length(x);
        // Reuse the reduction buffer for subsequent IDA calls on this thread.
        static thread_local std::vector<sunrealtype> smallest;
        smallest.resize((size + GridKit::Utilities::BLOCK_SIZE - 1) / GridKit::Utilities::BLOCK_SIZE);
        if (!GridKit::Utilities::useThreads())
        {
          return N_VMin_Serial(x);
        }
        auto* blocks = smallest.data();
        GridKit::Utilities::forEachBlock(size, [=](std::size_t first, std::size_t last)
                                         { blocks[first / GridKit::Utilities::BLOCK_SIZE] = N_VMin_Serial(Block(x, first, last)); });
        return *std::min_element(smallest.begin(), smallest.end());
      }

      /// Sum of `count` scaled vectors, block by block so that each block is read from the cache
      SUNErrCode linearCombination(int count, sunrealtype* c, N_Vector* x, N_Vector z)
      {
        GridKit::Utilities::forEachBlock(length(z),
                                         [=](std::size_t first, std::size_t last)
                                         {
                                           Block sum(z, first, last);
                                           N_VScale_Serial(c[0], Block(x[0], first, last), sum);
                                           for (int k = 1; k < count; ++k)
                                           {
                                             N_VLinearSum_Serial(c[k], Block(x[k], first, last), 1, sum, sum);
                                           }
                                         });
        return SUN_SUCCESS;
      }

      SUNErrCode scaleVectorArray(int count, sunrealtype* c, N_Vector* x, N_Vector* z)
      {
        GridKit::Utilities::forEachBlock(length(x[0]),
                                         [=](std::size_t first, std::size_t last)
                                         {
                                           for (int k = 0; k < count; ++k)
                                           {
                                             N_VScale_Serial(c[k], Block(x[k], first, last), Block(z[k], first, last));
                                           }
                                         });
        return SUN_SUCCESS;
      }

      /// Sum of each pair of vectors, block by block and in order, since a sum can read the one before
      SUNErrCode linearSumVectorArray(int count, sunrealtype a, N_Vector* x, sunrealtype b, N_Vector* y, N_Vector* z)
      {
        GridKit::Utilities::forEachBlock(length(z[0]),
                                         [=](std::size_t first, std::size_t last)
                                         {
                                           for (int k = 0; k < count; ++k)
                                           {
                                             N_VLinearSum_Serial(a, Block(x[k], first, last), b, Block(y[k], first, last), Block(z[k], first, last));
                                           }
                                         });
        return SUN_SUCCESS;
      }

    } // namespace

    N_Vector makeParallelVector(sunindextype size, sunrealtype* data, SUNContext context)
    {
      N_Vector vector = N_VMake_Serial(size, data, context);
      if (vector == nullptr || static_cast<std::size_t>(size) <= GridKit::Utilities::SERIAL_SIZE || !GridKit::Utilities::useThreads())
      {
        return vector;
      }
      auto& operations                  = *vector->ops;
      operations.nvlinearsum            = linearSum;
      operations.nvconst                = setConst;
      operations.nvprod                 = prod;
      operations.nvdiv                  = divide;
      operations.nvscale                = scale;
      operations.nvabs                  = abs;
      operations.nvinv                  = inv;
      operations.nvaddconst             = addConst;
      operations.nvmin                  = min;
      operations.nvlinearcombination    = linearCombination;
      operations.nvlinearsumvectorarray = linearSumVectorArray;
      operations.nvscalevectorarray     = scaleVectorArray;
      return vector;
    }
  } // namespace Sundials
} // namespace AnalysisManager
