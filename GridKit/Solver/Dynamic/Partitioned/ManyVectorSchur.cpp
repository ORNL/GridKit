/**
 * @file ManyVectorSchur.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Schur complement solver for the coupled algebraic system of the partitioned integrator
 */
#include "ManyVectorSchur.hpp"

#include <algorithm>
#include <tuple>
#include <vector>

#include <GridKit/Definitions.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

#ifdef GRIDKIT_ENABLE_SUNDIALS_SPARSE
#include <nvector/nvector_manyvector.h>
#include <nvector/nvector_serial.h>
#include <sunlinsol/sunlinsol_klu.h>
#include <sunmatrix/sunmatrix_sparse.h>
#endif

namespace AnalysisManager
{
  namespace Sundials
  {
#ifdef GRIDKIT_ENABLE_SUNDIALS_SPARSE
    namespace
    {
      /// KLU passes over its factors once per four right-hand sides
      constexpr size_t panel_width = 4;

      /// Partition block and its border with the coupling block
      struct SchurBlock
      {
        sunindextype    subvector{};
        sunindextype    begin{};
        sunindextype    size{};
        SUNMatrix       matrix{};   ///< A_r
        SUNLinearSolver klu{};      ///< Factors of A_r
        N_Vector        rhs{};      ///< Right-hand side of A_r
        N_Vector        solution{}; ///< Solution of A_r

        /// Positions of the A_r values in the coupled matrix
        std::vector<sunindextype> matrix_entries;
        /// Positions of nonzeros that would couple to another partition
        std::vector<sunindextype> foreign_entries;

        /// B_r by column: coupling column, then local rows and positions
        std::vector<sunindextype> border_columns;
        std::vector<size_t>       border_pointers;
        std::vector<sunindextype> border_rows;
        std::vector<sunindextype> border_entries;

        /// C_r by row: coupling row, then local columns and positions
        std::vector<sunindextype> coupling_rows;
        std::vector<size_t>       coupling_pointers;
        std::vector<sunindextype> coupling_columns;
        std::vector<sunindextype> coupling_entries;

        /// Border columns of B_r, then A_r^{-1} B_r, panel_width at a time
        std::vector<sunrealtype>  panel;
        /// C_r y_r for each coupling row of C_r
        std::vector<sunrealtype>  coupling_product;
        /// C_r A_r^{-1} B_r by coupling row of C_r, then border column
        std::vector<sunrealtype>  schur_values;
        /// Positions of schur_values in S
        std::vector<sunindextype> schur_positions;
      };

      /// Partition blocks and the Schur complement of the coupling block
      struct ManyVectorSchurContent
      {
        SUNContext              context{};
        std::vector<SchurBlock> blocks;
        sunindextype            coupling_subvector{};
        sunindextype            coupling_begin{};
        sunindextype            coupling_size{};
        SUNMatrix               schur{};     ///< S
        SUNLinearSolver         schur_klu{}; ///< Factors of S
        N_Vector                schur_rhs{}; ///< Right-hand side of S
        bool                    analyzed{false};

        /// Positions of the D values in the coupled matrix and in S
        std::vector<sunindextype> coupling_entries;
        std::vector<sunindextype> coupling_positions;
      };

      /**
       * @brief Returns the position of an entry of a CSR matrix.
       */
      sunindextype findPosition(SUNMatrix matrix, sunindextype row, sunindextype column)
      {
        const sunindextype* pointers = SUNSparseMatrix_IndexPointers(matrix);
        const sunindextype* columns  = SUNSparseMatrix_IndexValues(matrix);
        const sunindextype* found    = std::lower_bound(columns + pointers[row], columns + pointers[row + 1], column);
        return static_cast<sunindextype>(found - columns);
      }

      /**
       * @brief Splits the coupled matrix into partition blocks, borders and S.
       *
       * The coupled matrix keeps its sparsity pattern for the life of the
       * solver, so this runs at the first setup.
       */
      int analyzeSchur(ManyVectorSchurContent* content, SUNMatrix matrix)
      {
        const sunindextype* pointers = SUNSparseMatrix_IndexPointers(matrix);
        const sunindextype* columns  = SUNSparseMatrix_IndexValues(matrix);

        std::vector<sunindextype> block_ends;
        for (const SchurBlock& block : content->blocks)
        {
          block_ends.push_back(block.begin + block.size);
        }

        for (SchurBlock& block : content->blocks)
        {
          // Border entries as (coupling column, local row, position)
          std::vector<std::tuple<sunindextype, sunindextype, sunindextype>> border;
          std::vector<sunindextype>                                         matrix_pointers(1, 0);
          std::vector<sunindextype>                                         matrix_columns;
          for (sunindextype local = 0; local < block.size; local++)
          {
            const sunindextype row = block.begin + local;
            for (sunindextype entry = pointers[row]; entry < pointers[row + 1]; entry++)
            {
              const sunindextype column = columns[entry];
              if (column >= content->coupling_begin)
              {
                border.emplace_back(column - content->coupling_begin, local, entry);
              }
              else if (column >= block.begin && column < block.begin + block.size)
              {
                matrix_columns.push_back(column - block.begin);
                block.matrix_entries.push_back(entry);
              }
              else
              {
                block.foreign_entries.push_back(entry);
              }
            }
            matrix_pointers.push_back(static_cast<sunindextype>(matrix_columns.size()));
          }

          const auto nonzeros = static_cast<sunindextype>(matrix_columns.size());
          block.matrix        = SUNSparseMatrix(block.size, block.size, nonzeros, CSR_MAT, content->context);
          if (block.matrix == nullptr)
          {
            return SUN_ERR_MEM_FAIL;
          }
          std::copy(matrix_pointers.begin(), matrix_pointers.end(), SUNSparseMatrix_IndexPointers(block.matrix));
          std::copy(matrix_columns.begin(), matrix_columns.end(), SUNSparseMatrix_IndexValues(block.matrix));
          block.klu = SUNLinSol_KLU(block.rhs, block.matrix, content->context);
          if (block.klu == nullptr)
          {
            return SUN_ERR_MEM_FAIL;
          }

          std::sort(border.begin(), border.end());
          for (const auto& [column, row, entry] : border)
          {
            if (block.border_columns.empty() || block.border_columns.back() != column)
            {
              block.border_columns.push_back(column);
              block.border_pointers.push_back(block.border_rows.size());
            }
            block.border_rows.push_back(row);
            block.border_entries.push_back(entry);
          }
          block.border_pointers.push_back(block.border_rows.size());
        }

        // Coupling rows split into D and the C_r of each partition
        std::vector<std::vector<sunindextype>> schur_columns(static_cast<size_t>(content->coupling_size));
        for (sunindextype local = 0; local < content->coupling_size; local++)
        {
          const sunindextype row = content->coupling_begin + local;
          for (sunindextype entry = pointers[row]; entry < pointers[row + 1]; entry++)
          {
            const sunindextype column = columns[entry];
            if (column >= content->coupling_begin)
            {
              content->coupling_entries.push_back(entry);
              schur_columns[static_cast<size_t>(local)].push_back(column - content->coupling_begin);
              continue;
            }
            const auto  owner = std::upper_bound(block_ends.begin(), block_ends.end(), column) - block_ends.begin();
            SchurBlock& block = content->blocks[static_cast<size_t>(owner)];
            if (block.coupling_rows.empty() || block.coupling_rows.back() != local)
            {
              block.coupling_rows.push_back(local);
              block.coupling_pointers.push_back(block.coupling_columns.size());
            }
            block.coupling_columns.push_back(column - block.begin);
            block.coupling_entries.push_back(entry);
          }
        }
        for (SchurBlock& block : content->blocks)
        {
          block.coupling_pointers.push_back(block.coupling_columns.size());
          block.panel.assign(panel_width * static_cast<size_t>(block.size), 0.0);
          block.coupling_product.assign(block.coupling_rows.size(), 0.0);
          block.schur_values.assign(block.coupling_rows.size() * block.border_columns.size(), 0.0);
          for (const sunindextype row : block.coupling_rows)
          {
            auto& row_columns = schur_columns[static_cast<size_t>(row)];
            row_columns.insert(row_columns.end(), block.border_columns.begin(), block.border_columns.end());
          }
        }

        // Pattern of S is the pattern of D plus every C_r A_r^{-1} B_r
        std::vector<sunindextype> schur_pointers(1, 0);
        std::vector<sunindextype> schur_indices;
        for (auto& row_columns : schur_columns)
        {
          std::sort(row_columns.begin(), row_columns.end());
          row_columns.erase(std::unique(row_columns.begin(), row_columns.end()), row_columns.end());
          schur_indices.insert(schur_indices.end(), row_columns.begin(), row_columns.end());
          schur_pointers.push_back(static_cast<sunindextype>(schur_indices.size()));
        }
        const auto schur_nonzeros = static_cast<sunindextype>(schur_indices.size());
        content->schur            = SUNSparseMatrix(content->coupling_size, content->coupling_size, schur_nonzeros, CSR_MAT, content->context);
        if (content->schur == nullptr)
        {
          return SUN_ERR_MEM_FAIL;
        }
        std::copy(schur_pointers.begin(), schur_pointers.end(), SUNSparseMatrix_IndexPointers(content->schur));
        std::copy(schur_indices.begin(), schur_indices.end(), SUNSparseMatrix_IndexValues(content->schur));
        content->schur_klu = SUNLinSol_KLU(content->schur_rhs, content->schur, content->context);
        if (content->schur_klu == nullptr)
        {
          return SUN_ERR_MEM_FAIL;
        }

        for (sunindextype local = 0; local < content->coupling_size; local++)
        {
          const sunindextype row = content->coupling_begin + local;
          for (sunindextype entry = pointers[row]; entry < pointers[row + 1]; entry++)
          {
            if (columns[entry] >= content->coupling_begin)
            {
              content->coupling_positions.push_back(findPosition(content->schur, local, columns[entry] - content->coupling_begin));
            }
          }
        }
        for (SchurBlock& block : content->blocks)
        {
          for (const sunindextype row : block.coupling_rows)
          {
            for (const sunindextype column : block.border_columns)
            {
              block.schur_positions.push_back(findPosition(content->schur, row, column));
            }
          }
        }

        content->analyzed = true;
        return SUN_SUCCESS;
      }

      /**
       * @brief Factors A_r and forms C_r A_r^{-1} B_r, panel_width border columns at a time.
       */
      int factorBlock(SchurBlock& block, const sunrealtype* values)
      {
        sunrealtype* matrix_values = SUNSparseMatrix_Data(block.matrix);
        for (size_t stored = 0; stored < block.matrix_entries.size(); stored++)
        {
          matrix_values[stored] = values[block.matrix_entries[stored]];
        }
        const int retval = SUNLinSolSetup(block.klu, block.matrix);
        if (retval != 0)
        {
          return retval;
        }

        auto*        klu     = static_cast<SUNLinearSolverContent_KLU>(block.klu->content);
        const size_t size    = static_cast<size_t>(block.size);
        const size_t columns = block.border_columns.size();
        for (size_t first = 0; first < columns; first += panel_width)
        {
          const size_t width = std::min(panel_width, columns - first);
          std::fill(block.panel.begin(), block.panel.end(), 0.0);
          for (size_t offset = 0; offset < width; offset++)
          {
            sunrealtype* panel_column = block.panel.data() + offset * size;
            for (size_t entry = block.border_pointers[first + offset]; entry < block.border_pointers[first + offset + 1]; entry++)
            {
              panel_column[block.border_rows[entry]] = values[block.border_entries[entry]];
            }
          }
          if (klu->klu_solver(klu->symbolic, klu->numeric, block.size, static_cast<sunindextype>(width), block.panel.data(), &klu->common)
              == 0)
          {
            return SUNLS_PACKAGE_FAIL_REC;
          }
          for (size_t offset = 0; offset < width; offset++)
          {
            const sunrealtype* panel_column = block.panel.data() + offset * size;
            for (size_t row = 0; row < block.coupling_rows.size(); row++)
            {
              sunrealtype product = 0.0;
              for (size_t entry = block.coupling_pointers[row]; entry < block.coupling_pointers[row + 1]; entry++)
              {
                product += values[block.coupling_entries[entry]] * panel_column[block.coupling_columns[entry]];
              }
              block.schur_values[row * columns + first + offset] = product;
            }
          }
        }
        return 0;
      }

      /**
       * @brief Solves A_r y_r = b_r and forms C_r y_r.
       */
      int eliminateBlock(SchurBlock& block, const sunrealtype* values, N_Vector b, sunrealtype tol)
      {
        const int retval = SUNLinSolSolve(block.klu, block.matrix, block.solution, b, tol);
        if (retval != 0)
        {
          return retval;
        }
        const sunrealtype* solution = N_VGetArrayPointer(block.solution);
        for (size_t row = 0; row < block.coupling_rows.size(); row++)
        {
          sunrealtype product = 0.0;
          for (size_t entry = block.coupling_pointers[row]; entry < block.coupling_pointers[row + 1]; entry++)
          {
            product += values[block.coupling_entries[entry]] * solution[block.coupling_columns[entry]];
          }
          block.coupling_product[row] = product;
        }
        return 0;
      }

      /**
       * @brief Solves A_r x_r = b_r - B_r w.
       */
      int substituteBlock(SchurBlock& block, const sunrealtype* values, const sunrealtype* w, N_Vector b, N_Vector x, sunrealtype tol)
      {
        N_VScale(1.0, b, block.rhs);
        sunrealtype* rhs = N_VGetArrayPointer(block.rhs);
        for (size_t column = 0; column < block.border_columns.size(); column++)
        {
          const sunrealtype coupling = w[block.border_columns[column]];
          for (size_t entry = block.border_pointers[column]; entry < block.border_pointers[column + 1]; entry++)
          {
            rhs[block.border_rows[entry]] -= values[block.border_entries[entry]] * coupling;
          }
        }
        return SUNLinSolSolve(block.klu, block.matrix, x, block.rhs, tol);
      }

      /**
       * @brief Returns the first failure in partition order.
       */
      int firstFailure(const std::vector<int>& status)
      {
        for (const int retval : status)
        {
          if (retval != 0)
          {
            return retval;
          }
        }
        return 0;
      }

      /**
       * @brief Reports the solver as a direct solver.
       */
      SUNLinearSolver_Type manyVectorSchurType(SUNLinearSolver)
      {
        return SUNLINEARSOLVER_DIRECT;
      }

      /**
       * @brief Requests new KLU symbolic factorizations at the next setup.
       */
      SUNErrCode manyVectorSchurInitialize(SUNLinearSolver solver)
      {
        auto* content = static_cast<ManyVectorSchurContent*>(solver->content);
        if (!content->analyzed)
        {
          return SUN_SUCCESS;
        }
        for (SchurBlock& block : content->blocks)
        {
          const SUNErrCode retval = SUNLinSolInitialize(block.klu);
          if (retval != SUN_SUCCESS)
          {
            return retval;
          }
        }
        return SUNLinSolInitialize(content->schur_klu);
      }

      /**
       * @brief Factors every A_r and S.
       */
      int manyVectorSchurSetup(SUNLinearSolver solver, SUNMatrix matrix)
      {
        auto* content = static_cast<ManyVectorSchurContent*>(solver->content);
        if (!content->analyzed)
        {
          const int retval = analyzeSchur(content, matrix);
          if (retval != SUN_SUCCESS)
          {
            GridKit::Utilities::Logger::error() << "The Schur solver could not allocate its blocks.\n";
            return retval;
          }
        }

        const sunrealtype* values = SUNSparseMatrix_Data(matrix);
        for (const SchurBlock& block : content->blocks)
        {
          for (const sunindextype entry : block.foreign_entries)
          {
            if (values[entry] != 0.0)
            {
              GridKit::Utilities::Logger::error()
                  << "Partition " << block.subvector << " depends on another partition's algebraic variables.\n";
              return SUN_ERR_ARG_INCOMPATIBLE;
            }
          }
        }

        const int        blocks = static_cast<int>(content->blocks.size());
        std::vector<int> status(content->blocks.size(), 0);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1)
#endif
        for (int index = 0; index < blocks; index++)
        {
          status[static_cast<size_t>(index)] = factorBlock(content->blocks[static_cast<size_t>(index)], values);
        }
        const int retval = firstFailure(status);
        if (retval != 0)
        {
          return retval;
        }

        // D minus the partition terms, summed in partition order so S does not depend on threads
        sunrealtype* schur_data = SUNSparseMatrix_Data(content->schur);
        std::fill(schur_data, schur_data + SUNSparseMatrix_NNZ(content->schur), 0.0);
        for (size_t stored = 0; stored < content->coupling_entries.size(); stored++)
        {
          schur_data[content->coupling_positions[stored]] += values[content->coupling_entries[stored]];
        }
        for (const SchurBlock& block : content->blocks)
        {
          for (size_t stored = 0; stored < block.schur_values.size(); stored++)
          {
            schur_data[block.schur_positions[stored]] -= block.schur_values[stored];
          }
        }
        return SUNLinSolSetup(content->schur_klu, content->schur);
      }

      /**
       * @brief Solves for w with S, then for each z_r with A_r.
       */
      int manyVectorSchurSolve(SUNLinearSolver solver, SUNMatrix matrix, N_Vector x, N_Vector b, sunrealtype tol)
      {
        auto*              content = static_cast<ManyVectorSchurContent*>(solver->content);
        const sunrealtype* values  = SUNSparseMatrix_Data(matrix);
        const int          blocks  = static_cast<int>(content->blocks.size());
        std::vector<int>   status(content->blocks.size(), 0);

#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1)
#endif
        for (int index = 0; index < blocks; index++)
        {
          SchurBlock& block                  = content->blocks[static_cast<size_t>(index)];
          status[static_cast<size_t>(index)] = eliminateBlock(block, values, N_VGetSubvector_ManyVector(b, block.subvector), tol);
        }
        int retval = firstFailure(status);
        if (retval != 0)
        {
          return retval;
        }

        // b_w minus the partition terms, summed in partition order
        N_VScale(1.0, N_VGetSubvector_ManyVector(b, content->coupling_subvector), content->schur_rhs);
        sunrealtype* schur_rhs = N_VGetArrayPointer(content->schur_rhs);
        for (const SchurBlock& block : content->blocks)
        {
          for (size_t row = 0; row < block.coupling_rows.size(); row++)
          {
            schur_rhs[block.coupling_rows[row]] -= block.coupling_product[row];
          }
        }
        N_Vector w = N_VGetSubvector_ManyVector(x, content->coupling_subvector);
        retval     = SUNLinSolSolve(content->schur_klu, content->schur, w, content->schur_rhs, tol);
        if (retval != 0)
        {
          return retval;
        }

        const sunrealtype* coupling = N_VGetArrayPointer(w);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1)
#endif
        for (int index = 0; index < blocks; index++)
        {
          SchurBlock& block                  = content->blocks[static_cast<size_t>(index)];
          status[static_cast<size_t>(index)] = substituteBlock(block,
                                                               values,
                                                               coupling,
                                                               N_VGetSubvector_ManyVector(b, block.subvector),
                                                               N_VGetSubvector_ManyVector(x, block.subvector),
                                                               tol);
        }
        return firstFailure(status);
      }

      /**
       * @brief Frees the blocks, S and the solver itself.
       */
      void freeContent(ManyVectorSchurContent* content)
      {
        for (SchurBlock& block : content->blocks)
        {
          if (block.klu != nullptr)
          {
            SUNLinSolFree(block.klu);
          }
          if (block.matrix != nullptr)
          {
            SUNMatDestroy(block.matrix);
          }
          N_VDestroy(block.rhs);
          N_VDestroy(block.solution);
        }
        if (content->schur_klu != nullptr)
        {
          SUNLinSolFree(content->schur_klu);
        }
        if (content->schur != nullptr)
        {
          SUNMatDestroy(content->schur);
        }
        N_VDestroy(content->schur_rhs);
        delete content;
      }

      /**
       * @brief Frees the solver.
       */
      SUNErrCode manyVectorSchurFree(SUNLinearSolver solver)
      {
        freeContent(static_cast<ManyVectorSchurContent*>(solver->content));
        solver->content = nullptr;
        SUNLinSolFreeEmpty(solver);
        return SUN_SUCCESS;
      }
    } // namespace

    SUNLinearSolver createManyVectorSchur(N_Vector many_template, SUNMatrix matrix, SUNContext context)
    {
      const sunindextype subvectors = N_VGetNumSubvectors_ManyVector(many_template);
      const sunindextype length     = N_VGetLength(many_template);
      if (SUNMatGetID(matrix) != SUNMATRIX_SPARSE || SUNSparseMatrix_SparseType(matrix) != CSR_MAT
          || SUNSparseMatrix_Rows(matrix) != length || SUNSparseMatrix_Columns(matrix) != length)
      {
        GridKit::Utilities::Logger::error() << "The Schur solver needs a square CSR matrix the size of the template.\n";
        return nullptr;
      }

      auto* content               = new ManyVectorSchurContent;
      content->context            = context;
      content->coupling_subvector = subvectors - 1;
      sunindextype begin          = 0;
      for (sunindextype subvector = 0; subvector < content->coupling_subvector; subvector++)
      {
        N_Vector           partition = N_VGetSubvector_ManyVector(many_template, subvector);
        const sunindextype size      = N_VGetLength(partition);
        // A partition without algebraic variables has no block
        if (size > 0)
        {
          SchurBlock block;
          block.subvector = subvector;
          block.begin     = begin;
          block.size      = size;
          block.rhs       = N_VNew_Serial(size, context);
          block.solution  = N_VClone(block.rhs);
          content->blocks.push_back(block);
        }
        begin += size;
      }
      content->coupling_begin = begin;
      content->coupling_size  = length - begin;
      content->schur_rhs      = N_VNew_Serial(content->coupling_size, context);

      SUNLinearSolver solver = SUNLinSolNewEmpty(context);
      if (solver == nullptr)
      {
        GridKit::Utilities::Logger::error() << "SUNLinSolNewEmpty returned a null pointer.\n";
        freeContent(content);
        return nullptr;
      }
      solver->content         = content;
      solver->ops->gettype    = manyVectorSchurType;
      solver->ops->initialize = manyVectorSchurInitialize;
      solver->ops->setup      = manyVectorSchurSetup;
      solver->ops->solve      = manyVectorSchurSolve;
      solver->ops->free       = manyVectorSchurFree;
      return solver;
    }
#else
    SUNLinearSolver createManyVectorSchur(N_Vector, SUNMatrix, SUNContext)
    {
      return nullptr;
    }
#endif
  } // namespace Sundials
} // namespace AnalysisManager
