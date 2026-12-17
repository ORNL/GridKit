/**
 * @file VectorFitData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for EMT VectorFit operators.
 */

#pragma once

#include <cmath>
#include <cstddef>
#include <tuple>
#include <vector>

#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Inputs of a `VectorFit`
    enum class VectorFitInputs : size_t
    {
      u, ///< Input vector
    };

    /// Outputs of a `VectorFit`
    enum class VectorFitOutputs : size_t
    {
      y, ///< Output vector
    };

    /// Parameters of a `VectorFit`
    enum class VectorFitParameters : size_t
    {
      D,        ///< Coefficients of the input, indexed by output and input
      E,        ///< Coefficients of the input derivative, indexed by output and input
      poles,    ///< Real and imaginary parts of each pole [1/s]
      residues, ///< Complex residues indexed by output, input and pole
    };

    /// Internal variables of a `VectorFit`
    enum class VectorFitInternalVariables : size_t
    {
      w, ///< Real memory states for real poles followed by conjugate pairs
      v, ///< Imaginary memory states for conjugate pairs
    };

    /// Initial values of a `VectorFit`
    enum class VectorFitInitialValues : size_t
    {
      u, ///< Input vector
      y, ///< Output vector
    };

    /// Data of a `VectorFit`
    template <typename RealT, typename IdxT>
    struct VectorFitData
    {
      using Parameters    = VectorFitParameters;
      using InitialValues = VectorFitInitialValues;

      Matrix<RealT>                    D;
      Matrix<RealT>                    E;
      std::vector<Pair<RealT>>         poles;
      Matrix<std::vector<Pair<RealT>>> residues;

      std::map<InitialValues, InitialValue<RealT>> initial_values;

      static constexpr std::tuple PARAMETERS{Parameter{Parameters::D, &VectorFitData::D},
                                             Parameter{Parameters::E, &VectorFitData::E},
                                             Parameter{Parameters::poles, &VectorFitData::poles},
                                             Parameter{Parameters::residues, &VectorFitData::residues}};
    };

    /// `data` with `D`, `E` and the residues multiplied by `factor`
    template <typename RealT, typename IdxT>
    VectorFitData<RealT, IdxT> scaled(VectorFitData<RealT, IdxT> data, RealT factor)
    {
      for (Matrix<RealT>* matrix : {&data.D, &data.E})
      {
        for (auto& row : *matrix)
        {
          for (RealT& value : row)
          {
            value *= factor;
          }
        }
      }
      for (auto& row : data.residues)
      {
        for (auto& entry : row)
        {
          for (Pair<RealT>& residue : entry)
          {
            residue[0] *= factor;
            residue[1] *= factor;
          }
        }
      }
      return data;
    }

    /// A transfer function with finite coefficients, stable poles and no input derivative.
    template <typename RealT, typename IdxT>
    bool stableProper(const VectorFitData<RealT, IdxT>& data)
    {
      for (const auto& p : data.poles)
      {
        if (p[0] >= ZERO<RealT> || !std::isfinite(p[0]) || !std::isfinite(p[1]))
        {
          return false;
        }
      }
      for (const auto& row : data.E)
      {
        for (RealT e : row)
        {
          if (e != ZERO<RealT>)
          {
            return false;
          }
        }
      }
      for (const auto& row : data.D)
      {
        for (RealT d : row)
        {
          if (!std::isfinite(d))
          {
            return false;
          }
        }
      }
      for (const auto& row : data.residues)
      {
        for (const auto& entry : row)
        {
          for (const auto& r : entry)
          {
            if (!std::isfinite(r[0]) || !std::isfinite(r[1]))
            {
              return false;
            }
          }
        }
      }
      return true;
    }

    /// True if the case gives no `D`, `E` or residues
    template <typename RealT, typename IdxT>
    bool omitted(const VectorFitData<RealT, IdxT>& data)
    {
      return data.D.empty() && data.E.empty() && data.residues.empty();
    }

    /// Type of the manifest of a `VectorFit`
    using VectorFitManifest = ComponentManifest<VectorFitParameters, Utilities::EmptyEnum, VectorFitInputs, VectorFitOutputs, VectorFitInternalVariables, VectorFitInitialValues>;

    /// Units, symbols and descriptions of a `VectorFit`
    inline constexpr VectorFitManifest VECTORFIT_MANIFEST{
        .class_name     = "VectorFit",
        .description    = "Vector-fitted rational operator",
        .parameters     = {{
            {VectorFitParameters::D, "[y]/[u]", "\\mathbf{D}", "Input coefficients by output and input"},
            {VectorFitParameters::E, "\\mathrm{s}[y]/[u]", "\\mathbf{E}", "Input derivative coefficients by output and input"},
            {VectorFitParameters::poles, "\\mathrm{s}^{-1}", "\\mathbf{p}", "Poles"},
            {VectorFitParameters::residues, "[y]/(\\mathrm{s}[u])", "\\mathbf{R}", "Residues by output, input and pole"},
        }},
        .buses          = {},
        .inputs         = {{
            {VectorFitInputs::u, "Input vector"},
        }},
        .outputs        = {{
            {VectorFitOutputs::y, "Output vector"},
        }},
        .variables      = {{
            {VectorFitInternalVariables::w, "\\mathrm{s}[u]", "Real memory states"},
            {VectorFitInternalVariables::v, "\\mathrm{s}[u]", "Imaginary memory states"},
        }},
        .initial_values = {{
            {VectorFitInitialValues::u, "[u]", "Input vector"},
            {VectorFitInitialValues::y, "[y]", "Output vector"},
        }},
    };

    static_assert(VECTORFIT_MANIFEST.complete());
  } // namespace EMT
} // namespace GridKit
