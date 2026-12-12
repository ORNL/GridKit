/**
 * @file VectorFit.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT VectorFit operator.
 */

#pragma once

#include <cstddef>
#include <string_view>
#include <vector>

#include <GridKit/Model/EMT/Component.hpp>
#include <GridKit/Model/EMT/Operators/Rational/VectorFit/VectorFitData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Vector-fitted rational operator
     *
     * The output dimension N and the input dimension K are those of the
     * first of `D`, `E` and the residues that the data gives. `w` has K
     * entries per real pole, then per conjugate pair, and `v` has K entries
     * per conjugate pair.
     */
    template <typename scalar_type, typename index_type>
    class VectorFit final : public Component<scalar_type, index_type>
    {
      using ComponentT  = Component<scalar_type, index_type>;
      using IdxT        = index_type;
      using RealT       = typename ComponentT::RealT;
      using RealVectorT = typename ComponentT::RealVectorT;

    public:
      using ModelDataT         = VectorFitData<RealT, IdxT>;
      using InternalVariablesT = VectorFitInternalVariables;
      using BusesT             = Utilities::EmptyEnum;
      using InputsT            = VectorFitInputs;
      using OutputsT           = VectorFitOutputs;

      static constexpr std::string_view CLASS_NAME = VECTORFIT_MANIFEST.class_name;

      explicit VectorFit(const ModelDataT& data);

      /// Output dimension N
      IdxT numOutputs() const
      {
        return num_outputs_;
      }

      /// Input dimension K
      IdxT numInputs() const
      {
        return num_inputs_;
      }

      Model::ConfigurationChecks verify() const override;
      int                        setAbsoluteTolerance(RealT rel_tol) override;
      int                        allocate() override;
      int                        tagDifferentiable() override;

      int evaluateOutputs() override;

      template <typename T>
      void internalResidual(const T* y, const T* yp, const T* u, const T* up, T* f) const;

      template <typename T>
      void output(OutputsT output, const T* y, const T* yp, const T* u, const T* up, T* f) const;

    private:
      void initializeParameters(const ModelDataT& data);

      void coefficients(const Matrix<RealT>& matrix, RealVectorT& values) const;

      IdxT num_outputs_{0};         ///< N
      IdxT num_inputs_{0};          ///< K
      IdxT num_real_poles_{0};      ///< Qr
      IdxT num_conjugate_pairs_{0}; ///< Qc
      IdxT w_offset_{0};            ///< First local index of `w`
      IdxT v_offset_{0};            ///< First local index of `v`
      IdxT u_offset_{0};            ///< First external value of `u`

      RealVectorT D_; ///< N by K
      RealVectorT E_; ///< N by K

      RealVectorT ar_; ///< Real poles
      RealVectorT Ar_; ///< Their residues, Qr by N by K
      RealVectorT ac_; ///< Real part of the first pole of each conjugate pair
      RealVectorT wc_; ///< Its imaginary part
      RealVectorT Ac_; ///< Real part of its residues, Qc by N by K
      RealVectorT Bc_; ///< Imaginary part of its residues, Qc by N by K

      bool residues_shaped_{true}; ///< Whether the residues are N by K by Q
      bool real_residues_{true};   ///< Whether each real pole has real residues
      bool conjugate_pairs_{true}; ///< Whether complex poles and residues come in conjugate pairs
    };
  } // namespace EMT
} // namespace GridKit
