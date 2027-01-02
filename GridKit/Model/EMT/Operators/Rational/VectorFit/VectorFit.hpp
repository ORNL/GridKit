/**
 * @file VectorFit.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT VectorFit operator.
 */

#pragma once

#include <vector>

#include <GridKit/LinearAlgebra/Vector/Vector.hpp>
#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/EMT/Operators/Rational/VectorFit/VectorFitData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Evaluate a fitted matrix transfer function in the time domain.
     *
     * The caller supplies the coefficients, poles and residues. The output
     * combines `D * u + E * du/dt` with the response of the pole states
     * weighted by their residues. For example, `LoadZ` applies a fitted
     * impedance to the phase currents to obtain a voltage.
     *
     * The model that evaluates the operator owns its memory states, `w` for
     * each real pole and conjugate pair, then `v` for each conjugate pair,
     * with one entry per input.
     */
    template <typename real_type, typename index_type>
    class VectorFit
    {
      using RealT       = real_type;
      using IdxT        = index_type;
      using RealVectorT = LinearAlgebra::Vector<RealT, IdxT>;

    public:
      using ModelDataT = VectorFitData<RealT, IdxT>;

      explicit VectorFit(const ModelDataT& data, RealT scale = ONE<RealT>);

      /// Number of entries in the output vector
      IdxT numOutputs() const
      {
        return num_outputs_;
      }

      /// Number of entries in the input vector
      IdxT numInputs() const
      {
        return num_inputs_;
      }

      /// Number of memory states
      IdxT size() const
      {
        return num_inputs_ * (num_real_poles_ + TWO<IdxT> * num_conjugate_pairs_);
      }

      Model::ConfigurationChecks verify() const;

      int  initialize(const InitialValue<RealT>& u,
                      InitialValue<RealT>&       states,
                      InitialValue<RealT>&       y,
                      const InitialValue<RealT>& integrals = {}) const;
      void setAbsoluteTolerance(const RealT* u_tol, RealT* tol) const;

      template <typename value_type>
      void evaluate(const value_type* w,
                    const value_type* wp,
                    const value_type* u,
                    const value_type* up,
                    value_type*       f,
                    value_type*       y) const;

      template <typename value_type>
      void stateResidual(const value_type* w,
                         const value_type* wp,
                         const value_type* u,
                         value_type*       f) const;

      template <typename value_type>
      void output(const value_type* w,
                  const value_type* u,
                  const value_type* up,
                  value_type*       y) const;

    private:
      void initializeParameters(const ModelDataT& data);

      void coefficients(const Matrix<RealT>& matrix, RealVectorT& values) const;

      IdxT num_outputs_{0};         ///< Rows of the transfer matrix
      IdxT num_inputs_{0};          ///< Columns of the transfer matrix
      IdxT num_real_poles_{0};      ///< Real poles, each with one state per input
      IdxT num_conjugate_pairs_{0}; ///< Conjugate pairs, each with two states per input
      IdxT v_offset_{0};            ///< First memory state `v`, after those of `w`

      RealVectorT D_; ///< Coefficients of the input, stored by row
      RealVectorT E_; ///< Coefficients of the input derivative, stored by row

      RealVectorT ar_; ///< Real poles
      RealVectorT Ar_; ///< Residues indexed by real pole, output and input
      RealVectorT ac_; ///< Real part of the first pole of each conjugate pair
      RealVectorT wc_; ///< Its imaginary part
      RealVectorT Ac_; ///< Real parts of residues indexed by pair, output and input
      RealVectorT Bc_; ///< Imaginary parts in the same order

      bool residues_shaped_{true}; ///< Whether each output-input pair has one residue per pole
      bool real_residues_{true};   ///< Whether each real pole has real residues
      bool conjugate_pairs_{true}; ///< Whether complex poles and residues come in conjugate pairs
    };
  } // namespace EMT
} // namespace GridKit
