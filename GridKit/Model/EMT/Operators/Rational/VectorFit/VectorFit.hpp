/**
 * @file VectorFit.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT VectorFit operator.
 */

#pragma once

#include <cstddef>
#include <span>
#include <string_view>
#include <vector>

#include <GridKit/Model/EMT/Component.hpp>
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
     * Each input has one state `w` per real pole and two states `w` and `v`
     * per complex conjugate pair.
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

      /// One output of a fit, optionally mapping its inputs to bus phases. A proper fit needs no input derivative.
      template <typename T>
      T outputEntry(IdxT row, const T* y, const T* u, const T* up = nullptr, std::span<const IdxT> c = {}) const;

      int initialize(const InitialValue<RealT>& u, InitialValue<RealT>& y);

      Model::ConfigurationChecks verify() const override;
      int                        initialize() override;
      int                        setAbsoluteTolerance(RealT rel_tol) override;
      int                        allocate() override;
      int                        tagDifferentiable() override;

      int evaluateOutputs() override;

      template <typename T>
      void internalResidual(const T* y, const T* yp, const T* u, const T* up, T* f) const;

      template <typename T>
      void output(OutputsT output, const T* y, const T* yp, const T* u, const T* up, T* f) const;

    private:
      using InitialState = typename ComponentT::InitialState;
      int initializeSignals(std::span<InitialState> state) override;
      int checkInitialState(std::span<InitialState> state) override;

      void setInitialValues(const ModelDataT& data);

      InitialValue<RealT> u_;
      InitialValue<RealT> output_;

      int response(const InitialValue<RealT>& u, InitialValue<RealT>& memory, InitialValue<RealT>& y) const;

      void initializeParameters(const ModelDataT& data);

      void coefficients(const Matrix<RealT>& matrix, RealVectorT& values) const;

      IdxT num_outputs_{0};         ///< Rows of the transfer matrix
      IdxT num_inputs_{0};          ///< Columns of the transfer matrix
      IdxT num_real_poles_{0};      ///< Real poles, each with one state per input
      IdxT num_conjugate_pairs_{0}; ///< Conjugate pairs, each with two states per input
      IdxT w_offset_{0};            ///< First local index of `w`
      IdxT v_offset_{0};            ///< First local index of `v`
      IdxT u_offset_{0};            ///< First external value of `u`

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
