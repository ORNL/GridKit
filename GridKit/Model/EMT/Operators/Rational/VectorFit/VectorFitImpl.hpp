/**
 * @file VectorFitImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an EMT VectorFit operator.
 *
 * The model equations are in the `README.md` of this directory, and the
 * kernel arguments are defined in `ComponentImpl.hpp`. Its kernels name the
 * external values and derivatives `u` and `up`.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <new>
#include <vector>

#include <GridKit/Model/EMT/ComponentImpl.hpp>
#include <GridKit/Model/EMT/Operators/Rational/VectorFit/VectorFit.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Construct the operator that the data describes.
     *
     * The output dimension `N` and the input dimension `K` are the rows and
     * columns of the first of `D`, `E` and the residues that the data gives.
     * Layout: internal variables `w` and `v`, input `u` of size `K`, output
     * `y` of size `N`. `verify` reports invalid data.
     *
     * @param[in] data Coefficients, poles and residues.
     *
     * @throws std::bad_alloc if the parameters cannot be allocated.
     */
    template <typename scalar_type, typename index_type>
    VectorFit<scalar_type, index_type>::VectorFit(const ModelDataT& data)
    {
      initializeParameters(data);
      this->uses_input_tolerances_ = true;

      this->setLayout({num_inputs_ * (num_real_poles_ + num_conjugate_pairs_), num_inputs_ * num_conjugate_pairs_}, {}, {num_inputs_}, {num_outputs_});
      w_offset_ = this->offset(VectorFitInternalVariables::w);
      v_offset_ = this->offset(VectorFitInternalVariables::v);
      u_offset_ = this->inputOffset(VectorFitInputs::u);
    }

    /**
     * @brief Check the sizes and shapes of the data and the pairing of
     *        complex poles.
     *
     * @return The failed checks.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks VectorFit<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("VectorFit");
      checks.check(num_outputs_ > 0 && num_inputs_ > 0, "N and K must be positive");
      checks.check(D_.getSize() == num_outputs_ * num_inputs_ && E_.getSize() == num_outputs_ * num_inputs_, "D and E must be N by K");
      checks.check(residues_shaped_, "residues must be N by K by Q");
      checks.check(real_residues_, "real poles must have real residues");
      checks.check(conjugate_pairs_, "complex poles and their residues must come in conjugate pairs");
      return checks;
    }

    /**
     * @brief Tag the pole states and each input whose derivative enters a connected output through E.
     *
     * @return 0.
     *
     * @pre The system has verified the dimensions of E and resolved the output connection.
     */
    template <typename scalar_type, typename index_type>
    int VectorFit<scalar_type, index_type>::tagDifferentiable()
    {
      std::fill(this->tag_.begin(), this->tag_.end(), true);
      std::fill(this->external_tag_.begin(), this->external_tag_.end(), false);
      if (this->outputConnected(VectorFitOutputs::y))
      {
        const RealT* E = E_.getData();
        for (IdxT row = 0; row < num_outputs_; ++row)
        {
          for (IdxT input = 0; input < num_inputs_; ++input)
          {
            if (E[row * num_inputs_ + input] != ZERO<RealT>)
            {
              this->external_tag_[u_offset_ + input] = true;
            }
          }
        }
      }
      return 0;
    }

    /**
     * @brief Set the tolerance of each memory state to the tolerance of its
     *        input over the pole magnitude.
     *
     * The argument is unused. A pole at zero keeps the input tolerance.
     *
     * @return 0.
     *
     * @pre The component that owns the input has set its tolerances.
     */
    template <typename scalar_type, typename index_type>
    int VectorFit<scalar_type, index_type>::setAbsoluteTolerance(RealT)
    {
      const auto scale = [](RealT tolerance, RealT magnitude)
      {
        if (magnitude > ZERO<RealT>)
        {
          return tolerance / magnitude;
        }
        return tolerance;
      };

      const auto   w  = this->absoluteTolerance(VectorFitInternalVariables::w);
      const auto   v  = this->absoluteTolerance(VectorFitInternalVariables::v);
      const RealT* ar = ar_.getData();
      const RealT* ac = ac_.getData();
      const RealT* wc = wc_.getData();
      for (IdxT input = 0; input < num_inputs_; ++input)
      {
        const RealT input_tol = this->externalTolerance(u_offset_ + input);
        for (IdxT pole = 0; pole < num_real_poles_; ++pole)
        {
          w[pole * num_inputs_ + input] = scale(input_tol, std::abs(ar[pole]));
        }
        for (IdxT pair = 0; pair < num_conjugate_pairs_; ++pair)
        {
          w[(num_real_poles_ + pair) * num_inputs_ + input] = scale(input_tol, std::hypot(ac[pair], wc[pair]));
          v[pair * num_inputs_ + input]                     = scale(input_tol, std::hypot(ac[pair], wc[pair]));
        }
      }
      return 0;
    }

    /**
     * @brief Write the residuals of the memory states `w` and `v`.
     *
     * @tparam T Scalar type of the kernel.
     * @param[in] y Internal values, `w` from `w_offset_` and `v` from `v_offset_`.
     * @param[in] yp Internal derivatives, at the same indices.
     * @param[in] u External values, the input from `u_offset_`.
     * @param[in] up Unused.
     * @param[out] f Internal residuals, at the indices of `y`.
     */
    template <typename scalar_type, typename index_type>
    template <typename T>
    void VectorFit<scalar_type, index_type>::internalResidual(const T* y, const T* yp, const T* u, const T*, T* f) const
    {
      const RealT* ar = ar_.getData();
      const RealT* ac = ac_.getData();
      const RealT* wc = wc_.getData();

      for (IdxT pole = 0; pole < num_real_poles_; ++pole)
      {
        for (IdxT input = 0; input < num_inputs_; ++input)
        {
          const IdxT real = w_offset_ + pole * num_inputs_ + input;
          f[real]         = -yp[real] + ar[pole] * y[real] + u[u_offset_ + input];
        }
      }

      for (IdxT pair = 0; pair < num_conjugate_pairs_; ++pair)
      {
        for (IdxT input = 0; input < num_inputs_; ++input)
        {
          const IdxT real = w_offset_ + (num_real_poles_ + pair) * num_inputs_ + input;
          const IdxT imag = v_offset_ + pair * num_inputs_ + input;
          f[real]         = -yp[real] + ac[pair] * y[real] - wc[pair] * y[imag] + u[u_offset_ + input];
          f[imag]         = -yp[imag] + wc[pair] * y[real] + ac[pair] * y[imag];
        }
      }
    }

    /**
     * @brief Write the output `y`.
     *
     * @tparam T Scalar type of the kernel.
     * @param[in] output,yp Unused.
     * @param[in] y Internal values, `w` from `w_offset_` and `v` from `v_offset_`.
     * @param[in] u External values, the input from `u_offset_`.
     * @param[in] up External derivatives, at the same indices.
     * @param[in,out] f Entries of the output.
     *
     * @pre The entries of `f` are zero on entry.
     */
    template <typename scalar_type, typename index_type>
    template <typename T>
    void VectorFit<scalar_type, index_type>::output(OutputsT, const T* y, const T*, const T* u, const T* up, T* f) const
    {
      const RealT* D           = D_.getData();
      const RealT* E           = E_.getData();
      const RealT* Ar          = Ar_.getData();
      const RealT* Ac          = Ac_.getData();
      const RealT* Bc          = Bc_.getData();
      const IdxT   num_entries = num_outputs_ * num_inputs_;

      for (IdxT row = 0; row < num_outputs_; ++row)
      {
        for (IdxT input = 0; input < num_inputs_; ++input)
        {
          const IdxT entry  = row * num_inputs_ + input;
          f[row]           += D[entry] * u[u_offset_ + input] + E[entry] * up[u_offset_ + input];
          for (IdxT pole = 0; pole < num_real_poles_; ++pole)
          {
            f[row] += Ar[pole * num_entries + entry] * y[w_offset_ + pole * num_inputs_ + input];
          }
          for (IdxT pair = 0; pair < num_conjugate_pairs_; ++pair)
          {
            const IdxT real  = w_offset_ + (num_real_poles_ + pair) * num_inputs_ + input;
            const IdxT imag  = v_offset_ + pair * num_inputs_ + input;
            f[row]          += TWO<RealT> * (Ac[pair * num_entries + entry] * y[real] - Bc[pair * num_entries + entry] * y[imag]);
          }
        }
      }
    }

    /**
     * @brief Store `matrix` row-major in `values`.
     *
     * @param[in] matrix Coefficient of `N` rows and `K` columns, empty if omitted.
     * @param[out] values `N * K` values, all zero if `matrix` is empty, or no
     *             values if `matrix` is misshaped.
     *
     * @throws std::bad_alloc if the values cannot be allocated.
     *
     * @pre `num_outputs_` and `num_inputs_` are set.
     */
    template <typename scalar_type, typename index_type>
    void VectorFit<scalar_type, index_type>::coefficients(const Matrix<RealT>& matrix, RealVectorT& values) const
    {
      const bool shaped = matrix.size() == num_outputs_ && std::ranges::all_of(matrix, [this](const auto& row)
                                                                               { return row.size() == num_inputs_; });

      IdxT size = 0;
      if (matrix.empty() || shaped)
      {
        size = num_outputs_ * num_inputs_;
      }
      if (values.resize(size) != 0 || values.setToZero() != 0)
      {
        Log::error() << "EMT::VectorFit: failed to allocate the coefficients\n";
        throw std::bad_alloc{};
      }

      if (shaped)
      {
        RealT* entries = values.getData();
        for (IdxT row = 0; row < num_outputs_; ++row)
        {
          std::ranges::copy(matrix[row], entries + row * num_inputs_);
        }
      }
    }

    /**
     * @brief Read the dimensions and the coefficients, and store the real
     *        poles and the first pole of each conjugate pair, with their
     *        residues.
     *
     * @param[in] data Coefficients, poles and residues.
     *
     * @throws std::bad_alloc if the parameters cannot be allocated.
     *
     * @post The flags that `verify` reports are set. Misshaped residues store
     *       no poles.
     */
    template <typename scalar_type, typename index_type>
    void VectorFit<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      const auto shape = [this](const auto& matrix)
      {
        if (num_outputs_ == 0 && !matrix.empty())
        {
          num_outputs_ = static_cast<IdxT>(matrix.size());
          num_inputs_  = static_cast<IdxT>(matrix.front().size());
        }
      };
      shape(data.D);
      shape(data.E);
      shape(data.residues);

      coefficients(data.D, D_);
      coefficients(data.E, E_);

      const auto num_poles   = static_cast<IdxT>(data.poles.size());
      const IdxT num_entries = num_outputs_ * num_inputs_;

      // Residue of entry (row, input) at pole p is at entry * num_poles + p
      std::vector<Pair<RealT>> residues;
      for (const auto& row : data.residues)
      {
        residues_shaped_ = residues_shaped_ && row.size() == num_inputs_;
        for (const auto& entry : row)
        {
          residues_shaped_ = residues_shaped_ && entry.size() == num_poles;
          residues.insert(residues.end(), entry.begin(), entry.end());
        }
      }
      residues_shaped_ = residues_shaped_ && residues.size() == num_entries * num_poles;

      // Exact comparison by intent, of the finite values that the case parser gives
      const auto equal = [](RealT x, RealT y)
      {
        return !(x < y) && !(x > y);
      };

      // Position in the data of each real pole and of the first pole of each conjugate pair
      std::vector<IdxT> real_poles;
      std::vector<IdxT> first_poles;
      IdxT              position = 0;
      while (residues_shaped_ && position < num_poles)
      {
        if (equal(data.poles[position][1], ZERO<RealT>))
        {
          real_poles.push_back(position);
          position += 1;
          continue;
        }
        first_poles.push_back(position);
        position += 2;
      }
      num_real_poles_      = static_cast<IdxT>(real_poles.size());
      num_conjugate_pairs_ = static_cast<IdxT>(first_poles.size());

      if (ar_.resize(num_real_poles_) != 0
          || Ar_.resize(num_real_poles_ * num_entries) != 0
          || ac_.resize(num_conjugate_pairs_) != 0
          || wc_.resize(num_conjugate_pairs_) != 0
          || Ac_.resize(num_conjugate_pairs_ * num_entries) != 0
          || Bc_.resize(num_conjugate_pairs_ * num_entries) != 0)
      {
        Log::error() << "EMT::VectorFit: failed to allocate the poles and residues\n";
        throw std::bad_alloc{};
      }

      RealT* ar = ar_.getData();
      RealT* Ar = Ar_.getData();
      for (IdxT pole = 0; pole < num_real_poles_; ++pole)
      {
        ar[pole] = data.poles[real_poles[pole]][0];
        for (IdxT entry = 0; entry < num_entries; ++entry)
        {
          const Pair<RealT>& residue     = residues[entry * num_poles + real_poles[pole]];
          Ar[pole * num_entries + entry] = residue[0];
          real_residues_                 = real_residues_ && equal(residue[1], ZERO<RealT>);
        }
      }

      RealT* ac = ac_.getData();
      RealT* wc = wc_.getData();
      RealT* Ac = Ac_.getData();
      RealT* Bc = Bc_.getData();
      for (IdxT pair = 0; pair < num_conjugate_pairs_; ++pair)
      {
        const IdxT  first   = first_poles[pair];
        const IdxT  partner = first + 1;
        const RealT a       = data.poles[first][0];
        const RealT b       = data.poles[first][1];
        bool        paired  = partner < num_poles && equal(data.poles[partner][0], a) && equal(data.poles[partner][1], -b);
        ac[pair]            = a;
        wc[pair]            = b;
        for (IdxT entry = 0; entry < num_entries; ++entry)
        {
          const Pair<RealT>& residue     = residues[entry * num_poles + first];
          Ac[pair * num_entries + entry] = residue[0];
          Bc[pair * num_entries + entry] = residue[1];
          if (paired)
          {
            const Pair<RealT>& conjugate = residues[entry * num_poles + partner];
            paired                       = equal(conjugate[0], residue[0]) && equal(conjugate[1], -residue[1]);
          }
        }
        conjugate_pairs_ = conjugate_pairs_ && paired;
      }
    }
  } // namespace EMT
} // namespace GridKit
